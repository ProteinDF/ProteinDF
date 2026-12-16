#include "tl_dense_general_matrix_cublas.h"

#include <algorithm>
#include <cassert>
#include <vector>

#include "tl_dense_symmetric_matrix_cublas.h"

TlDenseGeneralMatrix_CuBLAS::TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols,
                                                         const std::shared_ptr<TlCuBlasBuffer>& buffer)
    : numOfRows_(numOfRows), numOfCols_(numOfCols), buffer_(buffer) {}

TlDenseGeneralMatrix_CuBLAS::TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols,
                                                         const std::shared_ptr<TlCuBlasBuffer>& lhs,
                                                         const std::shared_ptr<TlCuBlasBuffer>& rhs,
                                                         const std::shared_ptr<const TlCuBlasLowRankFactor>& factor)
    : numOfRows_(numOfRows), numOfCols_(numOfCols), lhs_(lhs), rhs_(rhs), factor_(factor) {}

TlDenseGeneralMatrix_CuBLAS::TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols, const double* hostLhs,
                                                         const std::shared_ptr<const TlCuBlasLowRankFactor>& factor)
    : numOfRows_(numOfRows), numOfCols_(numOfCols), factor_(factor), hostLhs_(hostLhs) {}

TlDenseGeneralMatrix_CuBLAS::TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols,
                                                         const std::shared_ptr<TlCuBlasBuffer>& Y,
                                                         const std::shared_ptr<const TlCuBlasLowRankFactor>& factor)
    : numOfRows_(numOfRows), numOfCols_(numOfCols), factor_(factor), Y_(Y) {}

namespace {
/// Y = lhs * F (N x r)。lhs(ホストの N x N)は、GPU に載る大きさの行ブロックに分けて送る
/// (GPU のメモリは Y と行ブロックだけで、N x N を置かない)。
std::shared_ptr<TlCuBlasBuffer> multiplyFactor(const int n, const double* hostLhs, const TlCuBlasLowRankFactor& factor) {
    TlCuBlas& cublas = TlCuBlas::getInstance();
    const int r = factor.numPos + factor.numNeg;
    std::shared_ptr<TlCuBlasBuffer> Y(new TlCuBlasBuffer(static_cast<std::size_t>(n) * r));

    // 行ブロックの大きさ: 使える量の 1/4 まで
    const std::size_t avail = cublas.getAvailableBytes();
    std::size_t rows = avail / 4 / (static_cast<std::size_t>(n) * sizeof(double));
    rows = std::max<std::size_t>(1, std::min<std::size_t>(rows, n));
    for (int i0 = 0; i0 < n; i0 += static_cast<int>(rows)) {
        const int bi = static_cast<int>(std::min<std::size_t>(rows, n - i0));
        TlCuBlasBuffer block(static_cast<std::size_t>(bi) * n);
        cublas.uploadRows(block.get(), hostLhs, n, i0, bi);
        cublas.gemm(false, false, bi, r, n, 1.0, block.get(), bi, factor.F->get(), n, 0.0, Y->get() + i0, n);
    }
    return Y;
}

/// C = Y+ B+^T - Y- B-^T (Y, B は N x r で、正の列が先、負の列が後)
std::shared_ptr<TlCuBlasBuffer> signedProduct(const int m, const TlCuBlasLowRankFactor& factor, const TlCuBlasBuffer& Y,
                                              const TlCuBlasBuffer& B) {
    TlCuBlas& cublas = TlCuBlas::getInstance();
    const int rp = factor.numPos;
    const int rn = factor.numNeg;
    std::shared_ptr<TlCuBlasBuffer> C(new TlCuBlasBuffer(static_cast<std::size_t>(m) * m));
    cublas.gemm(false, true, m, m, rp, 1.0, Y.get(), m, B.get(), m, 0.0, C->get(), m);
    if (rn > 0) {
        const std::size_t offset = static_cast<std::size_t>(m) * rp;
        cublas.gemm(false, true, m, m, rn, -1.0, Y.get() + offset, m, B.get() + offset, m, 1.0, C->get(), m);
    }
    return C;
}
}  // namespace

const std::shared_ptr<TlCuBlasBuffer>& TlDenseGeneralMatrix_CuBLAS::getBuffer() const {
    if (!this->buffer_) {
        if (this->Y_) {
            // lhs * P * lhs = Y S Y^T
            this->buffer_ = signedProduct(this->numOfRows_, *(this->factor_), *(this->Y_), *(this->Y_));
        } else if (this->factor_) {
            // lhs * P を、P の低ランク因子から作る(lhs F F^T)。タイル化の経路と同じ近似の P を使う
            const std::shared_ptr<TlCuBlasBuffer> Y = multiplyFactor(this->numOfRows_, this->hostLhs_, *(this->factor_));
            this->buffer_ = signedProduct(this->numOfRows_, *(this->factor_), *Y, *(this->factor_->F));
        } else {
            this->buffer_ = TlCuBlas::getInstance().dgemm(this->numOfRows_, this->numOfCols_, this->numOfCols_,
                                                          *(this->lhs_), *(this->rhs_));
        }
    }
    return this->buffer_;
}

const TlDenseGeneralMatrix_CuBLAS TlDenseGeneralMatrix_CuBLAS::operator*(const TlDenseSymmetricMatrix_CuBLAS& rhs) const {
    assert(this->numOfCols_ == rhs.getNumOfRows());
    const int m = this->numOfRows_;
    const int n = rhs.getNumOfCols();
    const int k = this->numOfCols_;

    if (this->factor_ && this->hostLhs_ && (rhs.hostData() == this->hostLhs_)) {
        // lhs * P * lhs = Y S Y^T (Y = lhs F)。N x N の積は作らない
        return TlDenseGeneralMatrix_CuBLAS(m, n, multiplyFactor(m, this->hostLhs_, *(this->factor_)), this->factor_);
    }
    std::shared_ptr<TlCuBlasBuffer> b = rhs.getDeviceBuffer();
    return TlDenseGeneralMatrix_CuBLAS(m, n, TlCuBlas::getInstance().dgemm(m, n, k, *(this->getBuffer()), *b));
}

TlDenseGeneralMatrix_CuBLAS::operator TlDenseGeneralMatrix_Eigen() const {
    std::vector<double> c(this->getBuffer()->size());
    TlCuBlas::getInstance().download(*(this->getBuffer()), &(c[0]));
    return TlDenseGeneralMatrix_Eigen(this->numOfRows_, this->numOfCols_, &(c[0]));
}
