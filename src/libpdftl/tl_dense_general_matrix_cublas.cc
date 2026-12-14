#include "tl_dense_general_matrix_cublas.h"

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

namespace {
/// Y = lhs * F (N x r)
std::shared_ptr<TlCuBlasBuffer> multiplyFactor(const int m, const TlCuBlasBuffer& lhs, const TlCuBlasLowRankFactor& factor) {
    const int r = factor.numPos + factor.numNeg;
    std::shared_ptr<TlCuBlasBuffer> Y(new TlCuBlasBuffer(static_cast<std::size_t>(m) * r));
    TlCuBlas::getInstance().gemm(false, false, m, r, m, 1.0, lhs.get(), m, factor.F->get(), m, 0.0, Y->get(), m);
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
        if (this->factor_) {
            // lhs * P を、P の低ランク因子から作る(lhs F F^T)。fast path と同じ近似の P を使う
            const std::shared_ptr<TlCuBlasBuffer> Y = multiplyFactor(this->numOfRows_, *(this->lhs_), *(this->factor_));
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
    std::shared_ptr<TlCuBlasBuffer> b = rhs.getDeviceBuffer();

    if (this->factor_ && !this->buffer_ && (b == this->lhs_)) {
        // lhs * P * lhs = (lhs F+)(lhs F+)^T - (lhs F-)(lhs F-)^T   (lhs は対称)
        const std::shared_ptr<TlCuBlasBuffer> Y = multiplyFactor(m, *(this->lhs_), *(this->factor_));
        return TlDenseGeneralMatrix_CuBLAS(m, n, signedProduct(m, *(this->factor_), *Y, *Y));
    }
    return TlDenseGeneralMatrix_CuBLAS(m, n, TlCuBlas::getInstance().dgemm(m, n, k, *(this->getBuffer()), *b));
}

TlDenseGeneralMatrix_CuBLAS::operator TlDenseGeneralMatrix_Eigen() const {
    std::vector<double> c(this->getBuffer()->size());
    TlCuBlas::getInstance().download(*(this->getBuffer()), &(c[0]));
    return TlDenseGeneralMatrix_Eigen(this->numOfRows_, this->numOfCols_, &(c[0]));
}
