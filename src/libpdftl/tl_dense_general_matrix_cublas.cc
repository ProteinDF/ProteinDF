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

const std::shared_ptr<TlCuBlasBuffer>& TlDenseGeneralMatrix_CuBLAS::getBuffer() const {
    if (!this->buffer_) {
        this->buffer_ = TlCuBlas::getInstance().dgemm(this->numOfRows_, this->numOfCols_, this->numOfCols_, *(this->lhs_),
                                                      *(this->rhs_));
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
        TlCuBlas& cublas = TlCuBlas::getInstance();
        const int rp = this->factor_->numPos;
        const int rn = this->factor_->numNeg;
        const int r = rp + rn;
        std::shared_ptr<TlCuBlasBuffer> Y(new TlCuBlasBuffer(static_cast<std::size_t>(m) * r));
        std::shared_ptr<TlCuBlasBuffer> C(new TlCuBlasBuffer(static_cast<std::size_t>(m) * n));
        cublas.gemm(false, false, m, r, k, 1.0, this->lhs_->get(), m, this->factor_->F->get(), k, 0.0, Y->get(), m);
        cublas.gemm(false, true, m, n, rp, 1.0, Y->get(), m, Y->get(), m, 0.0, C->get(), m);
        if (rn > 0) {
            const double* pYn = Y->get() + static_cast<std::size_t>(m) * rp;
            cublas.gemm(false, true, m, n, rn, -1.0, pYn, m, pYn, m, 1.0, C->get(), m);
        }
        return TlDenseGeneralMatrix_CuBLAS(m, n, C);
    }
    return TlDenseGeneralMatrix_CuBLAS(m, n, TlCuBlas::getInstance().dgemm(m, n, k, *(this->getBuffer()), *b));
}

TlDenseGeneralMatrix_CuBLAS::operator TlDenseGeneralMatrix_Eigen() const {
    std::vector<double> c(this->getBuffer()->size());
    TlCuBlas::getInstance().download(*(this->getBuffer()), &(c[0]));
    return TlDenseGeneralMatrix_Eigen(this->numOfRows_, this->numOfCols_, &(c[0]));
}
