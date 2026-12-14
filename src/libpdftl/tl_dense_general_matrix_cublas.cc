#include "tl_dense_general_matrix_cublas.h"

#include <cassert>
#include <vector>

#include "tl_dense_symmetric_matrix_cublas.h"

TlDenseGeneralMatrix_CuBLAS::TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols,
                                                         const std::shared_ptr<TlCuBlasBuffer>& buffer)
    : numOfRows_(numOfRows), numOfCols_(numOfCols), buffer_(buffer) {}

const TlDenseGeneralMatrix_CuBLAS TlDenseGeneralMatrix_CuBLAS::operator*(const TlDenseSymmetricMatrix_CuBLAS& rhs) const {
    assert(this->numOfCols_ == rhs.getNumOfRows());
    const int m = this->numOfRows_;
    const int n = rhs.getNumOfCols();
    const int k = this->numOfCols_;
    std::shared_ptr<TlCuBlasBuffer> b = rhs.getDeviceBuffer();
    return TlDenseGeneralMatrix_CuBLAS(m, n, TlCuBlas::getInstance().dgemm(m, n, k, *(this->buffer_), *b));
}

TlDenseGeneralMatrix_CuBLAS::operator TlDenseGeneralMatrix_Eigen() const {
    std::vector<double> c(this->buffer_->size());
    TlCuBlas::getInstance().download(*(this->buffer_), &(c[0]));
    return TlDenseGeneralMatrix_Eigen(this->numOfRows_, this->numOfCols_, &(c[0]));
}
