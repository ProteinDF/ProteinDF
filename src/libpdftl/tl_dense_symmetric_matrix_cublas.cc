#include "tl_dense_symmetric_matrix_cublas.h"

#include <cassert>
#include <vector>

#include "tl_cublas.h"

namespace {
/// ホストの行列 A * B を、GPU で計算する(A, B は一般行列に展開して送る)
TlDenseGeneralMatrix_Eigen gemm(const TlDenseGeneralMatrix_Eigen& A, const TlDenseGeneralMatrix_Eigen& B) {
    const int m = A.getNumOfRows();
    const int k = A.getNumOfCols();
    const int n = B.getNumOfCols();
    assert(k == B.getNumOfRows());

    const std::vector<double> a = A;  // 列優先
    const std::vector<double> b = B;
    std::vector<double> c(static_cast<std::size_t>(m) * n);
    TlCuBlas::getInstance().dgemm(m, n, k, &(a[0]), &(b[0]), &(c[0]));

    return TlDenseGeneralMatrix_Eigen(m, n, &(c[0]));
}
}  // namespace

// ---------------------------------------------------------------------------
// constructor & destructor
// ---------------------------------------------------------------------------
TlDenseSymmetricMatrix_CuBLAS::TlDenseSymmetricMatrix_CuBLAS(const TlMatrixObject::index_type dim)
    : TlDenseSymmetricMatrix_Eigen(dim) {}

TlDenseSymmetricMatrix_CuBLAS::TlDenseSymmetricMatrix_CuBLAS(const TlDenseSymmetricMatrix_CuBLAS& rhs)
    : TlDenseSymmetricMatrix_Eigen(rhs) {}

TlDenseSymmetricMatrix_CuBLAS::TlDenseSymmetricMatrix_CuBLAS(const TlDenseSymmetricMatrix_Eigen& rhs)
    : TlDenseSymmetricMatrix_Eigen(rhs) {}

TlDenseSymmetricMatrix_CuBLAS::TlDenseSymmetricMatrix_CuBLAS(const TlDenseGeneralMatrix_Eigen& rhs)
    : TlDenseSymmetricMatrix_Eigen(rhs) {}

TlDenseSymmetricMatrix_CuBLAS::~TlDenseSymmetricMatrix_CuBLAS() {}

// ---------------------------------------------------------------------------
// operators
// ---------------------------------------------------------------------------
TlDenseSymmetricMatrix_CuBLAS& TlDenseSymmetricMatrix_CuBLAS::operator=(const TlDenseSymmetricMatrix_CuBLAS& rhs) {
    TlDenseSymmetricMatrix_Eigen::operator=(rhs);
    this->deviceBuffer_.reset();
    return *this;
}

std::shared_ptr<TlCuBlasBuffer> TlDenseSymmetricMatrix_CuBLAS::getDeviceBuffer() const {
    if (!this->deviceBuffer_) {
        // 要素は全体(N x N、列優先)で持っている
        const std::size_t n = static_cast<std::size_t>(this->getNumOfRows()) * this->getNumOfCols();
        this->deviceBuffer_ = TlCuBlas::getInstance().upload(this->data(), n);
    }
    return this->deviceBuffer_;
}

const TlDenseGeneralMatrix_CuBLAS TlDenseSymmetricMatrix_CuBLAS::operator*(const TlDenseSymmetricMatrix_CuBLAS& rhs) const {
    assert(this->getNumOfCols() == rhs.getNumOfRows());
    const int m = this->getNumOfRows();
    const int n = rhs.getNumOfCols();
    const int k = this->getNumOfCols();
    std::shared_ptr<TlCuBlasBuffer> a = this->getDeviceBuffer();
    std::shared_ptr<TlCuBlasBuffer> b = rhs.getDeviceBuffer();
    return TlDenseGeneralMatrix_CuBLAS(m, n, TlCuBlas::getInstance().dgemm(m, n, k, *a, *b));
}

TlDenseSymmetricMatrix_CuBLAS& TlDenseSymmetricMatrix_CuBLAS::operator+=(const TlDenseGeneralMatrix_CuBLAS& rhs) {
    const int n = this->getNumOfRows();
    assert(rhs.getNumOfRows() == n);
    assert(rhs.getNumOfCols() == n);
    std::vector<double> c(rhs.getBuffer()->size());
    TlCuBlas::getInstance().download(*(rhs.getBuffer()), &(c[0]));

    double* p = this->data();
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            // 対称化して加える(列優先)
            p[static_cast<std::size_t>(j) * n + i] +=
                0.5 * (c[static_cast<std::size_t>(j) * n + i] + c[static_cast<std::size_t>(i) * n + j]);
        }
    }
    this->deviceBuffer_.reset();
    return *this;
}

const TlDenseGeneralMatrix_Eigen TlDenseSymmetricMatrix_CuBLAS::operator*(const TlDenseSymmetricMatrix_Eigen& rhs) const {
    return gemm(TlDenseGeneralMatrix_Eigen(*this), TlDenseGeneralMatrix_Eigen(rhs));
}

// ---------------------------------------------------------------------------
// arithmetic
// ---------------------------------------------------------------------------
TlDenseGeneralMatrix_Eigen operator*(const TlDenseGeneralMatrix_Eigen& mat1, const TlDenseSymmetricMatrix_CuBLAS& mat2) {
    return gemm(mat1, TlDenseGeneralMatrix_Eigen(mat2));
}

TlDenseGeneralMatrix_Eigen operator*(const TlDenseSymmetricMatrix_CuBLAS& mat1, const TlDenseGeneralMatrix_Eigen& mat2) {
    return gemm(TlDenseGeneralMatrix_Eigen(mat1), mat2);
}
