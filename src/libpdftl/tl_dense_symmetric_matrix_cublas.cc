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
