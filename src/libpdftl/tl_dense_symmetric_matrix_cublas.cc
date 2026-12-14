#include "tl_dense_symmetric_matrix_cublas.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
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
    this->numOfUsesAsRhs_ = 0;
    this->lowRankDone_ = false;
    this->lowRank_.reset();
    return *this;
}

std::shared_ptr<const TlCuBlasLowRankFactor> TlDenseSymmetricMatrix_CuBLAS::getLowRankFactorForOperand() const {
    ++this->numOfUsesAsRhs_;
    if (this->numOfUsesAsRhs_ < 2) {
        return std::shared_ptr<const TlCuBlasLowRankFactor>();  // 1 回しか使わない行列では、分解のほうが高くつく
    }
    if (!this->lowRankDone_) {
        this->lowRankDone_ = true;

        const int n = this->getNumOfRows();
        Eigen::Map<const Eigen::MatrixXd> A(this->data(), n, n);
        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(A);
        const Eigen::VectorXd& w = es.eigenvalues();
        const double maxAbs = std::max(std::abs(w[0]), std::abs(w[n - 1]));
        const double threshold = 1.0E-12 * maxAbs;

        std::vector<int> pos, neg;
        for (int i = 0; i < n; ++i) {
            if (w[i] > threshold) {
                pos.push_back(i);
            } else if (w[i] < -threshold) {
                neg.push_back(i);
            }
        }
        const int r = static_cast<int>(pos.size() + neg.size());
        if (r > 0 && 2 * r <= n) {  // ランクが N の半分以下のときだけ得をする(4 N^2 r < 2 * 2 N^3)
            std::vector<double> F(static_cast<std::size_t>(n) * r);
            std::size_t col = 0;
            for (std::size_t k = 0; k < pos.size(); ++k, ++col) {
                const double s = std::sqrt(w[pos[k]]);
                for (int i = 0; i < n; ++i) F[col * n + i] = s * es.eigenvectors()(i, pos[k]);
            }
            for (std::size_t k = 0; k < neg.size(); ++k, ++col) {
                const double s = std::sqrt(-w[neg[k]]);
                for (int i = 0; i < n; ++i) F[col * n + i] = s * es.eigenvectors()(i, neg[k]);
            }
            TlCuBlasLowRankFactor* pFactor = new TlCuBlasLowRankFactor();
            pFactor->numPos = static_cast<int>(pos.size());
            pFactor->numNeg = static_cast<int>(neg.size());
            pFactor->F = TlCuBlas::getInstance().upload(&(F[0]), F.size());
            this->lowRank_.reset(pFactor);
        }
    }
    return this->lowRank_;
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
    const std::shared_ptr<const TlCuBlasLowRankFactor> factor = rhs.getLowRankFactorForOperand();
    if (factor) {
        // 低ランク因子があれば、P そのものの GPU コピーは要らない(GPU のメモリを N x N 1 枚ぶん節約する)
        rhs.deviceBuffer_.reset();
        return TlDenseGeneralMatrix_CuBLAS(m, n, a, std::shared_ptr<TlCuBlasBuffer>(), factor);
    }
    return TlDenseGeneralMatrix_CuBLAS(m, n, a, rhs.getDeviceBuffer(), factor);
}

TlDenseSymmetricMatrix_CuBLAS& TlDenseSymmetricMatrix_CuBLAS::operator+=(const TlDenseGeneralMatrix_CuBLAS& rhs) {
    const int n = this->getNumOfRows();
    assert(rhs.getNumOfRows() == n);
    assert(rhs.getNumOfCols() == n);
    const std::size_t numOfElements = rhs.getBuffer()->size();
    const double* c = TlCuBlas::getInstance().downloadToStaging(*(rhs.getBuffer()));

    // 対称行列どうしの積は、丸め誤差を除いて対称。Eigen 版の `K += l * P * l` と同じく、そのまま加える。
    double* p = this->data();
    const std::ptrdiff_t size = static_cast<std::ptrdiff_t>(numOfElements);
#pragma omp parallel for
    for (std::ptrdiff_t i = 0; i < size; ++i) {
        p[i] += c[i];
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
