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
        // 1 回しか使わない行列では、分解のほうが高くつく。ただし、通常の積(N x N を 4 枚)が GPU に載らない大きさなら、
        // 最初から低ランク(タイル)の経路にする
        const std::size_t n = static_cast<std::size_t>(this->getNumOfRows());
        if (4 * n * n * sizeof(double) <= TlCuBlas::getInstance().getAvailableBytes()) {
            return std::shared_ptr<const TlCuBlasLowRankFactor>();
        }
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
    const std::shared_ptr<const TlCuBlasLowRankFactor> factor = rhs.getLowRankFactorForOperand();
    if (factor) {
        // 低ランク因子があれば、P そのものの GPU コピーも、this の GPU コピーも要らない
        // (this は、行ブロックに分けて送る。GPU には N x N の行列を置かない)
        rhs.deviceBuffer_.reset();
        return TlDenseGeneralMatrix_CuBLAS(m, n, this->data(), factor);
    }
    return TlDenseGeneralMatrix_CuBLAS(m, n, this->getDeviceBuffer(), rhs.getDeviceBuffer(), factor);
}

namespace {
/// K(ホスト、N x N、列優先)に、タイル t(bi x bj、左上が (i0, j0))を加える。i0 != j0 なら、転置したタイルも加える(対称)
void addTile(double* pK, const int n, const int i0, const int j0, const int bi, const int bj, const double* t) {
    const bool diagonal = (i0 == j0);
#pragma omp parallel for
    for (int c = 0; c < bj; ++c) {
        double* col = pK + static_cast<std::size_t>(j0 + c) * n + i0;
        const double* tc = t + static_cast<std::size_t>(c) * bi;
        for (int r = 0; r < bi; ++r) {
            col[r] += tc[r];
        }
    }
    if (!diagonal) {
#pragma omp parallel for
        for (int r = 0; r < bi; ++r) {
            double* row = pK + static_cast<std::size_t>(i0 + r) * n + j0;  // K(j0 + c, i0 + r) = row[c]
            for (int c = 0; c < bj; ++c) {
                row[c] += t[static_cast<std::size_t>(c) * bi + r];
            }
        }
    }
}
}  // namespace

TlDenseSymmetricMatrix_CuBLAS& TlDenseSymmetricMatrix_CuBLAS::operator+=(const TlDenseGeneralMatrix_CuBLAS& rhs) {
    const int n = this->getNumOfRows();
    assert(rhs.getNumOfRows() == n);
    assert(rhs.getNumOfCols() == n);
    double* p = this->data();
    TlCuBlas& cublas = TlCuBlas::getInstance();

    if (rhs.isTiled()) {
        // Y S Y^T を、上三角のタイルだけ計算して(対称)、GPU のメモリが N x N 1 枚に満たなくても足せるようにする
        const TlCuBlasBuffer& Y = *(rhs.getY());
        const TlCuBlasLowRankFactor& factor = *(rhs.getFactor());
        const int rp = factor.numPos;
        const int rn = factor.numNeg;
        const std::size_t offsetN = static_cast<std::size_t>(n) * rp;

        // タイルの大きさ: 使える量の 1/4 まで(最大は `setMaxTileSize`、既定 4096)
        const std::size_t avail = cublas.getAvailableBytes();
        std::size_t tile = static_cast<std::size_t>(std::sqrt(static_cast<double>(avail / 4 / sizeof(double))));
        tile = std::max<std::size_t>(1, std::min<std::size_t>(std::min<std::size_t>(tile, cublas.getMaxTileSize()), n));

        for (int i0 = 0; i0 < n; i0 += static_cast<int>(tile)) {
            const int bi = static_cast<int>(std::min<std::size_t>(tile, n - i0));
            for (int j0 = i0; j0 < n; j0 += static_cast<int>(tile)) {
                const int bj = static_cast<int>(std::min<std::size_t>(tile, n - j0));
                TlCuBlasBuffer T(static_cast<std::size_t>(bi) * bj);
                if (rp > 0) {
                    cublas.gemm(false, true, bi, bj, rp, 1.0, Y.get() + i0, n, Y.get() + j0, n, 0.0, T.get(), bi);
                    if (rn > 0) {
                        cublas.gemm(false, true, bi, bj, rn, -1.0, Y.get() + offsetN + i0, n, Y.get() + offsetN + j0, n,
                                    1.0, T.get(), bi);
                    }
                } else {
                    cublas.gemm(false, true, bi, bj, rn, -1.0, Y.get() + offsetN + i0, n, Y.get() + offsetN + j0, n, 0.0,
                                T.get(), bi);
                }
                addTile(p, n, i0, j0, bi, bj, cublas.downloadToStaging(T));
                cublas.addTileCount(1);
            }
        }
        this->deviceBuffer_.reset();
        return *this;
    }

    const std::size_t numOfElements = rhs.getBuffer()->size();
    const double* c = cublas.downloadToStaging(*(rhs.getBuffer()));

    // 対称行列どうしの積は、丸め誤差を除いて対称。Eigen 版の `K += l * P * l` と同じく、そのまま加える。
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
