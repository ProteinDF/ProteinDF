#include "tl_dense_symmetric_matrix_cublas.h"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <chrono>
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


namespace {
/// ピボット付き不完全コレスキー: P ≈ L L^T(L は n x r、列優先)。P は n x n の全要素(列優先)。
/// 残りの対角の和が 1e-12 * trace(P) 以下になったら止める。r が n / 2 を超える、対角が負、または検算に通らない
/// (半正定値でない)ときは false を返す(呼び出し側が固有値分解に切り替える)。費用は約 n * r^2。
bool pivotedCholesky(const double* P, const int n, std::vector<double>* pL, int* pRank) {
    const std::size_t N = static_cast<std::size_t>(n);
    const int maxRank = n / 2;
    std::vector<double>& L = *pL;
    L.clear();

    std::vector<double> d(N);
    double trace0 = 0.0;
    for (int i = 0; i < n; ++i) {
        d[i] = P[static_cast<std::size_t>(i) * N + i];
        trace0 += d[i];
    }
    if (!(trace0 > 0.0)) {
        return false;
    }
    const double tolerance = 1.0E-12 * trace0;

    std::vector<double> col(N);
    int r = 0;
    for (;; ++r) {
        double trace = 0.0;
        int p = 0;
        double dmax = -1.0;
        for (int i = 0; i < n; ++i) {
            trace += d[i];
            if (d[i] > dmax) {
                dmax = d[i];
                p = i;
            }
        }
        if (dmax < -1.0E-10 * trace0) {
            return false;  // 半正定値でない
        }
        if (trace <= tolerance) {
            break;
        }
        if (r >= maxRank) {
            return false;  // ランクが大きすぎる(低ランクの利点がない)
        }

        // ピボット列: P[:, p] - L[:, 0:r] * L[p, 0:r]^T(行ブロックごとに並列。L の列を順に読む)
        L.resize((static_cast<std::size_t>(r) + 1) * N);
        const double* Pp = P + static_cast<std::size_t>(p) * N;
        const double scale = 1.0 / std::sqrt(dmax);
        double* newCol = &(L[static_cast<std::size_t>(r) * N]);
#pragma omp parallel for schedule(static) if (N * (r + 1) > 200000)
        for (int block = 0; block < static_cast<int>((N + 255) / 256); ++block) {
            const std::size_t i0 = static_cast<std::size_t>(block) * 256;
            const std::size_t i1 = std::min(N, i0 + 256);
            for (std::size_t i = i0; i < i1; ++i) col[i] = Pp[i];
            for (int j = 0; j < r; ++j) {
                const double* Lj = &(L[static_cast<std::size_t>(j) * N]);
                const double coef = Lj[p];
                for (std::size_t i = i0; i < i1; ++i) col[i] -= coef * Lj[i];
            }
            for (std::size_t i = i0; i < i1; ++i) {
                newCol[i] = col[i] * scale;
                d[i] -= newCol[i] * newCol[i];
            }
        }
        d[p] = 0.0;
    }
    if (r == 0) {
        return false;
    }

    // 検算(ランダムなベクトル z で、P z と L (L^T z) を比べる)。半正定値でない P で、残差のトレースだけが小さい場合を弾く
    for (int t = 0; t < 3; ++t) {
        std::vector<double> z(N), pz(N, 0.0), ltz(r, 0.0), lltz(N, 0.0);
        unsigned long long seed = 88172645463325252ULL + 7919ULL * t;
        for (std::size_t i = 0; i < N; ++i) {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            z[i] = static_cast<double>(seed % 2000001ULL) / 1000000.0 - 1.0;
        }
#pragma omp parallel for schedule(static)
        for (int block = 0; block < static_cast<int>((N + 255) / 256); ++block) {
            const std::size_t i0 = static_cast<std::size_t>(block) * 256;
            const std::size_t i1 = std::min(N, i0 + 256);
            for (std::size_t j = 0; j < N; ++j) {
                const double zj = z[j];
                const double* Pj = P + j * N;
                for (std::size_t i = i0; i < i1; ++i) pz[i] += Pj[i] * zj;
            }
        }
        for (int j = 0; j < r; ++j) {
            const double* Lj = &(L[static_cast<std::size_t>(j) * N]);
            double s = 0.0;
            for (std::size_t i = 0; i < N; ++i) s += Lj[i] * z[i];
            ltz[j] = s;
        }
        for (int j = 0; j < r; ++j) {
            const double* Lj = &(L[static_cast<std::size_t>(j) * N]);
            for (std::size_t i = 0; i < N; ++i) lltz[i] += Lj[i] * ltz[j];
        }
        double errNorm = 0.0;
        double refNorm = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            errNorm += (pz[i] - lltz[i]) * (pz[i] - lltz[i]);
            refNorm += pz[i] * pz[i];
        }
        if (!(std::sqrt(errNorm) <= 1.0E-10 * std::sqrt(refNorm))) {
            return false;
        }
    }
    *pRank = r;
    return true;
}
}  // namespace

// ---------------------------------------------------------------------------
// constructor & destructor
// ---------------------------------------------------------------------------
TlDenseSymmetricMatrix_CuBLAS::TlDenseSymmetricMatrix_CuBLAS(const TlMatrixObject::index_type dim)
    : TlDenseSymmetricMatrix_Eigen(dim) {}

namespace {
/// コピー元に GPU 上の足し込みが残っていれば、先にホストへ戻す
const TlDenseSymmetricMatrix_CuBLAS& flushed(const TlDenseSymmetricMatrix_CuBLAS& m) {
    const_cast<TlDenseSymmetricMatrix_CuBLAS&>(m).flushDevice();
    return m;
}
}  // namespace

TlDenseSymmetricMatrix_CuBLAS::TlDenseSymmetricMatrix_CuBLAS(const TlDenseSymmetricMatrix_CuBLAS& rhs)
    : TlDenseSymmetricMatrix_Eigen(flushed(rhs)) {}

TlDenseSymmetricMatrix_CuBLAS::TlDenseSymmetricMatrix_CuBLAS(const TlDenseSymmetricMatrix_Eigen& rhs)
    : TlDenseSymmetricMatrix_Eigen(rhs) {}

TlDenseSymmetricMatrix_CuBLAS::TlDenseSymmetricMatrix_CuBLAS(const TlDenseGeneralMatrix_Eigen& rhs)
    : TlDenseSymmetricMatrix_Eigen(rhs) {}

TlDenseSymmetricMatrix_CuBLAS::~TlDenseSymmetricMatrix_CuBLAS() {}

// ---------------------------------------------------------------------------
// operators
// ---------------------------------------------------------------------------
TlDenseSymmetricMatrix_CuBLAS& TlDenseSymmetricMatrix_CuBLAS::operator=(const TlDenseSymmetricMatrix_CuBLAS& rhs) {
    if (this == &rhs) {
        return *this;
    }
    TlDenseSymmetricMatrix_Eigen::operator=(flushed(rhs));
    this->kDevice_.reset();  // 上書きするので、GPU 上の足し込みは捨てる
    this->kDeviceInit_ = false;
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
        typedef std::chrono::steady_clock Clock;
        TlCuBlas& cublas = TlCuBlas::getInstance();

        // 1. ピボット付き不完全コレスキー(P が半正定値のとき。費用 n * r^2)
        {
            const Clock::time_point t0 = Clock::now();
            std::vector<double> L;
            int r = 0;
            if (pivotedCholesky(this->data(), n, &L, &r)) {
                TlCuBlasLowRankFactor* pFactor = new TlCuBlasLowRankFactor();
                pFactor->numPos = r;
                pFactor->numNeg = 0;
                pFactor->F = cublas.upload(&(L[0]), static_cast<std::size_t>(n) * r);
                this->lowRank_.reset(pFactor);
                cublas.addFactorStat(true, r, std::chrono::duration<double>(Clock::now() - t0).count());
                return this->lowRank_;
            }
        }

        // 2. 固有値分解(P が半正定値でないとき、またはコレスキーが使えないとき。費用 n^3)
        const Clock::time_point t0 = Clock::now();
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
            pFactor->F = cublas.upload(&(F[0]), F.size());
            this->lowRank_.reset(pFactor);
        }
        cublas.addFactorStat(false, r, std::chrono::duration<double>(Clock::now() - t0).count());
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

void TlDenseSymmetricMatrix_CuBLAS::flushDevice() {
    if (!this->kDevice_) {
        return;
    }
    if (this->kDeviceInit_) {
        TlCuBlas& cublas = TlCuBlas::getInstance();
        const double* c = cublas.downloadToStaging(*(this->kDevice_));
        double* p = this->data();
        const std::ptrdiff_t size = static_cast<std::ptrdiff_t>(this->kDevice_->size());
#pragma omp parallel for
        for (std::ptrdiff_t i = 0; i < size; ++i) {
            p[i] += c[i];
        }
        cublas.addFlushCount(1);
    }
    this->kDevice_.reset();
    this->kDeviceInit_ = false;
}

TlDenseSymmetricMatrix_CuBLAS& TlDenseSymmetricMatrix_CuBLAS::operator*=(const double coef) {
    this->flushDevice();
    TlDenseSymmetricMatrix_Eigen::operator*=(coef);
    return *this;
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

        // N x N の K が GPU に載るなら、CV ごとにホストへ戻さず、GPU 上の K に足し込む(`flushDevice()` で 1 回だけ戻す)。
        // 載る目安: 使える量の半分まで(ほかに Y と cuBLAS の作業領域が要る)
        if (cublas.isDeviceAccumulation()) {
            const std::size_t bytesNN = static_cast<std::size_t>(n) * n * sizeof(double);
            if (this->kDevice_ || bytesNN <= cublas.getAvailableBytes() / 2) {
                if (!this->kDevice_) {
                    this->kDevice_.reset(new TlCuBlasBuffer(static_cast<std::size_t>(n) * n));
                    this->kDeviceInit_ = false;
                }
                double beta = this->kDeviceInit_ ? 1.0 : 0.0;
                if (rp > 0) {
                    cublas.gemm(false, true, n, n, rp, 1.0, Y.get(), n, Y.get(), n, beta, this->kDevice_->get(), n);
                    beta = 1.0;
                }
                if (rn > 0) {
                    cublas.gemm(false, true, n, n, rn, -1.0, Y.get() + offsetN, n, Y.get() + offsetN, n, beta,
                                this->kDevice_->get(), n);
                    beta = 1.0;
                }
                this->kDeviceInit_ = (beta == 1.0);
                this->deviceBuffer_.reset();
                return *this;
            }
        }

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
