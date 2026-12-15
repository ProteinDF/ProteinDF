#ifndef TL_DENSE_GENERAL_MATRIX_CUBLAS_H
#define TL_DENSE_GENERAL_MATRIX_CUBLAS_H

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif  // HAVE_CONFIG_H

#include <memory>

#include "tl_cublas.h"
#include "tl_dense_general_matrix_eigen.h"

class TlDenseSymmetricMatrix_CuBLAS;

/// 対称行列 P の低ランク分解 P = F+ F+^T - F-^T F- (固有値分解で、絶対値の小さい固有値を落としたもの)。
/// F は N x (numPos + numNeg) で、正の固有値の列(sqrt(λ) u)が先、負の固有値の列(sqrt(|λ|) u)が後。GPU 上。
struct TlCuBlasLowRankFactor {
    int numPos;
    int numNeg;
    std::shared_ptr<TlCuBlasBuffer> F;
};

/// GPU 上にだけある一般行列(行列積の途中結果)。
///
/// `TlDenseSymmetricMatrix_CuBLAS` どうしの積の結果を、ホストに戻さずに GPU に置いたまま、次の行列積や
/// `TlDenseSymmetricMatrix_CuBLAS::operator+=` に渡すために使う(`K += l * P * l` の中間結果 `l * P` の往復を省く)。
/// 要素の参照・変更はできない。ホストの行列が必要なときは `TlDenseGeneralMatrix_Eigen` へ変換する(GPU から戻す)。
class TlDenseGeneralMatrix_CuBLAS {
public:
    TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols,
                                const std::shared_ptr<TlCuBlasBuffer>& buffer);

    /// 積 lhs * rhs を、まだ計算していない形で持つ。`factor` があり、続く積の右辺が lhs と同じ行列なら、
    /// lhs * P * lhs を (lhs F)(lhs F)^T(F は P の低ランク因子)として計算する。それ以外は普通の積。
    TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols, const std::shared_ptr<TlCuBlasBuffer>& lhs,
                                const std::shared_ptr<TlCuBlasBuffer>& rhs,
                                const std::shared_ptr<const TlCuBlasLowRankFactor>& factor);

    /// 低ランク因子があり、`lhs`(ホストの行列。この積の間、生きていること)に右から掛ける積。GPU には N x N を置かない。
    /// 続く積の右辺が `lhs` 自身なら、lhs * P * lhs を、タイルに分けて計算する(`isTiled()`)。
    TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols, const double* hostLhs,
                                const std::shared_ptr<const TlCuBlasLowRankFactor>& factor);

    /// lhs * P * lhs = Y S Y^T (Y = lhs F: N x r、GPU 上)。N x N の積そのものは、必要になるまで作らない。
    TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols, const std::shared_ptr<TlCuBlasBuffer>& Y,
                                const std::shared_ptr<const TlCuBlasLowRankFactor>& factor);

    bool isTiled() const {
        return static_cast<bool>(this->Y_);
    }
    const std::shared_ptr<TlCuBlasBuffer>& getY() const {
        return this->Y_;
    }
    const std::shared_ptr<const TlCuBlasLowRankFactor>& getFactor() const {
        return this->factor_;
    }

    int getNumOfRows() const {
        return this->numOfRows_;
    }
    int getNumOfCols() const {
        return this->numOfCols_;
    }
    /// 要素の GPU バッファ(積が未計算なら、ここで計算する)
    const std::shared_ptr<TlCuBlasBuffer>& getBuffer() const;

    /// GPU 上の積
    const TlDenseGeneralMatrix_CuBLAS operator*(const TlDenseSymmetricMatrix_CuBLAS& rhs) const;

    /// ホストの行列へ戻す(GPU からの転送)
    operator TlDenseGeneralMatrix_Eigen() const;

private:
    int numOfRows_;
    int numOfCols_;
    mutable std::shared_ptr<TlCuBlasBuffer> buffer_;
    // 積が未計算のときの材料
    std::shared_ptr<TlCuBlasBuffer> lhs_;
    std::shared_ptr<TlCuBlasBuffer> rhs_;
    std::shared_ptr<const TlCuBlasLowRankFactor> factor_;
    const double* hostLhs_ = NULL;
    std::shared_ptr<TlCuBlasBuffer> Y_;
};

#endif  // TL_DENSE_GENERAL_MATRIX_CUBLAS_H
