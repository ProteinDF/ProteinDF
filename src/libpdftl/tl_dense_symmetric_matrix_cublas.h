#ifndef TL_DENSE_SYMMETRIC_MATRIX_CUBLAS_H
#define TL_DENSE_SYMMETRIC_MATRIX_CUBLAS_H

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif  // HAVE_CONFIG_H

#include <memory>

#include "tl_cublas.h"
#include "tl_dense_general_matrix_cublas.h"
#include "tl_dense_general_matrix_eigen.h"
#include "tl_dense_symmetric_matrix_eigen.h"

/// 行列積だけを cuBLAS(GPU)で行う対称行列。
///
/// 行列積の相手(オペランド)にした行列は、最初に使われたときに GPU へ写し、そのコピーを使い回す
/// (`K += l * P * l` の `l` を 2 回目以降、`P` を CV の数だけ繰り返し写さない)。
/// 前提: オペランドとして使い始めた後は、その行列の値を変更しない(代入・コピーではコピーを破棄する)。
/// `P` が積の右辺として 2 回以上使われると、`P` を固有値分解して低ランクの因子 F(絶対値の小さい固有値は落とす)を作り、
/// `l * P * l` を `(l F)(l F)^T`(負の固有値の分は引く)で計算する。ランクが小さい(占有軌道の数など)ほど演算量が減る。
/// `l * P` の結果は GPU に置いたまま(`TlDenseGeneralMatrix_CuBLAS`)次の積に渡し、`K += ...` の時点でホストへ戻す。
///
/// 要素の保持・入出力・加減算などは `TlDenseSymmetricMatrix_Eigen`(ホスト側。Eigen は同梱のヘッダで使えるので、
/// LAPACK・BLAS には依存しない)をそのまま使い、
/// 行列積 `operator*` だけを `TlCuBlas::dgemm()` に置き換える。
/// `DfCdkMatrix` の K 行列の組み立て(`K += l * P * l`)の一時行列(`TempDenseSymmetricMatrix`)に使う。
class TlDenseSymmetricMatrix_CuBLAS : public TlDenseSymmetricMatrix_Eigen {
    // ---------------------------------------------------------------------------
    // constructor & destructor
    // ---------------------------------------------------------------------------
public:
    explicit TlDenseSymmetricMatrix_CuBLAS(const TlMatrixObject::index_type dim = 1);
    TlDenseSymmetricMatrix_CuBLAS(const TlDenseSymmetricMatrix_CuBLAS& rhs);
    TlDenseSymmetricMatrix_CuBLAS(const TlDenseSymmetricMatrix_Eigen& rhs);
    TlDenseSymmetricMatrix_CuBLAS(const TlDenseGeneralMatrix_Eigen& rhs);

    virtual ~TlDenseSymmetricMatrix_CuBLAS();

    // ---------------------------------------------------------------------------
    // operators
    // ---------------------------------------------------------------------------
public:
    TlDenseSymmetricMatrix_CuBLAS& operator=(const TlDenseSymmetricMatrix_CuBLAS& rhs);

    /// 対称行列どうしの積(結果は一般に対称ではない)。結果はホストに戻す。
    const TlDenseGeneralMatrix_Eigen operator*(const TlDenseSymmetricMatrix_Eigen& rhs) const;

    /// 同上。結果は GPU に置いたままにする。
    const TlDenseGeneralMatrix_CuBLAS operator*(const TlDenseSymmetricMatrix_CuBLAS& rhs) const;

    /// GPU 上に足し込んだ分があれば、先にホストへ戻して足す(`flushDevice()`)
    TlDenseSymmetricMatrix_CuBLAS& operator*=(const double coef);

    using TlDenseSymmetricMatrix_Eigen::operator+=;
    /// GPU 上の積の結果を加える。ここでホストへ戻す。
    TlDenseSymmetricMatrix_CuBLAS& operator+=(const TlDenseGeneralMatrix_CuBLAS& rhs);

    /// 低ランク経路の `K += ...` を GPU 上の N x N に足し込んでいる間(`isDeviceAccumulating()`)、ホスト側の要素は
    /// その分だけ古い。ホストの要素を読む・変える前に、これを呼ぶ(GPU の分をホストへ戻して足し、GPU の分は破棄する)。
    /// `operator*=`・コピー・代入では自動で呼ぶ。それ以外(`get`・`data` など、基底クラスのメンバー)では呼ばないので、
    /// 足し込みのあとにそれらを使う前に、呼び出し側が呼ぶこと。
    void flushDevice();
    bool isDeviceAccumulating() const {
        return static_cast<bool>(this->kDevice_);
    }

    /// 要素(N x N、列優先)のホスト側の先頭。積の右辺が同じ行列かどうかの判定に使う
    const double* hostData() const {
        return this->data();
    }

    /// GPU 上のコピー(未作成なら作る)
    std::shared_ptr<TlCuBlasBuffer> getDeviceBuffer() const;

private:
    /// 積の右辺として 2 回目以降に使われたとき、低ランク因子(使える場合のみ)を返す。それ以外は NULL。
    std::shared_ptr<const TlCuBlasLowRankFactor> getLowRankFactorForOperand() const;

private:
    /// 低ランク経路の足し込み先(GPU 上の N x N)。未作成(NULL)なら、ホストの要素が最新
    std::shared_ptr<TlCuBlasBuffer> kDevice_;
    bool kDeviceInit_ = false;  // kDevice_ に最初の積を書き込み済みか(最初は beta = 0)
    mutable std::shared_ptr<TlCuBlasBuffer> deviceBuffer_;
    mutable int numOfUsesAsRhs_ = 0;
    mutable bool lowRankDone_ = false;
    mutable std::shared_ptr<const TlCuBlasLowRankFactor> lowRank_;
};

// ---------------------------------------------------------------------------
// arithmetic
// ---------------------------------------------------------------------------
TlDenseGeneralMatrix_Eigen operator*(const TlDenseGeneralMatrix_Eigen& mat1,
                                      const TlDenseSymmetricMatrix_CuBLAS& mat2);
TlDenseGeneralMatrix_Eigen operator*(const TlDenseSymmetricMatrix_CuBLAS& mat1,
                                      const TlDenseGeneralMatrix_Eigen& mat2);

#endif  // TL_DENSE_SYMMETRIC_MATRIX_CUBLAS_H
