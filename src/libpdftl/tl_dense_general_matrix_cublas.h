#ifndef TL_DENSE_GENERAL_MATRIX_CUBLAS_H
#define TL_DENSE_GENERAL_MATRIX_CUBLAS_H

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif  // HAVE_CONFIG_H

#include <memory>

#include "tl_cublas.h"
#include "tl_dense_general_matrix_eigen.h"

class TlDenseSymmetricMatrix_CuBLAS;

/// GPU 上にだけある一般行列(行列積の途中結果)。
///
/// `TlDenseSymmetricMatrix_CuBLAS` どうしの積の結果を、ホストに戻さずに GPU に置いたまま、次の行列積や
/// `TlDenseSymmetricMatrix_CuBLAS::operator+=` に渡すために使う(`K += l * P * l` の中間結果 `l * P` の往復を省く)。
/// 要素の参照・変更はできない。ホストの行列が必要なときは `TlDenseGeneralMatrix_Eigen` へ変換する(GPU から戻す)。
class TlDenseGeneralMatrix_CuBLAS {
public:
    TlDenseGeneralMatrix_CuBLAS(const int numOfRows, const int numOfCols,
                                const std::shared_ptr<TlCuBlasBuffer>& buffer);

    int getNumOfRows() const {
        return this->numOfRows_;
    }
    int getNumOfCols() const {
        return this->numOfCols_;
    }
    const std::shared_ptr<TlCuBlasBuffer>& getBuffer() const {
        return this->buffer_;
    }

    /// GPU 上の積
    const TlDenseGeneralMatrix_CuBLAS operator*(const TlDenseSymmetricMatrix_CuBLAS& rhs) const;

    /// ホストの行列へ戻す(GPU からの転送)
    operator TlDenseGeneralMatrix_Eigen() const;

private:
    int numOfRows_;
    int numOfCols_;
    std::shared_ptr<TlCuBlasBuffer> buffer_;
};

#endif  // TL_DENSE_GENERAL_MATRIX_CUBLAS_H
