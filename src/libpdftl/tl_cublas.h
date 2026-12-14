#ifndef TL_CUBLAS_H
#define TL_CUBLAS_H

#include <cstddef>
#include <string>

/// cuBLAS を使った行列積(dgemm)。
/// ホスト側の列優先の配列を受け取り、GPU で計算して、結果をホストへ戻す。
/// 入力のホスト配列を GPU に写すバッファは、サイズが増えるときだけ確保し直す。
///
/// プロセスごとに 1 つの GPU(`cudaSetDevice` で選んだもの)を使う。
/// エミュレーション(`CUBLAS_COMPUTE_64F_EMULATED_FIXEDPOINT`)の指定は、`setEmulation()` で変える。
class TlCuBlas {
public:
    static TlCuBlas& getInstance();

    /// FP64 の行列積を、整数 Tensor Core 上の模擬で行う(true、既定)か、通常の FP64 で行う(false)か
    void setEmulation(const bool yes);
    bool isEmulation() const;

    /// 使う GPU の番号を選ぶ(最初の呼び出しの前に行う)
    void setDevice(const int id);

    /// 使っている GPU の情報(ログ用)
    std::string getDeviceInfo();

    /// C(m x n) = A(m x k) * B(k x n)。すべて列優先(LAPACK 形式)で、leading dimension は行数。
    void dgemm(const int m, const int n, const int k, const double* pA, const double* pB, double* pC);

private:
    TlCuBlas();
    ~TlCuBlas();
    TlCuBlas(const TlCuBlas&);             // not defined
    TlCuBlas& operator=(const TlCuBlas&);  // not defined

    void initialize();
    void reserve(const std::size_t sizeA, const std::size_t sizeB, const std::size_t sizeC);

private:
    struct Impl;
    Impl* pImpl_;
    bool isEmulation_;
    int deviceId_;
};

#endif  // TL_CUBLAS_H
