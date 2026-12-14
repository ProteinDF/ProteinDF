#ifndef TL_CUBLAS_H
#define TL_CUBLAS_H

#include <cstddef>
#include <memory>
#include <string>

/// cuBLAS を使った行列積(dgemm)。
/// ホスト側の列優先の配列を受け取り、GPU で計算して、結果をホストへ戻す。
/// 入力のホスト配列を GPU に写すバッファは、サイズが増えるときだけ確保し直す。
///
/// プロセスごとに 1 つの GPU(`cudaSetDevice` で選んだもの)を使う。
/// エミュレーション(`CUBLAS_COMPUTE_64F_EMULATED_FIXEDPOINT`)の指定は、`setEmulation()` で変える。
/// GPU 上の double 配列(RAII)。確保・解放は `TlCuBlas` が持つプールを通す(同じ大きさの確保を繰り返しても cudaMalloc を呼ばない)。
class TlCuBlasBuffer {
public:
    explicit TlCuBlasBuffer(const std::size_t numOfElements);
    ~TlCuBlasBuffer();

    double* get() const {
        return this->ptr_;
    }
    std::size_t size() const {
        return this->size_;
    }

private:
    TlCuBlasBuffer(const TlCuBlasBuffer&);             // not defined
    TlCuBlasBuffer& operator=(const TlCuBlasBuffer&);  // not defined

    double* ptr_;
    std::size_t size_;
};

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

    /// ホストの配列(n 要素)を GPU に写す
    std::shared_ptr<TlCuBlasBuffer> upload(const double* pHost, const std::size_t n);

    /// GPU の配列をホストに戻す(buffer.size() 要素)
    void download(const TlCuBlasBuffer& buffer, double* pHost);

    /// C(m x n) = A(m x k) * B(k x n)。A, B, C すべて GPU 上(転送しない)。列優先。
    std::shared_ptr<TlCuBlasBuffer> dgemm(const int m, const int n, const int k, const TlCuBlasBuffer& A,
                                          const TlCuBlasBuffer& B);

    /// GPU のメモリのプール(TlCuBlasBuffer が使う)
    double* allocate(const std::size_t n);
    void release(double* p, const std::size_t n);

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
