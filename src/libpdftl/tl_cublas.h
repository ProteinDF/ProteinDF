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

    /// GPU の配列を、ライブラリ内のピン留めメモリ(使い回す)へ戻し、そのポインタを返す。
    /// 次に呼ぶまで有効。毎回ホストのメモリを確保し直す(ページフォルト)コストを避ける。
    const double* downloadToStaging(const TlCuBlasBuffer& buffer);

    /// 低レベルの gemm: C = alpha * op(A) * op(B) + beta * C。すべて GPU 上のポインタ(列優先)。
    /// op は転置の有無。op(A) は m x k、op(B) は k x n。
    void gemm(const bool transA, const bool transB, const int m, const int n, const int k, const double alpha,
              const double* dA, const int lda, const double* dB, const int ldb, const double beta, double* dC,
              const int ldc);

    /// GPU のメモリ(空き・全体、バイト)
    void getDeviceMemory(std::size_t* pFree, std::size_t* pTotal);

    /// このライブラリが GPU に確保してよい量の上限(バイト)。0 なら上限なし(GPU の空きまで)。
    /// 超える確保は、プールを空にしてから、それでも超えるなら、メモリ不足のエラー(std::runtime_error)にする。
    void setMemoryLimit(const std::size_t bytes);
    std::size_t getMemoryLimit() const;

    /// このライブラリが確保した GPU メモリ(バイト。プールに残っている分を含む)と、そのピーク。
    /// cuBLAS 自身の作業領域は含まない。
    std::size_t getAllocatedBytes() const;
    std::size_t getPeakBytes() const;

    /// 低ランク経路のタイルの一辺の上限(要素数)。既定 4096。小さくすると、小さい系でも複数タイルの経路を通せる(テスト用)
    void setMaxTileSize(const int size);
    int getMaxTileSize() const;

    /// 低ランク経路で、K への足し込みを GPU 上で行う(true、既定)か、CV ごとにホストへ戻して足す(false)か。
    /// GPU 上で行うのは、N x N の K が GPU に載るときだけ(載らなければ、この設定にかかわらずホストで足す)
    void setDeviceAccumulation(const bool enable);
    bool isDeviceAccumulation() const;

    /// GPU 上の K をホストへ戻して足した回数(診断用)
    void addFlushCount(const long n);
    long getFlushCount() const;

    /// 低ランク経路で計算したタイルの数(診断用)
    void addTileCount(const long n);
    long getTileCount() const;

    /// P の低ランク因子を作った回数・ランク・時間の統計(診断用)
    void addFactorStat(const bool byCholesky, const int rank, const double seconds);
    std::string getFactorReport() const;

    /// いま新しく確保できる量(バイト): GPU の空きと、memory_limit から確保済みを引いた量の小さいほう
    std::size_t getAvailableBytes();

    /// ホストの N x N 行列(列優先)の行ブロック [firstRow, firstRow + numOfRows) を、GPU の numOfRows x N の配列
    /// (leading dimension = numOfRows)に写す
    void uploadRows(double* dDst, const double* pHost, const int n, const int firstRow, const int numOfRows);

    /// ホストの大きな配列(N x N の `l` など)の確保で起きるページフォルトを減らすため、glibc の malloc を調整する
    /// (大きな配列も mmap にせず、解放したメモリを OS に返さずに再利用する)。glibc でなければ何もしない。
    /// 代償として、プロセスのメモリ使用量(RSS)は、ピークから下がらなくなる。
    /// 戻り値は、調整したかどうか。
    bool setHostMallocTuning(const bool enable);

    /// cudaMalloc の回数、プールからの再利用の回数、プールを空にした回数(診断用)
    std::string getAllocationReport() const;

    /// プールに残っている(使っていない)GPU メモリを解放する
    void trimPool();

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
