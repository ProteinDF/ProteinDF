#ifdef HAVE_CONFIG_H
#include "config.h"
#endif  // HAVE_CONFIG_H

#include "tl_cublas.h"

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <climits>
#include <map>
#ifdef __GLIBC__
#include <malloc.h>
#endif  // __GLIBC__

#include <sstream>
#include <stdexcept>
#include <string>

namespace {
void checkCuda(const cudaError_t status, const char* pFile, const int line) {
    if (status != cudaSuccess) {
        std::ostringstream ss;
        ss << "CUDA error: " << cudaGetErrorString(status) << " @" << pFile << "," << line;
        throw std::runtime_error(ss.str());
    }
}

void checkCublas(const cublasStatus_t status, const char* pFile, const int line) {
    if (status != CUBLAS_STATUS_SUCCESS) {
        std::ostringstream ss;
        ss << "cuBLAS error: status=" << static_cast<int>(status) << " @" << pFile << "," << line;
        throw std::runtime_error(ss.str());
    }
}
}  // namespace

#define TL_CUDA_CHECK(x) checkCuda((x), __FILE__, __LINE__)
#define TL_CUBLAS_CHECK(x) checkCublas((x), __FILE__, __LINE__)

struct TlCuBlas::Impl {
    Impl() : handle(NULL), dA(NULL), dB(NULL), dC(NULL), sizeA(0), sizeB(0), sizeC(0) {}

    cublasHandle_t handle;
    double* dA;
    double* dB;
    double* dC;
    std::size_t sizeA;  // 確保済みの要素数
    std::size_t sizeB;
    std::size_t sizeC;
    double* staging = NULL;  // ピン留めのホストメモリ
    std::size_t stagingSize = 0;
    int maxTileSize = 4096;
    bool deviceAccumulation = true;
    long numFlush = 0;
    long tileCount = 0;
    long numMalloc = 0, numReuse = 0, numTrim = 0;
    long numCholesky = 0, numEigen = 0, rankCholesky = 0, rankEigen = 0;
    double secCholesky = 0.0, secEigen = 0.0;
    std::size_t memoryLimit = 0;
    std::size_t allocatedBytes = 0;  // cudaMalloc 済みの量(プールの分を含む)
    std::size_t peakBytes = 0;
    std::multimap<std::size_t, double*> pool;  // 解放済みの GPU 配列(要素数 -> ポインタ)
};

TlCuBlas& TlCuBlas::getInstance() {
    static TlCuBlas instance;
    return instance;
}

TlCuBlas::TlCuBlas() : pImpl_(new Impl()), isEmulation_(true), deviceId_(0) {}

TlCuBlas::~TlCuBlas() {
    if (this->pImpl_->handle != NULL) {
        cublasDestroy(this->pImpl_->handle);
        cudaFree(this->pImpl_->dA);
        cudaFree(this->pImpl_->dB);
        cudaFree(this->pImpl_->dC);
        cudaFreeHost(this->pImpl_->staging);
        for (std::multimap<std::size_t, double*>::iterator it = this->pImpl_->pool.begin();
             it != this->pImpl_->pool.end(); ++it) {
            cudaFree(it->second);
        }
    }
    delete this->pImpl_;
    this->pImpl_ = NULL;
}

void TlCuBlas::setEmulation(const bool yes) {
    this->isEmulation_ = yes;
}

bool TlCuBlas::isEmulation() const {
    return this->isEmulation_;
}

void TlCuBlas::setDevice(const int id) {
    if (this->pImpl_->handle != NULL) {
        throw std::runtime_error("TlCuBlas::setDevice() must be called before the first use.");
    }
    this->deviceId_ = id;
}

void TlCuBlas::initialize() {
    if (this->pImpl_->handle != NULL) {
        return;
    }
    int numOfDevices = 0;
    const cudaError_t status = cudaGetDeviceCount(&numOfDevices);
    if ((status != cudaSuccess) || (numOfDevices < 1)) {
        throw std::runtime_error("cuBLAS: no CUDA device is available. (linear_algebra_package/K = cublas needs a GPU)");
    }
    TL_CUDA_CHECK(cudaSetDevice(this->deviceId_));
    TL_CUBLAS_CHECK(cublasCreate(&(this->pImpl_->handle)));
}

std::string TlCuBlas::getDeviceInfo() {
    this->initialize();
    cudaDeviceProp prop;
    TL_CUDA_CHECK(cudaGetDeviceProperties(&prop, this->deviceId_));
    std::ostringstream ss;
    ss << prop.name << " (compute capability " << prop.major << "." << prop.minor << ", "
       << (prop.totalGlobalMem >> 20) << " MiB)";
    return ss.str();
}

void TlCuBlas::reserve(const std::size_t sizeA, const std::size_t sizeB, const std::size_t sizeC) {
    Impl& impl = *(this->pImpl_);
    if (sizeA > impl.sizeA) {
        TL_CUDA_CHECK(cudaFree(impl.dA));
        TL_CUDA_CHECK(cudaMalloc(reinterpret_cast<void**>(&impl.dA), sizeA * sizeof(double)));
        impl.sizeA = sizeA;
    }
    if (sizeB > impl.sizeB) {
        TL_CUDA_CHECK(cudaFree(impl.dB));
        TL_CUDA_CHECK(cudaMalloc(reinterpret_cast<void**>(&impl.dB), sizeB * sizeof(double)));
        impl.sizeB = sizeB;
    }
    if (sizeC > impl.sizeC) {
        TL_CUDA_CHECK(cudaFree(impl.dC));
        TL_CUDA_CHECK(cudaMalloc(reinterpret_cast<void**>(&impl.dC), sizeC * sizeof(double)));
        impl.sizeC = sizeC;
    }
}

void TlCuBlas::dgemm(const int m, const int n, const int k, const double* pA, const double* pB, double* pC) {
    this->initialize();
    Impl& impl = *(this->pImpl_);

    const std::size_t sizeA = static_cast<std::size_t>(m) * k;
    const std::size_t sizeB = static_cast<std::size_t>(k) * n;
    const std::size_t sizeC = static_cast<std::size_t>(m) * n;
    this->reserve(sizeA, sizeB, sizeC);

    TL_CUDA_CHECK(cudaMemcpy(impl.dA, pA, sizeA * sizeof(double), cudaMemcpyHostToDevice));
    TL_CUDA_CHECK(cudaMemcpy(impl.dB, pB, sizeB * sizeof(double), cudaMemcpyHostToDevice));

    const double alpha = 1.0;
    const double beta = 0.0;
    const cublasComputeType_t computeType =
        this->isEmulation_ ? CUBLAS_COMPUTE_64F_EMULATED_FIXEDPOINT : CUBLAS_COMPUTE_64F;
    TL_CUBLAS_CHECK(cublasGemmEx(impl.handle, CUBLAS_OP_N, CUBLAS_OP_N, m, n, k, &alpha,
                                 impl.dA, CUDA_R_64F, m, impl.dB, CUDA_R_64F, k, &beta,
                                 impl.dC, CUDA_R_64F, m, computeType, CUBLAS_GEMM_DEFAULT));

    TL_CUDA_CHECK(cudaMemcpy(pC, impl.dC, sizeC * sizeof(double), cudaMemcpyDeviceToHost));
}

// ---------------------------------------------------------------------------
// device buffers
// ---------------------------------------------------------------------------
namespace {
std::string mib(const std::size_t bytes) {
    std::ostringstream ss;
    ss << (bytes >> 20) << " MiB";
    return ss.str();
}
}  // namespace

double* TlCuBlas::allocate(const std::size_t n) {
    this->initialize();
    Impl& impl = *(this->pImpl_);
    std::multimap<std::size_t, double*>::iterator it = impl.pool.find(n);
    if (it != impl.pool.end()) {
        double* p = it->second;
        impl.pool.erase(it);
        ++impl.numReuse;
        return p;
    }

    const std::size_t bytes = n * sizeof(double);
    if ((impl.memoryLimit > 0) && (impl.allocatedBytes + bytes > impl.memoryLimit)) {
        this->trimPool();  // 使っていない分を返してから、もう一度確かめる
        if (impl.allocatedBytes + bytes > impl.memoryLimit) {
            std::ostringstream ss;
            ss << "cuBLAS: GPU memory limit (cublas/memory_limit = " << mib(impl.memoryLimit) << ") exceeded: in use "
               << mib(impl.allocatedBytes) << ", requested " << mib(bytes) << ".";
            throw std::runtime_error(ss.str());
        }
    }

    double* p = NULL;
    cudaError_t status = cudaMalloc(reinterpret_cast<void**>(&p), bytes);
    if (status == cudaErrorMemoryAllocation) {
        this->trimPool();
        status = cudaMalloc(reinterpret_cast<void**>(&p), bytes);
    }
    if (status == cudaErrorMemoryAllocation) {
        std::size_t freeBytes = 0;
        std::size_t totalBytes = 0;
        cudaMemGetInfo(&freeBytes, &totalBytes);
        std::ostringstream ss;
        ss << "cuBLAS: out of GPU memory: requested " << mib(bytes) << ", in use by this process " << mib(impl.allocatedBytes)
           << ", GPU free " << mib(freeBytes) << " / " << mib(totalBytes) << ".";
        throw std::runtime_error(ss.str());
    }
    TL_CUDA_CHECK(status);
    ++impl.numMalloc;
    impl.allocatedBytes += bytes;
    impl.peakBytes = std::max(impl.peakBytes, impl.allocatedBytes);
    return p;
}

void TlCuBlas::trimPool() {
    Impl& impl = *(this->pImpl_);
    if (!impl.pool.empty()) {
        ++impl.numTrim;
    }
    for (std::multimap<std::size_t, double*>::iterator it = impl.pool.begin(); it != impl.pool.end(); ++it) {
        cudaFree(it->second);
        impl.allocatedBytes -= it->first * sizeof(double);
    }
    impl.pool.clear();
}

void TlCuBlas::getDeviceMemory(std::size_t* pFree, std::size_t* pTotal) {
    this->initialize();
    TL_CUDA_CHECK(cudaMemGetInfo(pFree, pTotal));
}

void TlCuBlas::setMemoryLimit(const std::size_t bytes) {
    this->pImpl_->memoryLimit = bytes;
}

std::size_t TlCuBlas::getMemoryLimit() const {
    return this->pImpl_->memoryLimit;
}

std::size_t TlCuBlas::getAllocatedBytes() const {
    return this->pImpl_->allocatedBytes;
}

std::size_t TlCuBlas::getPeakBytes() const {
    return this->pImpl_->peakBytes;
}

void TlCuBlas::release(double* p, const std::size_t n) {
    if (p != NULL) {
        this->pImpl_->pool.insert(std::make_pair(n, p));
    }
}

TlCuBlasBuffer::TlCuBlasBuffer(const std::size_t numOfElements)
    : ptr_(TlCuBlas::getInstance().allocate(numOfElements)), size_(numOfElements) {}

TlCuBlasBuffer::~TlCuBlasBuffer() {
    TlCuBlas::getInstance().release(this->ptr_, this->size_);
}

std::shared_ptr<TlCuBlasBuffer> TlCuBlas::upload(const double* pHost, const std::size_t n) {
    std::shared_ptr<TlCuBlasBuffer> buf(new TlCuBlasBuffer(n));
    TL_CUDA_CHECK(cudaMemcpy(buf->get(), pHost, n * sizeof(double), cudaMemcpyHostToDevice));
    return buf;
}

void TlCuBlas::download(const TlCuBlasBuffer& buffer, double* pHost) {
    TL_CUDA_CHECK(cudaMemcpy(pHost, buffer.get(), buffer.size() * sizeof(double), cudaMemcpyDeviceToHost));
}

std::shared_ptr<TlCuBlasBuffer> TlCuBlas::dgemm(const int m, const int n, const int k, const TlCuBlasBuffer& A,
                                                const TlCuBlasBuffer& B) {
    this->initialize();
    std::shared_ptr<TlCuBlasBuffer> C(new TlCuBlasBuffer(static_cast<std::size_t>(m) * n));
    const double alpha = 1.0;
    const double beta = 0.0;
    const cublasComputeType_t computeType =
        this->isEmulation_ ? CUBLAS_COMPUTE_64F_EMULATED_FIXEDPOINT : CUBLAS_COMPUTE_64F;
    TL_CUBLAS_CHECK(cublasGemmEx(this->pImpl_->handle, CUBLAS_OP_N, CUBLAS_OP_N, m, n, k, &alpha, A.get(),
                                 CUDA_R_64F, m, B.get(), CUDA_R_64F, k, &beta, C->get(), CUDA_R_64F, m,
                                 computeType, CUBLAS_GEMM_DEFAULT));
    return C;
}

void TlCuBlas::gemm(const bool transA, const bool transB, const int m, const int n, const int k, const double alpha,
                    const double* dA, const int lda, const double* dB, const int ldb, const double beta, double* dC,
                    const int ldc) {
    this->initialize();
    const cublasComputeType_t computeType =
        this->isEmulation_ ? CUBLAS_COMPUTE_64F_EMULATED_FIXEDPOINT : CUBLAS_COMPUTE_64F;
    TL_CUBLAS_CHECK(cublasGemmEx(this->pImpl_->handle, transA ? CUBLAS_OP_T : CUBLAS_OP_N,
                                 transB ? CUBLAS_OP_T : CUBLAS_OP_N, m, n, k, &alpha, dA, CUDA_R_64F, lda, dB,
                                 CUDA_R_64F, ldb, &beta, dC, CUDA_R_64F, ldc, computeType, CUBLAS_GEMM_DEFAULT));
}

const double* TlCuBlas::downloadToStaging(const TlCuBlasBuffer& buffer) {
    this->initialize();
    Impl& impl = *(this->pImpl_);
    if (buffer.size() > impl.stagingSize) {
        TL_CUDA_CHECK(cudaFreeHost(impl.staging));
        impl.staging = NULL;
        TL_CUDA_CHECK(cudaMallocHost(reinterpret_cast<void**>(&impl.staging), buffer.size() * sizeof(double)));
        impl.stagingSize = buffer.size();
    }
    TL_CUDA_CHECK(cudaMemcpy(impl.staging, buffer.get(), buffer.size() * sizeof(double), cudaMemcpyDeviceToHost));
    return impl.staging;
}

std::size_t TlCuBlas::getAvailableBytes() {
    std::size_t freeBytes = 0;
    std::size_t totalBytes = 0;
    this->getDeviceMemory(&freeBytes, &totalBytes);
    Impl& impl = *(this->pImpl_);
    // プールに残っている分は、いつでも返せる
    std::size_t pooled = 0;
    for (std::multimap<std::size_t, double*>::const_iterator it = impl.pool.begin(); it != impl.pool.end(); ++it) {
        pooled += it->first * sizeof(double);
    }
    std::size_t avail = freeBytes + pooled;
    if (impl.memoryLimit > 0) {
        const std::size_t used = impl.allocatedBytes - pooled;
        const std::size_t byLimit = (impl.memoryLimit > used) ? (impl.memoryLimit - used) : 0;
        avail = std::min(avail, byLimit);
    }
    return avail;
}

void TlCuBlas::uploadRows(double* dDst, const double* pHost, const int n, const int firstRow, const int numOfRows) {
    TL_CUDA_CHECK(cudaMemcpy2D(dDst, static_cast<std::size_t>(numOfRows) * sizeof(double), pHost + firstRow,
                               static_cast<std::size_t>(n) * sizeof(double),
                               static_cast<std::size_t>(numOfRows) * sizeof(double), n, cudaMemcpyHostToDevice));
}

void TlCuBlas::setMaxTileSize(const int size) {
    this->pImpl_->maxTileSize = (size > 0) ? size : 4096;
}

void TlCuBlas::setDeviceAccumulation(const bool enable) {
    this->pImpl_->deviceAccumulation = enable;
}

bool TlCuBlas::isDeviceAccumulation() const {
    return this->pImpl_->deviceAccumulation;
}

void TlCuBlas::addFlushCount(const long n) {
    this->pImpl_->numFlush += n;
}

long TlCuBlas::getFlushCount() const {
    return this->pImpl_->numFlush;
}

int TlCuBlas::getMaxTileSize() const {
    return this->pImpl_->maxTileSize;
}

void TlCuBlas::addTileCount(const long n) {
    this->pImpl_->tileCount += n;
}

long TlCuBlas::getTileCount() const {
    return this->pImpl_->tileCount;
}

void TlCuBlas::addFactorStat(const bool byCholesky, const int rank, const double seconds) {
    Impl& impl = *(this->pImpl_);
    if (byCholesky) {
        ++impl.numCholesky;
        impl.rankCholesky += rank;
        impl.secCholesky += seconds;
    } else {
        ++impl.numEigen;
        impl.rankEigen += rank;
        impl.secEigen += seconds;
    }
}

std::string TlCuBlas::getFactorReport() const {
    const Impl& impl = *(this->pImpl_);
    std::ostringstream ss;
    ss << "P factorization: pivoted Cholesky " << impl.numCholesky << " times (mean rank "
       << (impl.numCholesky > 0 ? impl.rankCholesky / impl.numCholesky : 0) << ", " << impl.secCholesky
       << " s), eigen decomposition " << impl.numEigen << " times (mean rank "
       << (impl.numEigen > 0 ? impl.rankEigen / impl.numEigen : 0) << ", " << impl.secEigen << " s)";
    return ss.str();
}

std::string TlCuBlas::getAllocationReport() const {
    const Impl& impl = *(this->pImpl_);
    std::ostringstream ss;
    ss << "cuBLAS GPU allocations: cudaMalloc " << impl.numMalloc << " times, reused from pool " << impl.numReuse
       << " times, pool emptied " << impl.numTrim << " times";
    return ss.str();
}

bool TlCuBlas::setHostMallocTuning(const bool enable) {
#ifdef __GLIBC__
    if (enable) {
        mallopt(M_MMAP_MAX, 0);               // 大きな配列も mmap にしない(毎回新しいページを割り当てる、ページフォルトを避ける)
        mallopt(M_TRIM_THRESHOLD, INT_MAX);   // ヒープの末尾の空きを OS に返さない
        mallopt(M_TOP_PAD, 256 * 1024 * 1024);  // ヒープを広げるときは、256 MiB ずつ
        return true;
    }
#else
    (void)enable;
#endif  // __GLIBC__
    return false;
}
