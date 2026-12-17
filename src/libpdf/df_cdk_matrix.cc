#ifdef HAVE_CONFIG_H
#include "config.h"  // this file created by autotools
#endif               // HAVE_CONFIG_H

#ifdef _OPENMP
#include <omp.h>
#endif  // _OPENMP

#include "CnError.h"
#include "DfTaskCtrl.h"
#include "df_cdk_matrix.h"

#include "tl_dense_general_matrix_mmap.h"

#ifdef HAVE_EIGEN
#include "tl_dense_general_matrix_eigen.h"
#include "tl_dense_general_matrix_eigen_float.h"
#include "tl_dense_symmetric_matrix_eigen.h"
#include "tl_dense_symmetric_matrix_eigen_float.h"
#include "tl_dense_vector_eigen.h"
#include "tl_dense_vector_eigen_float.h"
#include "tl_sparse_general_matrix_eigen.h"
#include "tl_sparse_general_matrix_eigen_float.h"
#include "tl_sparse_symmetric_matrix_eigen.h"
#include "tl_sparse_symmetric_matrix_eigen_float.h"
#endif  // HAVE_EIGEN

#ifdef HAVE_VIENNACL
#include "tl_dense_general_matrix_viennacl.h"
#include "tl_dense_general_matrix_viennacl_float.h"
#include "tl_dense_symmetric_matrix_viennacl.h"
#include "tl_dense_symmetric_matrix_viennacl_float.h"
#include "tl_dense_vector_viennacl.h"
#include "tl_dense_vector_viennacl_float.h"
#include "tl_sparse_general_matrix_viennacl.h"
#include "tl_sparse_general_matrix_viennacl_float.h"
#include "tl_sparse_symmetric_matrix_viennacl.h"
#include "tl_sparse_symmetric_matrix_viennacl_float.h"
#endif  // HAVE_VIENNACL

#ifdef HAVE_CUBLAS
#include <algorithm>
#include <exception>
#include <stdexcept>

#include "tl_cublas.h"
#include "tl_dense_symmetric_matrix_cublas.h"
#endif  // HAVE_CUBLAS

// ----------------------------------------------------------------------------
// construct & destruct
// ----------------------------------------------------------------------------
DfCdkMatrix::DfCdkMatrix(TlSerializeData* pPdfParam)
    : DfObject(pPdfParam) {
    this->updateLinearAlgebraPackageParam((*(this->pPdfParam_))["linear_algebra_package/K"].getStr());

#ifdef HAVE_CUBLAS
    if (this->linearAlgebraPackage_ == LAP_CUBLAS) {
        // cublas/emulation: 整数 Tensor Core 上の FP64 模擬で行列積を行う(既定 yes)
        bool isEmulation = true;
        if (!(*this->pPdfParam_)["cublas/emulation"].getStr().empty()) {
            isEmulation = (*this->pPdfParam_)["cublas/emulation"].getBoolean();
        }
        TlCuBlas::getInstance().setEmulation(isEmulation);

        // cublas/memory_limit: このプログラムが GPU に確保してよい量(MiB)。0(既定)なら GPU の空きまで
        int memoryLimitMiB = 0;
        if (!(*this->pPdfParam_)["cublas/memory_limit"].getStr().empty()) {
            memoryLimitMiB = (*this->pPdfParam_)["cublas/memory_limit"].getInt();
        }
        // cublas/host_malloc_tuning: ホストの大きな配列の確保で起きるページフォルトを減らす(既定 yes。N_AO が 2000 以上で効く)
        bool tuneMalloc = true;
        if (!(*this->pPdfParam_)["cublas/host_malloc_tuning"].getStr().empty()) {
            tuneMalloc = (*this->pPdfParam_)["cublas/host_malloc_tuning"].getBoolean();
        }
        this->log_.info(TlUtils::format("cuBLAS host malloc tuning: %s",
                                        TlCuBlas::getInstance().setHostMallocTuning(tuneMalloc) ? "on (M_MMAP_MAX=0, memory is kept after free)" : "off"));

        // cublas/accumulate_on_gpu: 低ランク経路で、K への足し込みを GPU 上で行う(既定 yes。N x N の K が GPU に載るときだけ)
        bool accumulateOnGpu = true;
        if (!(*this->pPdfParam_)["cublas/accumulate_on_gpu"].getStr().empty()) {
            accumulateOnGpu = (*this->pPdfParam_)["cublas/accumulate_on_gpu"].getBoolean();
        }
        TlCuBlas::getInstance().setDeviceAccumulation(accumulateOnGpu);
        this->log_.info(TlUtils::format("cuBLAS accumulate K on GPU: %s", accumulateOnGpu ? "on (if N x N fits)" : "off"));

        // cublas/tile_size: 低ランク経路のタイルの一辺の上限(テスト用。0 なら 4096)
        if (!(*this->pPdfParam_)["cublas/tile_size"].getStr().empty()) {
            TlCuBlas::getInstance().setMaxTileSize((*this->pPdfParam_)["cublas/tile_size"].getInt());
        }
        TlCuBlas::getInstance().setMemoryLimit(static_cast<std::size_t>(std::max(0, memoryLimitMiB)) << 20);

        // GPU が使えないときは、計算の途中ではなく、ここで止める
        try {
            this->log_.info(TlUtils::format("cuBLAS device: %s", TlCuBlas::getInstance().getDeviceInfo().c_str()));
        } catch (const std::exception& e) {
            this->log_.critical(e.what());
            CnErr.abort(e.what());
        }
    }
#endif  // HAVE_CUBLAS

    this->useFP32_ = false;
    if (!(*this->pPdfParam_)["CD/use_fp32"].getStr().empty()) {
        this->useFP32_ = (*this->pPdfParam_)["CD/use_fp32"].getBoolean();
    }

    this->useMmapMatrix_ = true;
    if (!(*this->pPdfParam_)["CD/use_mmap_matrix"].getStr().empty()) {
        this->useMmapMatrix_ =
            (*this->pPdfParam_)["CD/use_mmap_matrix"].getBoolean();
    }
    this->isCvSavedAsMmap_ = true;
    if (!(*this->pPdfParam_)["CD/is_cv_saved_as_mmap"].getStr().empty()) {
        this->isCvSavedAsMmap_ =
            (*this->pPdfParam_)["CD/is_cv_saved_as_mmap"].getBoolean();
    }
    if (this->useMmapMatrix_ == true) {
        this->isCvSavedAsMmap_ = true;
    }

    this->sparseMatrixLevel_ = 0;
    if (!(*this->pPdfParam_)["CD/sparse_matrix_level"].getStr().empty()) {
        this->sparseMatrixLevel_ =
            (*this->pPdfParam_)["CD/sparse_matrix_level"].getInt();
    }

    this->updateRelaxationCutoff_ = 0.0;
    if (!(*this->pPdfParam_)["CD/update_relaxation_cutoff"].getStr().empty()) {
        this->updateRelaxationCutoff_ =
            (*this->pPdfParam_)["CD/update_relaxation_cutoff"].getDouble();
    }

    if (this->K_engine_ == DfObject::K_ENGINE_CD) {
        this->fastCDK_mode_ = FASTCDK_NONE;
    } else {
        assert(this->K_engine_ == DfObject::K_ENGINE_FASTCDK);
        this->fastCDK_mode_ = FASTCDK_PRODUCTIVE;

        if ((*pPdfParam)["debug/DfCD/FastCDK_mode"].getStr().empty() != true) {
            const std::string fastCDK_mode_str = TlUtils::toUpper(
                (*pPdfParam)["debug/DfCD/FastCDK_mode"].getStr());
            if (fastCDK_mode_str == "PRODUCTIVE_FULL") {
                this->fastCDK_mode_ = FASTCDK_PRODUCTIVE_FULL;
            } else if (fastCDK_mode_str == "FULL_SUPERMATRIX") {
                this->fastCDK_mode_ = FASTCDK_DEBUG_FULL_SUPERMATRIX;
            } else if (fastCDK_mode_str == "SUPERMATRIX") {
                this->fastCDK_mode_ = FASTCDK_DEBUG_SUPERMATRIX;
            }
        }
    }
}

DfCdkMatrix::~DfCdkMatrix() {}

// ----------------------------------------------------------------------------
// public
// ----------------------------------------------------------------------------
void DfCdkMatrix::getK() {
    switch (this->linearAlgebraPackage_) {
        case LAP_LAPACK: {
            this->log_.info("Linear Algebra Package: Lapack");
            this->getK_runType<TlDenseSymmetricMatrix_Lapack,
                               TlDenseVector_Lapack,
                               TlDenseGeneralMatrix_Lapack,
                               TlDenseSymmetricMatrix_Lapack,
                               TlDenseSymmetricMatrix_Lapack>();
        } break;

#ifdef HAVE_EIGEN
        case LAP_EIGEN: {
            if (this->useFP32_ == true) {
                this->log_.info("Linear Algebra Package: Eigen(temporary: FP32)");
                this->getK_runType<TlDenseSymmetricMatrix_Eigen,
                                   TlDenseVector_Eigen,
                                   TlSparseGeneralMatrix_Eigen,
                                   TlSparseSymmetricMatrix_Eigen,
                                   TlDenseSymmetricMatrix_EigenFloat>();
            } else {
                this->log_.info("Linear Algebra Package: Eigen");
                this->getK_runType<TlDenseSymmetricMatrix_Eigen,
                                   TlDenseVector_Eigen,
                                   TlSparseGeneralMatrix_Eigen,
                                   TlDenseSymmetricMatrix_Eigen,
                                   TlDenseSymmetricMatrix_Eigen>();
            }
        } break;
#endif  // HAVE_EIGEN

#ifdef HAVE_VIENNACL
        case LAP_VIENNACL: {
            if (this->useFP32_ == true) {
                this->log_.info("Linear Algebra Package: ViennaCL(temporary: FP32)");
                this->getK_runType<TlDenseSymmetricMatrix_ViennaCL,
                                   TlDenseVector_ViennaCL,
                                   TlSparseGeneralMatrix_ViennaCL,
                                   TlDenseSymmetricMatrix_ViennaCL,
                                   TlDenseSymmetricMatrix_ViennaCLFloat>();
            } else {
                this->log_.info("Linear Algebra Package: ViennaCL");
                this->getK_runType<TlDenseSymmetricMatrix_ViennaCL,
                                   TlDenseVector_ViennaCL,
                                   TlSparseGeneralMatrix_ViennaCL,
                                   TlDenseSymmetricMatrix_ViennaCL,
                                   TlDenseSymmetricMatrix_ViennaCL>();
            }
        } break;
#endif  // HAVE_VIENNACL

#ifdef HAVE_CUBLAS
        case LAP_CUBLAS: {
            // 行列積(K += l * P * l)だけを cuBLAS で行う。ほかの処理は Eigen と同じ(LAPACK・BLAS には依存しない)。
            // K_engine = CD で、疎行列を使わない経路(sparse_matrix_level = 0)だけが対象。
            this->log_.info(TlUtils::format("Linear Algebra Package: cuBLAS (%s)",
                                            TlCuBlas::getInstance().isEmulation() ? "FP64 emulation" : "native FP64"));
            if ((this->fastCDK_mode_ != FASTCDK_NONE) || (this->sparseMatrixLevel_ != 0)) {
                this->log_.warn("linear_algebra_package/K = cublas is used only for K_engine = CD with sparse_matrix_level = 0.");
            }
            try {
                // GPU メモリの見積もりと事前チェック(計算の途中ではなく、ここで止める)
                const double mibPerMatrix = 8.0 * this->m_nNumOfAOs * this->m_nNumOfAOs / (1024.0 * 1024.0);
                std::size_t freeBytes = 0;
                std::size_t totalBytes = 0;
                TlCuBlas::getInstance().getDeviceMemory(&freeBytes, &totalBytes);
                const double freeMiB = freeBytes / (1024.0 * 1024.0);
                const double limitMiB = TlCuBlas::getInstance().getMemoryLimit() / (1024.0 * 1024.0);
                const double availMiB = (limitMiB > 0.0) ? std::min(limitMiB, freeMiB) : freeMiB;
                this->log_.info(TlUtils::format(
                    "cuBLAS GPU memory: N x N matrix = %.0f MiB; needs about %.0f MiB (low-rank P) to %.0f MiB (full-rank P); "
                    "GPU free %.0f MiB / %.0f MiB; limit %s",
                    mibPerMatrix, 2.0 * mibPerMatrix, 4.0 * mibPerMatrix, freeMiB, totalBytes / (1024.0 * 1024.0),
                    (limitMiB > 0.0) ? TlUtils::format("%.0f MiB", limitMiB).c_str() : "none"));
                if (2.0 * mibPerMatrix > availMiB) {
                    const std::string msg = TlUtils::format(
                        "cuBLAS: not enough GPU memory for N_AO = %d: needs at least %.0f MiB, available %.0f MiB "
                        "(GPU free %.0f MiB, cublas/memory_limit %s). Use another linear_algebra_package/K.",
                        this->m_nNumOfAOs, 2.0 * mibPerMatrix, availMiB, freeMiB,
                        (limitMiB > 0.0) ? TlUtils::format("%.0f MiB", limitMiB).c_str() : "unset");
                    this->log_.critical(msg);
                    CnErr.abort(msg);
                }

                this->getK_runType<TlDenseSymmetricMatrix_CuBLAS,
                                   TlDenseVector_Eigen,
                                   TlSparseGeneralMatrix_Eigen,
                                   TlDenseSymmetricMatrix_Eigen,
                                   TlDenseSymmetricMatrix_CuBLAS>();
                this->log_.info(TlUtils::format("cuBLAS K accumulated on GPU, copied back to host: %ld times", TlCuBlas::getInstance().getFlushCount()));
                this->log_.info(TlUtils::format("cuBLAS GPU memory: peak %.0f MiB allocated by this program (cuBLAS workspace not included); "
                                                "low-rank tiles computed: %ld (max tile size %d)",
                                                TlCuBlas::getInstance().getPeakBytes() / (1024.0 * 1024.0),
                                                TlCuBlas::getInstance().getTileCount(), TlCuBlas::getInstance().getMaxTileSize()));
                this->log_.info(TlCuBlas::getInstance().getFactorReport());
                this->log_.info(TlCuBlas::getInstance().getAllocationReport());
            } catch (const std::runtime_error& e) {
                this->log_.critical(e.what());
                CnErr.abort(e.what());
            }
        } break;
#endif  // HAVE_CUBLAS

        default:
            CnErr.abort(
                TlUtils::format("program error: @%s,%d", __FILE__, __LINE__));
    }
}

// ----------------------------------------------------------------------------
//
// ----------------------------------------------------------------------------

// -----------------------------------------------------------------------------
// task control
// -----------------------------------------------------------------------------
DfTaskCtrl* DfCdkMatrix::getDfTaskCtrlObject() const {
    this->log_.info("task control: serial");
    DfTaskCtrl* pDfTaskCtrl = new DfTaskCtrl(this->pPdfParam_);
    return pDfTaskCtrl;
}

// -----------------------------------------------------------------------------
// I/O
// -----------------------------------------------------------------------------
PQ_PairArray DfCdkMatrix::getI2PQ(const std::string& filepath) {
    std::ifstream ifs;
    ifs.open(filepath.c_str(), std::ofstream::in | std::ofstream::binary);
    if (ifs.fail()) {
        this->log_.critical(
            TlUtils::format("could not found: %s", filepath.c_str()));
        abort();
    }

    std::size_t size = 0;
    ifs.read(reinterpret_cast<char*>(&size), sizeof(std::size_t));

    PQ_PairArray answer(size);
    index_type shellIndex1 = 0;
    index_type shellIndex2 = 0;
    for (std::size_t i = 0; i < size; ++i) {
        ifs.read(reinterpret_cast<char*>(&shellIndex1), sizeof(index_type));
        ifs.read(reinterpret_cast<char*>(&shellIndex2), sizeof(index_type));
        answer[i] = Index2(shellIndex1, shellIndex2);
    }

    ifs.close();
    return answer;
}

template <typename SymmetricMatrix>
void DfCdkMatrix::finalize(SymmetricMatrix* pK) {
    // do nothing on serial code
}

// special version -------------------------------------------------------------
#ifdef HAVE_VIENNACL
template <>
TlDenseSymmetricMatrix_ViennaCL DfCdkMatrix::getCholeskyVector<
    TlDenseSymmetricMatrix_ViennaCL, TlDenseVector_ViennaCL>(
    const TlDenseVector_ViennaCL& L_col, const PQ_PairArray& I2PQ) {
    const index_type numOfItilde = L_col.getSize();
    assert(static_cast<std::size_t>(numOfItilde) == I2PQ.size());

    // this->log_.info("convert matrix is build via Eigen.");
    const TlDenseVector_Eigen L_col_eigen = L_col;
    TlDenseSymmetricMatrix_Eigen answer(this->m_nNumOfAOs);
    for (index_type i = 0; i < numOfItilde; ++i) {
        answer.set(I2PQ[i].index1(), I2PQ[i].index2(), L_col_eigen.get(i));
    }

    return TlDenseSymmetricMatrix_ViennaCL(answer);
}
#endif  // HAVE_VIENNACL

// special version -------------------------------------------------------------
#ifdef HAVE_VIENNACL
template <>
TlSparseGeneralMatrix_ViennaCL
DfCdkMatrix::getTrans_I2PQ_Matrix<TlSparseGeneralMatrix_ViennaCL>(
    const PQ_PairArray& I2PQ) {
    this->log_.info("trans matrix is built via Eigen.");
    const TlMatrixObject::index_type numOfItilde = I2PQ.size();
    const TlMatrixObject::index_type numOfAoPairs =
        this->m_nNumOfAOs * (this->m_nNumOfAOs + 1) / 2;

    TlSparseGeneralMatrix_Eigen expandL(numOfAoPairs, numOfItilde);
    for (TlMatrixObject::index_type i = 0; i < numOfItilde; ++i) {
        TlMatrixObject::index_type row = I2PQ[i].index1();
        TlMatrixObject::index_type col = I2PQ[i].index2();
        if (row < col) {
            std::swap(row, col);
        }
        return TlSparseGeneralMatrix_ViennaCL(expandL);
    }
}


#endif  // HAVE_VIENNAACL
