#####################################################################################
# Lonestar6 (TACC). Included by make.top when LIBP_CLUSTER=lonestar6 (set by
# `source scripts/lonestar6/env.sh`). Every variable uses ?=, so `make VAR=...` and the
# environment still override it.
#
# Modules (scripts/lonestar6/env.sh): gcc, impi (mpicc/mpicxx wrap gcc), cuda, mkl, cmake
#####################################################################################

# -march=native tunes for the build machine; if a login-node build stops with 'Illegal instruction' on the A100
# nodes, build in an idev session on gpu-a100-dev (see scripts/README.md)
LIBP_ARCH?=GNU

# BLAS/LAPACK: MKL single dynamic library (TACC_MKL_LIB is set by the mkl module)
LIBP_BLAS_DIR?=$(TACC_MKL_LIB)
LIBP_BLAS_LIB?=-L$(LIBP_BLAS_DIR) -lmkl_rt

# OCCA submodule build (first `make` only): CUDA and OpenMP. After changing these flags,
# run `make realclean`.
LIBP_NVCC:=$(shell command -v nvcc 2>/dev/null)
ifeq (,$(LIBP_NVCC))
  $(error [lonestar6] nvcc not on PATH -- source scripts/lonestar6/env.sh first)
endif
LIBP_OCCA_CMAKE_FLAGS?=-DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ \
  -DOCCA_ENABLE_CUDA=ON -DCUDAToolkit_ROOT=$(abspath $(dir $(LIBP_NVCC))/..) -DOCCA_ENABLE_OPENMP=ON \
  -DOCCA_ENABLE_DPCPP=OFF -DOCCA_ENABLE_OPENCL=OFF -DOCCA_ENABLE_HIP=OFF -DOCCA_ENABLE_METAL=OFF
LIBP_OCCA_JOBS?=16
