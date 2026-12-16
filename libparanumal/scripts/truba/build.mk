#####################################################################################
# TRUBA / ARF (TUBITAK ULAKBIM). Included by make.top when LIBP_CLUSTER=truba (set by
# `source scripts/truba/env.sh`). Every variable uses ?=, so `make VAR=...` and the
# environment still override it.
#
# Modules (scripts/truba/env.sh): comp/cmake/3.31.1 lib/cuda/12.4 lib/openmpi/5.0.4
# comp/gcc/12.3.0 lib/openblas/0.3.29
#####################################################################################

# GNU adds -march=native, which tunes for the CPU that runs the compiler. TRUBA's login nodes
# and the GPU partitions have different CPUs, so a login-node build can stop with SIGILL
# (illegal instruction) on a compute node: build in an interactive job on the partition you
# run on (see scripts/README.md).
LIBP_ARCH?=GNU

# BLAS/LAPACK: the install prefix of lib/openblas/0.3.29 (not the modulefile path); it bundles LAPACK
LIBP_BLAS_DIR?=/arf/sw/lib/openblas/0.3.29/lib
LIBP_BLAS_LIB?=-L$(LIBP_BLAS_DIR) -lopenblas

# OCCA submodule build (first `make` only): CUDA and OpenMP. After changing these flags,
# run `make realclean`.
LIBP_NVCC:=$(shell command -v nvcc 2>/dev/null)
ifeq (,$(LIBP_NVCC))
  $(error [truba] nvcc not on PATH -- source scripts/truba/env.sh first)
endif
LIBP_OCCA_CMAKE_FLAGS?=-DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ \
  -DOCCA_ENABLE_CUDA=ON -DCUDAToolkit_ROOT=$(abspath $(dir $(LIBP_NVCC))/..) -DOCCA_ENABLE_OPENMP=ON \
  -DOCCA_ENABLE_DPCPP=OFF -DOCCA_ENABLE_OPENCL=OFF -DOCCA_ENABLE_HIP=OFF -DOCCA_ENABLE_METAL=OFF
LIBP_OCCA_JOBS?=8
