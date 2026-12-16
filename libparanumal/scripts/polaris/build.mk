#####################################################################################
# Polaris (ALCF), 4x NVIDIA A100 per node. Included by make.top when LIBP_CLUSTER=polaris
# (set by `source scripts/polaris/env.sh`). Every variable uses ?=, so `make VAR=...` and
# the environment still override it.
#
# Modules (scripts/polaris/env.sh): PrgEnv-gnu (gcc behind the Cray cc/CC wrappers, which
# add cray-mpich), cuda/12.9, and cmake from spack-pe-base.
#####################################################################################

# GNU adds -mavx2 -march=native: login and compute nodes are both AMD EPYC Milan, so a
# build on a login node runs on the compute nodes.
LIBP_ARCH?=GNU

# Cray compiler wrappers (g++ plus cray-mpich)
LIBP_CC?=cc
LIBP_CXX?=CC
LIBP_LD?=CC

# BLAS/LAPACK: the group's OpenBLAS (directory containing libopenblas.so; needs read access).
# To use your own: make LIBP_BLAS_DIR=/path/to/openblas/lib
LIBP_BLAS_DIR?=/home/karakusa/OpenBLAS
LIBP_BLAS_LIB?=-L$(LIBP_BLAS_DIR) -lopenblas

# OCCA submodule build (first `make` only): CUDA and OpenMP. After changing these flags,
# run `make realclean` (CMake caches them in occa/build).
LIBP_NVCC:=$(shell command -v nvcc 2>/dev/null)
ifeq (,$(LIBP_NVCC))
  $(error [polaris] nvcc not on PATH -- source scripts/polaris/env.sh first)
endif
LIBP_OCCA_CMAKE_FLAGS?=-DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ \
  -DOCCA_ENABLE_CUDA=ON -DCUDAToolkit_ROOT=$(abspath $(dir $(LIBP_NVCC))/..) -DOCCA_ENABLE_OPENMP=ON \
  -DOCCA_ENABLE_DPCPP=OFF -DOCCA_ENABLE_OPENCL=OFF -DOCCA_ENABLE_HIP=OFF -DOCCA_ENABLE_METAL=OFF
LIBP_OCCA_JOBS?=16
