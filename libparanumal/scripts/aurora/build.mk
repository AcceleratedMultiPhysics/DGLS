#####################################################################################
# Aurora (ALCF), Intel Data Center GPU Max (PVC). Included by make.top when
# LIBP_CLUSTER=aurora (set by `source scripts/aurora/env.sh`). Every variable uses ?=,
# so `make VAR=...` and the environment still override it.
#
# Modules (scripts/aurora/env.sh): the default oneAPI + MPICH environment and cmake.
# GPU thread model: DPCPP (or OpenCL); the job script sets it in the setup.
#####################################################################################

# INTEL adds -xHost. Login nodes are Ice Lake, compute nodes Sapphire Rapids (a superset),
# so a build on a login node runs on the compute nodes.
LIBP_ARCH?=INTEL

# Preconditioners (multigrid) in double precision: the float linAlg kernels return wrong results with the DPCPP
# backend (NaN norms in the pMG eigenvalue estimate, 2026-12-20). After changing it: make clean, then rebuild.
LIBP_PFLOAT?=double

# MPICH wrappers around icx/icpx
LIBP_CC?=mpicc
LIBP_CXX?=mpicxx
LIBP_LD?=mpicxx

# BLAS/LAPACK from oneMKL (LP64 interface, sequential threading)
ifeq (,$(MKLROOT))
  $(error [aurora] MKLROOT is not set -- is the oneapi module loaded?)
endif
LIBP_BLAS_DIR?=$(MKLROOT)/lib
LIBP_BLAS_LIB?=-L$(LIBP_BLAS_DIR) -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl

# OCCA submodule build (first `make` only): DPC++, OpenCL and OpenMP. OpenCL comes from the
# oneAPI compiler tree. After changing these flags, run `make realclean`.
LIBP_ICX:=$(shell command -v icx 2>/dev/null)
ifeq (,$(LIBP_ICX))
  $(error [aurora] icx not on PATH -- is the oneapi module loaded?)
endif
LIBP_OCL_DIR:=$(abspath $(dir $(LIBP_ICX))/..)
LIBP_OCCA_CMAKE_FLAGS?=-DCMAKE_C_COMPILER=icx -DCMAKE_CXX_COMPILER=icpx \
  -DOCCA_ENABLE_DPCPP=ON -DOCCA_ENABLE_OPENCL=ON -DOCCA_ENABLE_OPENMP=ON \
  -DOCCA_ENABLE_CUDA=OFF -DOCCA_ENABLE_HIP=OFF -DOCCA_ENABLE_METAL=OFF \
  -DOpenCL_LIBRARY=$(LIBP_OCL_DIR)/lib/libOpenCL.so -DOpenCL_INCLUDE_DIR=$(LIBP_OCL_DIR)/include
LIBP_OCCA_JOBS?=16
