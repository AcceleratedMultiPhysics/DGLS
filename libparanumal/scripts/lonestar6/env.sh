# Lonestar6 (TACC, A100 nodes: 3 x NVIDIA A100 40 GB, 2 x AMD EPYC 7763 = 128 cores): build and run environment.
# Source it (do not run it: modules loaded in a child shell are lost), before `make` and in every job:
#
#   source scripts/lonestar6/env.sh
#
# GCC + Intel MPI + CUDA + MKL (BLAS/LAPACK) + cmake. If a module is not found, `module spider cuda` (gcc, impi, mkl)
# lists the versions; pin one with e.g. LS6_CUDA=cuda/12.2 before sourcing.

if ! (return 0 2>/dev/null); then
  echo "env.sh: source this file instead of running it:  source $0" >&2
  exit 1
fi

module reset > /dev/null 2>&1                              # TACC defaults (intel + impi)
module swap intel ${LS6_GCC:-gcc} > /dev/null 2>&1          # GNU compilers; impi is reloaded for gcc
module load ${LS6_CUDA:-cuda} ${LS6_MKL:-mkl} cmake

export LIBP_CLUSTER=lonestar6           # selects scripts/lonestar6/build.mk in make.top

module -t list 2>&1
