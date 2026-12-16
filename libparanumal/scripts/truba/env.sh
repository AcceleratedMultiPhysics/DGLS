# TRUBA / ARF (TUBITAK ULAKBIM): build and run environment.
# Source it (do not run it: modules loaded in a child shell are lost), before `make` and in every job:
#
#   source scripts/truba/env.sh

if ! (return 0 2>/dev/null); then
  echo "env.sh: source this file instead of running it:  source $0" >&2
  exit 1
fi

# GCC + Open MPI, CUDA, OpenBLAS, and cmake for the OCCA build
module load comp/cmake/3.31.1 lib/cuda/12.4 lib/openmpi/5.0.4 comp/gcc/12.3.0 lib/openblas/0.3.29

export LIBP_CLUSTER=truba                # selects scripts/truba/build.mk in make.top

module -t list 2>&1
