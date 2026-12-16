# Aurora (ALCF, 6 Intel Data Center GPU Max per node, 2 tiles each): build and run environment.
# Source it (do not run it: modules loaded in a child shell are lost), before `make` and in every job:
#
#   source scripts/aurora/env.sh
#
# The default Aurora environment already has oneAPI (icx/icpx, MKL, OpenCL) and MPICH; only cmake is added.

if ! (return 0 2>/dev/null); then
  echo "env.sh: source this file instead of running it:  source $0" >&2
  exit 1
fi

module load cmake                        # cmake for the OCCA build

export LIBP_CLUSTER=aurora               # selects scripts/aurora/build.mk in make.top
export OCCA_DPCPP_COMPILER=icpx          # OCCA compiles the DPCPP kernels with Intel's compiler
# Aurora sets OMP_NUM_THREADS=208 (the whole node) and every rank would start that many host threads;
# the GPU does the work, so one thread per rank.
export OMP_NUM_THREADS=1

module -t list 2>&1
