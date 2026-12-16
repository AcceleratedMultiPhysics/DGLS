# Polaris (ALCF, 4x NVIDIA A100 40 GB per node): build and run environment.
# Source it (do not run it: modules loaded in a child shell are lost), before `make` and in every job:
#
#   source scripts/polaris/env.sh
#
# PBS jobs start with `module reset`, after which a plain `cuda` is a newer default, so cuda is pinned.

if ! (return 0 2>/dev/null); then
  echo "env.sh: source this file instead of running it:  source $0" >&2
  exit 1
fi

module load PrgEnv-gnu cuda/12.9
module use /soft/modulefiles
module load spack-pe-base cmake          # cmake for the OCCA build

export LIBP_CLUSTER=polaris              # selects scripts/polaris/build.mk in make.top

module -t list 2>&1
