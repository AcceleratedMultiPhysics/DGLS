#!/bin/bash
# Load a cluster's environment and build a solver (default mps) with its preset.
#
#   scripts/build.sh <cluster> [solver] [make options]
#   scripts/build.sh lonestar6                # OCCA (first time), the libraries and solvers/mps
#   scripts/build.sh truba mps -j32
#
# <cluster> is a folder of scripts/ with env.sh and build.mk: polaris, lonestar6, truba.
set -e
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CLUSTER=${1:?usage: scripts/build.sh <cluster> [solver] [make options]}
shift
SOLVER=mps
if [ $# -gt 0 ] && [[ $1 != -* ]]; then SOLVER=$1; shift; fi
[ -f "${HERE}/${CLUSTER}/env.sh" ] || { echo "no scripts/${CLUSTER}/env.sh; clusters: $(cd ${HERE}; ls -d */ | tr -d /)" >&2; exit 1; }

source "${HERE}/${CLUSTER}/env.sh"
cd "${HERE}/.."
[ $# -gt 0 ] || set -- -j16
make "${SOLVER}" "$@"
echo "built solvers/${SOLVER} for ${CLUSTER}"
