#!/bin/bash
# TRUBA job: one setup, one MPI rank per GPU. Submit from the solver directory:
#
#   cd solvers/mps
#   sbatch -A <account> --export=ALL,SETUP=setups/setupRisingBubbleTC1Hex3D.rc ../../scripts/truba/job.slurm
#
# Set the partition and the GPUs per node for the partition you use (sinfo, TRUBA documentation), and keep
# --ntasks-per-node equal to the GPUs per node (--gres=gpu:N); more nodes with -N. Build mpsMain on the same
# partition (see scripts/README.md). Run from /arf/scratch/<user>.
#
#SBATCH -J mps
#SBATCH -p barbun-cuda
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:1
#SBATCH -c 10
#SBATCH --time=01:00:00
#SBATCH -o mps_%j.out
#SBATCH -e mps_%j.out

cd ${SLURM_SUBMIT_DIR}
LIBP=$(cd ../.. && pwd)
source ${LIBP}/scripts/truba/env.sh > /dev/null
source ${LIBP}/scripts/common.sh
check_solver || exit 1
: ${SETUP:?set SETUP=<setup.rc> with sbatch --export=ALL,SETUP=...}

export OMP_NUM_THREADS=1
export OCCA_CACHE_DIR=${OCCA_CACHE_DIR:-${SLURM_SUBMIT_DIR}/.occa_truba}
ulimit -c 0

# libParanumal gives local rank r the device r
RC=$(prepare_setup ${SETUP} CUDA)
echo "truba: ${SETUP} on ${SLURM_NTASKS} ranks, ${SLURM_NNODES} node(s), partition ${SLURM_JOB_PARTITION}"
T0=${SECONDS}
srun stdbuf -oL -eL ./mpsMain ${RC}
echo "exit $? after $((SECONDS-T0)) s"
