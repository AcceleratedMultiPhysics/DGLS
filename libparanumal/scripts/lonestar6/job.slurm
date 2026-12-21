#!/bin/bash
# Lonestar6 job: one setup, one MPI rank per A100 (3 per node). Submit from the solver directory:
#
#   cd solvers/mps
#   sbatch -A <allocation> --export=ALL,SETUP=setups/setupRisingBubbleTC1Hex3D.rc ../../scripts/lonestar6/job.slurm
#
# More nodes: -N <nodes> -n <3 x nodes>. Queues: gpu-a100 (<= 8 nodes, 48 h), gpu-a100-dev (<= 2 nodes, 2 h),
# gpu-a100-small (1 GPU, 48 h); `qlimits` shows the current limits. Lonestar6 rejects --gres/--gpus-per-task:
# a gpu-a100 node always has its 3 GPUs. Run from $SCRATCH (purged after 10 days without access) or $WORK.
#
#SBATCH -J mps
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 3
#SBATCH -t 01:00:00
#SBATCH -o mps_%j.out
#SBATCH -e mps_%j.out

cd ${SLURM_SUBMIT_DIR}
LIBP=$(cd ../.. && pwd)
source ${LIBP}/scripts/lonestar6/env.sh > /dev/null
source ${LIBP}/scripts/common.sh
check_solver || exit 1
: ${SETUP:?set SETUP=<setup.rc> with sbatch --export=ALL,SETUP=...}

source ${LIBP}/scripts/lonestar6/binding.sh
export OCCA_CACHE_DIR=${OCCA_CACHE_DIR:-${SLURM_SUBMIT_DIR}/.occa_lonestar6}
ulimit -c 0

RC=$(prepare_setup ${SETUP} CUDA)
echo "lonestar6: ${SETUP} on ${SLURM_NTASKS} ranks, ${SLURM_NNODES} node(s), partition ${SLURM_JOB_PARTITION}"
T0=${SECONDS}
ibrun stdbuf -oL -eL ./mpsMain ${RC}
echo "exit $? after $((SECONDS-T0)) s"
