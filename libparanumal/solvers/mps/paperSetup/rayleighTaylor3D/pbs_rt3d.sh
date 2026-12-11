#!/bin/bash
# Polaris job for one 3D Rayleigh-Taylor setup (4 A100 per node, one MPI rank per GPU). Submit from solvers/mps with
# submit_polaris.sh (contour runs and scaling series; nodes = ceil(P/4), P from the setup name), or by hand:
#   qsub -v SETUP=paperSetup/rayleighTaylor3D/contour/setupRT3DContourH64Hex3D.rc,NRANKS=16 -l select=4:system=polaris \
#        -l walltime=04:00:00 paperSetup/rayleighTaylor3D/pbs_rt3d.sh
#
# Each rank picks the GPU of its node-local rank (libs/core/platformDeviceConfig.cpp): no GPU affinity wrapper, do not
# restrict CUDA_VISIBLE_DEVICES per rank. The log goes next to the output (runs/rt3d/<group>/<name>/<name>.log).
# A scaling run prints "TIMING ranks ... per_step ..." at the end; results/rt3d/rt3d.py collects these lines.
# The first run compiles the kernels into OCCA_CACHE_DIR; later runs reuse them (compilation is outside the timing).
#
#PBS -A stabCNS
#PBS -q preemptable
#PBS -l select=1:system=polaris
#PBS -l place=scatter
#PBS -l walltime=00:30:00
#PBS -l filesystems=home:eagle
#PBS -N rt3d
#PBS -j oe

cd ${PBS_O_WORKDIR}
: ${SETUP:?set SETUP=<rc file> with qsub -v}
NNODES=$(wc -l < ${PBS_NODEFILE})
NRANKS=${NRANKS:-$((4*NNODES))}
PPN=$(( (NRANKS + NNODES - 1) / NNODES ))

# build environment: load the modules mpsMain was built with, e.g.
# module use /soft/modulefiles; module load PrgEnv-gnu cudatoolkit-standalone
export OCCA_CACHE_DIR=${OCCA_CACHE_DIR:-${PBS_O_WORKDIR}/.occa}
# halo exchanges stage through the host unless libParanumal was built with -DGPU_AWARE_MPI; then set GPU_AWARE=1
if [ "${GPU_AWARE:-0}" = 1 ]; then export MPICH_GPU_SUPPORT_ENABLED=1; fi

OUT=$(awk '/^\[OUTPUT FILE NAME\]/{getline; print; exit}' ${SETUP})
mkdir -p $(dirname ${OUT})
cp ${SETUP} $(dirname ${OUT})/
echo "setup ${SETUP}, ${NRANKS} ranks on ${NNODES} node(s) (${PPN} per node), output ${OUT}"
T0=${SECONDS}   # wall time with the bash timer (no /usr/bin/time on the Polaris compute nodes)
mpiexec -n ${NRANKS} --ppn ${PPN} --depth 8 --cpu-bind depth stdbuf -oL ./mpsMain ${SETUP} > ${OUT}.log 2>&1
RC=$?
echo "$((SECONDS-T0)) s" > ${OUT}.time
echo "exit ${RC} ($((SECONDS-T0)) s)"
