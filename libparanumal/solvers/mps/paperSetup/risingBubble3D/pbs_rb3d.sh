#!/bin/bash
# Polaris job for the 3D rising bubble on h=1/32 (one node, 4 A100, one MPI rank per GPU), preemptable queue.
#
# Submit from solvers/mps (account stabCNS); the first line of each setup file gives its qsub line:
#   qsub -v SETUP=paperSetup/risingBubble3D/setupRisingBubble3DTC1H32TestHex3D.rc -l walltime=00:30:00 paperSetup/risingBubble3D/pbs_rb3d.sh
#   qsub -v SETUP=paperSetup/risingBubble3D/setupRisingBubble3DTC2H32TestHex3D.rc -l walltime=00:30:00 paperSetup/risingBubble3D/pbs_rb3d.sh
#   qsub -v SETUP=paperSetup/risingBubble3D/setupRisingBubble3DTC1H32Hex3D.rc     -l walltime=04:00:00 paperSetup/risingBubble3D/pbs_rb3d.sh
#   qsub -v SETUP=paperSetup/risingBubble3D/setupRisingBubble3DTC2H32Hex3D.rc     -l walltime=24:00:00 paperSetup/risingBubble3D/pbs_rb3d.sh
# TC2 uses explicit viscosity at dt 7.8e-5 (44900 steps). There is no restart: a preempted or timed-out job has to be
# rerun from t=0, so set the walltime from the *Test run (t=0.1 is 1/30 of TC1 and 1/35 of TC2) with a margin.
#
# Each rank picks the GPU of its node-local rank (libs/core/platformDeviceConfig.cpp), so no GPU affinity wrapper is
# needed; do not restrict CUDA_VISIBLE_DEVICES per rank. The log goes next to the output files
# (runs/bubble3d/<name>/<name>.log); results/bubble3d/make_paper.sh reads the "3D sharp" lines and the .tri files.
#
#PBS -A stabCNS
#PBS -q preemptable
#PBS -l select=1:system=polaris
#PBS -l place=scatter
#PBS -l walltime=04:00:00
#PBS -l filesystems=home:eagle
#PBS -N rb3d
#PBS -j oe

cd ${PBS_O_WORKDIR}
: ${SETUP:?set SETUP=<rc file> with qsub -v}
NRANKS=${NRANKS:-4}
NNODES=$(wc -l < ${PBS_NODEFILE})
PPN=$(( (NRANKS + NNODES - 1) / NNODES ))

# build environment: use the modules mpsMain was built with, e.g.
# module use /soft/modulefiles; module load PrgEnv-gnu cudatoolkit-standalone
export OCCA_CACHE_DIR=${OCCA_CACHE_DIR:-${PBS_O_WORKDIR}/.occa}
# halo exchanges stage through the host unless libParanumal was built with -DGPU_AWARE_MPI; then set GPU_AWARE=1
if [ "${GPU_AWARE:-0}" = 1 ]; then export MPICH_GPU_SUPPORT_ENABLED=1; fi

OUT=$(awk '/^\[OUTPUT FILE NAME\]/{getline; print; exit}' ${SETUP})
mkdir -p $(dirname ${OUT})
cp ${SETUP} $(dirname ${OUT})/
echo "setup ${SETUP}, ${NRANKS} ranks on ${NNODES} node(s), output ${OUT}"
/usr/bin/time -f "%e s" -o ${OUT}.time \
  mpiexec -n ${NRANKS} --ppn ${PPN} --depth 8 --cpu-bind depth stdbuf -oL ./mpsMain ${SETUP} > ${OUT}.log 2>&1
echo "exit $? ($(cat ${OUT}.time))"
