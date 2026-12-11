#!/bin/bash
# Polaris job for the 3D dam break with a cylinder (paper sec:damcyl3d): 2 nodes x 4 A100, one MPI rank per GPU.
# Submit from solvers/mps:
#   qsub -v SETUP=paperSetup/damBreakCylinder3D/setupDamBreakCylinder3DH0625Hex3D.rc paperSetup/damBreakCylinder3D/pbs_dam3dcyl.sh
# Continue from the last checkpoint (every 0.1 s, and at CHECKPOINT WALLTIME before the job limit); same rank count:
#   qsub -v SETUP=...,RESUME=1 paperSetup/damBreakCylinder3D/pbs_dam3dcyl.sh
# The mesh (not in git) is generated on the login/compute node if missing (python3 with numpy).
# Output: runs/dam3dcyl/<name>/ (.tri every 0.05, VTU every 0.2, log <name>.log, resumed runs <name>_resume<date>.log).
#
#PBS -A stabCNS
#PBS -q preemptable
#PBS -l select=2:system=polaris
#PBS -l place=scatter
#PBS -l walltime=08:00:00
#PBS -l filesystems=home:eagle
#PBS -N dam3dcyl
#PBS -j oe

cd ${PBS_O_WORKDIR}
: ${SETUP:?set SETUP=<rc file> with qsub -v}
NNODES=$(wc -l < ${PBS_NODEFILE})
NRANKS=${NRANKS:-$((4*NNODES))}
PPN=$(( (NRANKS + NNODES - 1) / NNODES ))

# build environment: load the modules mpsMain was built with, e.g.
# module use /soft/modulefiles; module load PrgEnv-gnu cudatoolkit-standalone
export OCCA_CACHE_DIR=${OCCA_CACHE_DIR:-${PBS_O_WORKDIR}/.occa}
if [ "${GPU_AWARE:-0}" = 1 ]; then export MPICH_GPU_SUPPORT_ENABLED=1; fi

MESH=$(awk '/^\[MESH FILE\]/{getline; print; exit}' ${SETUP})
if [ ! -f ${MESH} ]; then
  ARGS=$(awk '/^# mesh:/{for(i=5;i<=NF;i++){if($i ~ /^\(/) break; printf "%s ", $i}; exit}' ${SETUP})
  echo "generating ${MESH}: python3 meshes/genTankCylinderHex.py ${ARGS}"
  python3 meshes/genTankCylinderHex.py ${ARGS} || exit 1
fi

OUT=$(awk '/^\[OUTPUT FILE NAME\]/{getline; print; exit}' ${SETUP})
mkdir -p $(dirname ${OUT})
LOG=${OUT}.log
if [ "${RESUME:-0}" = 1 ]; then
  [ -f ${OUT}_chk_0.chk ] || { echo "no checkpoint ${OUT}_chk_0.chk"; exit 1; }
  R=$(dirname ${OUT})/setup_resume.rc; cp ${SETUP} ${R}
  printf '\n[RESTART FILE]\n%s\n' "${OUT}_chk" >> ${R}
  SETUP=${R}; LOG=${OUT}_resume$(date +%Y%m%d%H%M).log
else
  cp ${SETUP} $(dirname ${OUT})/
fi
echo "setup ${SETUP}, ${NRANKS} ranks on ${NNODES} node(s) (${PPN} per node), log ${LOG}"
T0=${SECONDS}   # wall time with the bash timer (no /usr/bin/time on the Polaris compute nodes)
mpiexec -n ${NRANKS} --ppn ${PPN} --depth 8 --cpu-bind depth stdbuf -oL ./mpsMain ${SETUP} > ${LOG} 2>&1
RC=$?
echo "$((SECONDS-T0)) s" > ${OUT}.time
echo "exit ${RC} ($((SECONDS-T0)) s)"
