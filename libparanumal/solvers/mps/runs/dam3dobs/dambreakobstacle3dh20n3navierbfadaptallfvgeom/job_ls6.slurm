#!/bin/bash
# Lonestar6 job for the h = 0.02 Kleefsman dam break (setupDamBreakObstacleH20N3NavierBFAdaptAllFVGeomHex3D.rc):
# 24 ranks = 8 A100 nodes x 3 GPUs (~17,600 elements per GPU), queue gpu-a100 (<= 8 nodes, <= 48 h). From solvers/mps:
#
#   sbatch -A <allocation> runs/dam3dobs/dambreakobstacle3dh20n3navierbfadaptallfvgeom/job_ls6.slurm
#
# The run stops CHECKPOINT_MARGIN minutes (default 30) before the job's time limit and writes its checkpoint; submit the
# same command again and it continues from that checkpoint (RESTART=auto, default). RESTART=none starts from t = 0.
# Every job writes its own log, <name>_<jobid>.log, in the run folder. See README.md in this folder.
#
#SBATCH -J dam3d_h20
#SBATCH -p gpu-a100
#SBATCH -N 8
#SBATCH -n 24
#SBATCH -t 48:00:00
#SBATCH -o dam3d_h20_%j.out
#SBATCH -e dam3d_h20_%j.out

cd ${SLURM_SUBMIT_DIR}                                       # solvers/mps
LIBP=$(cd ../.. && pwd)
source ${LIBP}/scripts/lonestar6/env.sh > /dev/null
source ${LIBP}/scripts/common.sh
check_solver || exit 1

N=dambreakobstacle3dh20n3navierbfadaptallfvgeom
R=runs/dam3dobs/$N
SETUP=$R/setupDamBreakObstacleH20N3NavierBFAdaptAllFVGeomHex3D.rc
[ -f meshes/dam3d_obs_h20.msh ] || { echo "no meshes/dam3d_obs_h20.msh: python3 meshes/genTankObstacleHex.py meshes/dam3d_obs_h20.msh 0.02"; exit 1; }

# restart: the single checkpoint set <name>_chk_<rank>.chk, if all ranks' files are there
RESTART=${RESTART:-auto}
if [ "$RESTART" = auto ]; then
  RESTART=
  NCHK=$(ls $R/${N}_chk_*.chk 2>/dev/null | grep -cE "_chk_[0-9]+\.chk$")
  if [ ${NCHK} -eq ${SLURM_NTASKS} ]; then
    RESTART=$R/${N}_chk
    ls $R/${N}_chk_*.chk.tmp > /dev/null 2>&1 && echo "WARNING: unfinished checkpoint files (.tmp) in $R: the last write was interrupted; check the times in the logs"
  elif [ ${NCHK} -gt 0 ]; then
    echo "checkpoint incomplete: ${NCHK} of ${SLURM_NTASKS} rank files in $R; set RESTART=none to start again"; exit 1
  fi
elif [ "$RESTART" = none ]; then
  RESTART=
fi
export RESTART

# CHECKPOINT WALLTIME [h] = job time limit - margin (squeue %l: [days-]hours:minutes:seconds)
TL=$(squeue -h -j ${SLURM_JOB_ID} -o %l)
CWT=$(echo "${TL:-48:00:00} ${CHECKPOINT_MARGIN:-30}" | awk '{d=0; t=$1; if (index(t,"-")) {split(t,x,"-"); d=x[1]; t=x[2]}
      n=split(t,a,":"); h=(n==3)?a[1]+a[2]/60+a[3]/3600:a[1]/60+a[2]/3600; printf "%.3f", 24*d+h-$2/60}')

source ${LIBP}/scripts/lonestar6/binding.sh
export OCCA_CACHE_DIR=${OCCA_CACHE_DIR:-${SLURM_SUBMIT_DIR}/.occa_lonestar6}
ulimit -c 0

RC=$(prepare_setup ${SETUP} CUDA)
printf '\n[CHECKPOINT WALLTIME]\n%s\n' "${CWT}" >> ${RC}
LOG=$R/${N}_${SLURM_JOB_ID}.log
echo "lonestar6: $N on ${SLURM_NTASKS} ranks, ${SLURM_NNODES} nodes, time limit ${TL}, CHECKPOINT WALLTIME ${CWT} h, restart '${RESTART:-none}', log ${LOG}"
T0=${SECONDS}
ibrun stdbuf -oL -eL ./mpsMain ${RC} > ${LOG} 2>&1
echo "exit $? after $((SECONDS-T0)) s"
tail -3 ${LOG}
