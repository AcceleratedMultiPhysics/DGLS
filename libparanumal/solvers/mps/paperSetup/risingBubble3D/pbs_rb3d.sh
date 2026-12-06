#!/bin/bash
# Polaris job for one 3D rising bubble setup (4 A100 per node, one MPI rank per GPU), submitted by submit_polaris.sh.
# h=1/32: 1 node, 4 ranks; h=1/64: 2 nodes, 8 ranks (see submit_polaris.sh).
# Variables (qsub -v): SETUP (rc file), NRANKS (default 4 per node), CHKWALL (hours: write a checkpoint and stop after
# this wall time, set by submit_polaris.sh a bit below the job walltime), CONTINUE=1 (continue from this run's own last
# checkpoint <output>_chk_<rank>.chk if there is one; otherwise start from t=0).
# A continuation needs the same number of ranks. The setup is copied next to the output with these changes applied and
# that copy is run; the log <output>.log is appended (results/bubble3d/bubble3d.py drops the repeated report times).
#
#PBS -A stabCNS
#PBS -q preemptable
#PBS -l select=1:system=polaris
#PBS -l place=scatter
#PBS -l walltime=06:00:00
#PBS -l filesystems=home:eagle
#PBS -N rb3d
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
RUN=$(dirname ${OUT})/$(basename ${SETUP} .rc)_job${PBS_JOBID%%.*}.rc
cp ${SETUP} ${RUN}
setv () { python3 - "$RUN" "$1" "$2" <<'PY'
import re, sys
f, k, v = sys.argv[1:4]
t = open(f).read()
pat = re.compile(r'(\[' + re.escape(k) + r'\][^\n]*\n)([^\n]*)')
t = pat.sub(lambda m: m.group(1) + v, t, count=1) if pat.search(t) else t + f'\n[{k}]\n{v}\n'
open(f, 'w').write(t)
PY
}
[ -n "${CHKWALL}" ] && setv "CHECKPOINT WALLTIME" "${CHKWALL}"
if [ "${CONTINUE:-0}" = 1 ] && [ -f ${OUT}_chk_0.chk ]; then
  NCHK=$(ls ${OUT}_chk_*.chk | wc -l)
  if [ ${NCHK} -ne ${NRANKS} ]; then echo "checkpoint has ${NCHK} ranks, job has ${NRANKS}: not continuing"; exit 1; fi
  setv "RESTART FILE" "${OUT}_chk"
  setv "RESTART LEVEL SET" "FILE"
fi
echo "=== job ${PBS_JOBID}: ${RUN}, ${NRANKS} ranks on ${NNODES} node(s), $(date)" >> ${OUT}.log
/usr/bin/time -f "%e s" -a -o ${OUT}.time \
  mpiexec -n ${NRANKS} --ppn ${PPN} --depth 8 --cpu-bind depth stdbuf -oL ./mpsMain ${RUN} >> ${OUT}.log 2>&1
echo "exit $? ($(tail -1 ${OUT}.time))"
