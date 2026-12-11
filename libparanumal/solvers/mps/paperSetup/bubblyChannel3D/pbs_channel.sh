#!/bin/bash
# Polaris job for one bubbly channel setup (4 A100 per node, one MPI rank per GPU), submitted by submit_polaris.sh.
# Variables (qsub -v): SETUP (rc file), NRANKS, CHKWALL (hours: write a checkpoint and stop after this wall time, a bit
# below the job walltime; default 0.25 h less than the requested walltime is set by submit_polaris.sh), CONTINUE=1 (continue
# from this run's own last checkpoint instead of the RESTART FILE/initial condition of the setup).
# The setup is copied next to the output with these changes applied, and that copy is run; logs are appended.
#
#PBS -A stabCNS
#PBS -q preemptable
#PBS -l select=1:system=polaris
#PBS -l place=scatter
#PBS -l walltime=06:00:00
#PBS -l filesystems=home:eagle
#PBS -N channel3d
#PBS -j oe

cd ${PBS_O_WORKDIR}
: ${SETUP:?set SETUP=<rc file> with qsub -v}
NNODES=$(wc -l < ${PBS_NODEFILE})
NRANKS=${NRANKS:-$((4*NNODES))}
PPN=$(( (NRANKS + NNODES - 1) / NNODES ))
export OCCA_CACHE_DIR=${OCCA_CACHE_DIR:-${PBS_O_WORKDIR}/.occa}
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
if [ "${CONTINUE:-0}" = 1 ] && ls ${OUT}_chk_0.chk >/dev/null 2>&1; then
  setv "RESTART FILE" "${OUT}_chk"
  setv "RESTART LEVEL SET" "FILE"
fi
echo "=== job ${PBS_JOBID}: ${RUN}, ${NRANKS} ranks on ${NNODES} node(s), $(date)" >> ${OUT}.log
T0=${SECONDS}   # wall time with the bash timer (no /usr/bin/time on the Polaris compute nodes)
mpiexec -n ${NRANKS} --ppn ${PPN} --depth 8 --cpu-bind depth stdbuf -oL ./mpsMain ${RUN} >> ${OUT}.log 2>&1
RC=$?
echo "$((SECONDS-T0)) s" >> ${OUT}.time
echo "exit ${RC} ($((SECONDS-T0)) s)"
