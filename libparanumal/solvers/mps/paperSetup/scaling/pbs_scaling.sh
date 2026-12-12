#!/bin/bash
# One PBS job = one node count: runs, one after the other, every scaling setup listed in SETUPS (submit_scaling.sh
# fills it with all strong and weak setups of the machine that use this node count; weak runs with fewer ranks than a node,
# e.g. P = 1, 2, 6, run in the one-node job). Submit from solvers/mps with submit_scaling.sh, not by hand.
#
# Each run: TIMING WARMUP STEPS untimed steps + TIMING STEPS timed steps, no output files; the log ends with
#   TIMING ranks <P> elements <K> N 4 steps 100 per_step ... levelset ... flow ... band ... itP ... itU ... itV ... itW ...
# Logs: runs/scaling/<machine>/<group>/<name>/<name>.log (+ .time with the bash wall time of the whole run).
#
# Variables (qsub -v): MACHINE (polaris|aurora), SETUPS (colon-separated rc files), GPU_AWARE (1: GPU-aware MPI).
#PBS -l place=scatter
#PBS -j oe

cd ${PBS_O_WORKDIR}
: ${MACHINE:?} ${SETUPS:?}
NNODES=$(wc -l < ${PBS_NODEFILE})
export OCCA_CACHE_DIR=${OCCA_CACHE_DIR:-${PBS_O_WORKDIR}/.occa_${MACHINE}}

case ${MACHINE} in
  polaris)
    GPN=4
    # load the modules mpsMain was built with, e.g.
    # module use /soft/modulefiles; module load PrgEnv-gnu cudatoolkit-standalone
    [ "${GPU_AWARE:-0}" = 1 ] && export MPICH_GPU_SUPPORT_ENABLED=1
    BIND="--depth 8 --cpu-bind depth"
    ;;
  aurora)
    GPN=12
    # load the modules mpsMain was built with (oneAPI is the default environment on Aurora)
    # all 12 tiles visible as devices; rank r on a node takes device r (libs/core/platformDeviceConfig.cpp),
    # so no gpu_tile_compact.sh / ZE_AFFINITY_MASK wrapper
    export ZE_FLAT_DEVICE_HIERARCHY=FLAT
    [ "${GPU_AWARE:-0}" = 1 ] && export MPIR_CVAR_ENABLE_GPU=1 || export MPIR_CVAR_ENABLE_GPU=0
    BIND="--cpu-bind list:1-8:9-16:17-24:25-32:33-40:41-48:53-60:61-68:69-76:77-84:85-92:93-100"
    ;;
  *) echo "unknown MACHINE ${MACHINE}"; exit 1;;
esac

echo "${MACHINE}: ${NNODES} node(s), setups: ${SETUPS}"
for SETUP in ${SETUPS//:/ }; do
  P=$(basename ${SETUP} | sed -E 's/.*P([0-9]+)Hex3D.rc/\1/')
  PPN=$(( P < GPN ? P : GPN ))
  NEED=$(( (P + GPN - 1) / GPN ))
  if [ ${NEED} -gt ${NNODES} ]; then echo "skip ${SETUP}: needs ${NEED} nodes"; continue; fi
  OUT=$(awk '/^\[OUTPUT FILE NAME\]/{getline; print; exit}' ${SETUP})
  mkdir -p $(dirname ${OUT}); cp ${SETUP} $(dirname ${OUT})/
  if grep -q "^TIMING ranks" ${OUT}.log 2>/dev/null && [ "${FORCE:-0}" != 1 ]; then echo "done already: ${OUT}.log"; continue; fi
  echo "== ${SETUP}: ${P} ranks, ${PPN} per node"
  T0=${SECONDS}
  mpiexec -n ${P} --ppn ${PPN} ${BIND} stdbuf -oL ./mpsMain ${SETUP} > ${OUT}.log 2>&1
  RC=$?
  echo "$((SECONDS-T0)) s" > ${OUT}.time
  echo "exit ${RC} ($((SECONDS-T0)) s): $(grep '^TIMING ranks' ${OUT}.log)"
done
