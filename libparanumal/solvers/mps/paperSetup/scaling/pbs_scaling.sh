#!/bin/bash
# One PBS job runs, one after the other, the scaling setups listed in SETUPS (submit_scaling.sh: one group and size per
# job, in order of P); a run with fewer ranks than the job's nodes x GPUs uses the first nodes. Submit from solvers/mps
# with submit_scaling.sh.
#
# Each run: TIMING WARMUP STEPS untimed steps + TIMING STEPS timed steps, no output files; the log ends with
#   TIMING ranks <P> elements <K> N 4 steps 100 per_step ... levelset ... flow ... band ... itP ... itU ... itV ... itW ...
# Logs: runs/scaling/<machine>/<group>/<name>/<name>.log (+ .time with the bash wall time of the whole run).
#
# Variables (qsub -v): MACHINE (polaris|aurora), SETUPS (colon-separated rc files), GPU_AWARE (1: GPU-aware MPI),
# GPU_BIND (aurora: flat (default) | compact), NUMA_BIND (polaris: 1 (default) rank next to its GPU | 0 old binding),
# FORCE (1: rerun finished setups).
#PBS -l place=scatter
#PBS -j oe

cd ${PBS_O_WORKDIR}
# no core files: crashed ranks dumped cores into the working directory and filled the home quota on Polaris (2026-12-12);
# run from the project file system (/eagle/<project>/..., /flare/<project>/...), not from home
ulimit -c 0
: ${MACHINE:?} ${SETUPS:?}
NNODES=$(wc -l < ${PBS_NODEFILE})
export OCCA_CACHE_DIR=${OCCA_CACHE_DIR:-${PBS_O_WORKDIR}/.occa_${MACHINE}}

case ${MACHINE} in
  polaris)
    GPN=4
    # load the modules mpsMain was built with, e.g.
    # module use /soft/modulefiles; module load PrgEnv-gnu cudatoolkit-standalone
    [ "${GPU_AWARE:-0}" = 1 ] && export MPICH_GPU_SUPPORT_ENABLED=1
    # rank r -> cores next to GPU r. libParanumal gives local rank r device r, but on Polaris GPU r is attached to NUMA
    # domain 3-r (ALCF device affinity table: GPU0 cores 24-31, GPU1 16-23, GPU2 8-15, GPU3 0-7), so "--depth 8
    # --cpu-bind depth" (rank 0 on cores 0-7) put every rank on the NUMA domain farthest from its GPU, and every
    # host-staged halo copy crossed the socket fabric (runs before 2026-12-13). NUMA_BIND=0 restores the old binding.
    if [ "${NUMA_BIND:-1}" = 1 ]; then BIND="--cpu-bind list:24-31:16-23:8-15:0-7"; else BIND="--depth 8 --cpu-bind depth"; fi
    ;;
  aurora)
    GPN=12
    # load the modules mpsMain was built with (oneAPI is the default environment on Aurora)
    # GPU binding (ALCF user guide): the Aurora PE default is ZE_FLAT_DEVICE_HIERARCHY=COMPOSITE (6 devices of 2 tiles),
    # where ALCF recommends gpu_tile_compact.sh (ZE_AFFINITY_MASK per rank). libParanumal instead gives local rank r the
    # device r (libs/core/platformDeviceConfig.cpp), so here every tile is made a device of its own (FLAT, 12 devices,
    # in PCI order: device 2g+t = GPU g tile t) and no mask is set. With the CPU list below, ranks 0-5 run on socket 0
    # and use the tiles of GPUs 0-2, ranks 6-11 socket 1 and GPUs 3-5 (the mapping of gpu_tile_compact.sh).
    # ONEAPI_DEVICE_SELECTOR keeps only the Level Zero GPU platform, so the DPCPP platform 0 (PLATFORM NUMBER default)
    # is the GPUs. (GPU_BIND=compact: use gpu_tile_compact.sh instead; every rank then sees one device and libParanumal
    # prints a harmless "oversubscribing device 0" warning per rank.)
    export ZE_ENABLE_PCI_ID_DEVICE_ORDER=1
    if [ "${GPU_BIND:-flat}" = compact ]; then
      WRAP=gpu_tile_compact.sh
    else
      export ZE_FLAT_DEVICE_HIERARCHY=FLAT
      export ONEAPI_DEVICE_SELECTOR=level_zero:gpu
    fi
    # GPU-aware MPI is on by default on Aurora; off unless the build uses it (ALCF: disable when not needed)
    [ "${GPU_AWARE:-0}" = 1 ] && export MPIR_CVAR_ENABLE_GPU=1 || export MPIR_CVAR_ENABLE_GPU=0
    # ALCF list binding for 12 ranks per node: 8 cores per rank, 6 ranks per socket (cores 0 and 52 left to the OS)
    BIND="--cpu-bind=list:1-8:9-16:17-24:25-32:33-40:41-48:53-60:61-68:69-76:77-84:85-92:93-100"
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
  mpiexec -n ${P} --ppn ${PPN} ${BIND} ${WRAP} stdbuf -oL ./mpsMain ${SETUP} > ${OUT}.log 2>&1
  RC=$?
  echo "$((SECONDS-T0)) s" > ${OUT}.time
  echo "exit ${RC} ($((SECONDS-T0)) s): $(grep '^TIMING ranks' ${OUT}.log)"
done
