#!/bin/bash
# One GPU tile per MPI rank on Aurora (6 GPUs x 2 tiles per node), in the style of ALCF's set_affinity_gpu_aurora.sh /
# gpu_tile_compact.sh: local rank r sees only GPU r/2, tile r%2, as its single Level Zero device 0
# (ZE_FLAT_DEVICE_HIERARCHY=COMPOSITE with ZE_AFFINITY_MASK=<gpu>.<tile>, GPUs in PCI order).
#
#   mpiexec -n 12 --ppn 12 --cpu-bind=list:... scripts/aurora/gpu_tile_affinity.sh ./mpsMain setup.rc
#
# AFFINITY_VERBOSE=1: every rank prints host, local rank, mask, the cores it may run on and the visible devices.
# libParanumal then gives every rank device 0 of its one visible device and prints a harmless
# "oversubscribing device 0" warning per rank.

LR=${PALS_LOCAL_RANKID:-${MPI_LOCALRANKID:-0}}
NGPU=6; NTILE=2
GPU=$(( (LR / NTILE) % NGPU ))
TILE=$(( LR % NTILE ))

unset EnableWalkerPartition                       # no implicit scaling across the two tiles
export ZE_FLAT_DEVICE_HIERARCHY=COMPOSITE
export ZE_ENABLE_PCI_ID_DEVICE_ORDER=1
export ZE_AFFINITY_MASK=${GPU}.${TILE}
unset ONEAPI_DEVICE_SELECTOR                       # the mask already selects one tile; keep Level Zero + OpenCL visible

if [ "${AFFINITY_VERBOSE:-0}" = 1 ]; then
  CORES=$(taskset -cp $$ 2>/dev/null | awk -F': ' '{print $2}')
  echo "affinity: host $(hostname -s) rank ${PMIX_RANK:-${PALS_RANKID:-?}} local ${LR} -> GPU ${GPU} tile ${TILE}" \
       "(ZE_AFFINITY_MASK=${ZE_AFFINITY_MASK}), cores ${CORES}"
  if [ "${LR}" = 0 ] && command -v sycl-ls > /dev/null; then
    echo "affinity: devices seen by local rank 0:"; sycl-ls 2>&1 | sed 's/^/affinity:   /'
  fi
fi
exec "$@"
