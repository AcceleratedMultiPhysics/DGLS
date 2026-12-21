# Lonestar6 A100 node: GPU 0 is on socket 0 (cores 0-63), GPUs 1 and 2 on socket 1 (cores 64-127).
# libParanumal gives local rank r the GPU r, so local rank 0 runs on core 0 (socket 0), ranks 1 and 2 on cores 64 and 96
# (socket 1). Intel MPI pinning, launched with ibrun; one host thread per rank, the work is on the GPU.
export OMP_NUM_THREADS=1
export I_MPI_PIN=1
export I_MPI_PIN_PROCESSOR_LIST=0,64,96
