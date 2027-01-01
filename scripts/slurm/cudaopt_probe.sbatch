#!/bin/bash
# Checks which CUDA libraries and APIs work on hudson (cuBLAS, cuFFT, cuSPARSE, cuSOLVER, Thrust, CUB, CUDA Graphs, cooperative launch). Short job.
# Submit from the worktree:  sbatch scripts/slurm/cudaopt_probe.sbatch      Results: results-cudaopt/probe-<jobid>/probe.txt
#SBATCH --job-name=odwarfs-cudaopt-probe
#SBATCH --partition=hudson
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gres=gpu:1
#SBATCH --time=00:20:00
#SBATCH --output=/home/nabayanc/SOURCES/OpenDwarfs2.0-cuda-opt/results-cudaopt/slurm-probe-%j.out
REPO=${REPO:-/home/nabayanc/SOURCES/OpenDwarfs2.0-cuda-opt}
"$REPO/scripts/cudaopt/libs_probe.sh" "$REPO/results-cudaopt/probe-$SLURM_JOB_ID"
