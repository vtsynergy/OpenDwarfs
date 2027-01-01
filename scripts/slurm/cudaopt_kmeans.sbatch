#!/bin/bash
# kmeans, optimized CUDA: acceptance test and interleaved timing of the variants (scripts/cudaopt/kmeans_run.sh).  Submit from the worktree.
#SBATCH --job-name=odwarfs-cudaopt-kmeans
#SBATCH --partition=hudson
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gres=gpu:2
#SBATCH --mem=0
#SBATCH --time=00:45:00
#SBATCH --output=/home/nabayanc/SOURCES/OpenDwarfs2.0-cuda-opt/results-cudaopt/slurm-kmeans-%j.out
REPO=${REPO:-/home/nabayanc/SOURCES/OpenDwarfs2.0-cuda-opt}
"$REPO/scripts/cudaopt/kmeans_run.sh" "$REPO/results-cudaopt/kmeans-$SLURM_JOB_ID"
