#!/bin/bash
# Short job: explains the HIP/CUDA difference of kmeans (scripts/kmeans_ab.sh). Submit:  sbatch scripts/slurm/kmeans_ab.sbatch
#SBATCH --job-name=odwarfs-kmeans-ab
#SBATCH --partition=hudson
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gres=gpu:2
#SBATCH --mem=0
#SBATCH --time=00:40:00
#SBATCH --output=/home/nabayanc/SOURCES/OpenDwarfs2.0/omp/results/slurm-kmeans-ab-%j.out
REPO=${REPO:-/home/nabayanc/SOURCES/OpenDwarfs2.0}
cd "$REPO" || exit 1
scripts/kmeans_ab.sh "$REPO/omp/results/kmeans-ab-$SLURM_JOB_ID"
