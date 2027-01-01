#!/bin/bash
# CUDA-optimized campaign (scripts/cudaopt/campaign.sh): runs every stage that is ready and not done. Several copies can wait in the queue; each continues where the last stopped.
#SBATCH --job-name=odwarfs-cudaopt-campaign
#SBATCH --partition=hudson
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gres=gpu:2
#SBATCH --mem=0
#SBATCH --time=04:00:00
#SBATCH --output=/home/nabayanc/SOURCES/OpenDwarfs2.0-cuda-opt/results-cudaopt/slurm-campaign-%j.out
REPO=${REPO:-/home/nabayanc/SOURCES/OpenDwarfs2.0-cuda-opt}
"$REPO/scripts/cudaopt/campaign.sh"
