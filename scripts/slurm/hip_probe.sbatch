#!/bin/bash
# Records what hudson provides for HIP and runs one small HIP program through each route. Short job. Submit:  sbatch scripts/slurm/hip_probe.sbatch
# Results: omp/results/hip-probe-<jobid>/probe.txt
#SBATCH --job-name=odwarfs-hip-probe
#SBATCH --partition=hudson
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gres=gpu:1
#SBATCH --time=00:20:00
#SBATCH --output=/home/nabayanc/SOURCES/OpenDwarfs2.0/omp/results/slurm-hip-probe-%j.out
REPO=${REPO:-/home/nabayanc/SOURCES/OpenDwarfs2.0}
"$REPO/scripts/hip_probe/probe.sh" "$REPO/omp/results/hip-probe-$SLURM_JOB_ID"
