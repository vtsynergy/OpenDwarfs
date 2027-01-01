#!/bin/bash
# Generate hip/ from cuda/ with hipify-perl, build both HIP toolchains, and run each build once for validation (no timing).
# Submit:  sbatch scripts/slurm/hip_port.sbatch          Options through the environment:  sbatch --export=ALL,PORT_ARGS="--only crc,nw --force" ...
# Results: omp/results/hip-port-<jobid>/{matrix.csv,hipify-warnings.txt,*.build.log,*.run.log}
#SBATCH --job-name=odwarfs-hip-port
#SBATCH --partition=hudson
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gres=gpu:1
#SBATCH --mem=0
#SBATCH --time=02:00:00
#SBATCH --output=/home/nabayanc/SOURCES/OpenDwarfs2.0/omp/results/slurm-hip-port-%j.out
REPO=${REPO:-/home/nabayanc/SOURCES/OpenDwarfs2.0}
cd "$REPO" || exit 1
echo "job $SLURM_JOB_ID on $(hostname) $(date)"
scripts/hip_port.sh --outdir "$REPO/omp/results/hip-port-$SLURM_JOB_ID" ${PORT_ARGS:-}
