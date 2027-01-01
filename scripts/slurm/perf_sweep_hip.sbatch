#!/bin/bash
# CPU thread sweep for HIP-CPU (the points of Addendum 3: 8, 32, 128, 1 threads), with the Clang OpenMP baseline measured at the same thread count in the same job.
# Reduced repetitions (3 starts x (1 warm-up + 3 repetitions)); resumable per app and thread point; resubmits itself when time runs out.
# Submit once:  sbatch scripts/slurm/perf_sweep_hip.sbatch      Results: omp/results/perf-sweep-hip-t<N>/
#SBATCH --job-name=odwarfs-sweep-hip
#SBATCH --partition=hudson
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gres=gpu:2
#SBATCH --mem=0
#SBATCH --time=04:00:00
#SBATCH --output=/home/nabayanc/SOURCES/OpenDwarfs2.0/omp/results/slurm-sweep-hip-%j.out
REPO=${REPO:-/home/nabayanc/SOURCES/OpenDwarfs2.0}
CHAIN_LEFT=${CHAIN_LEFT:-3}
cd "$REPO" || exit 1
END=$(date -d "$(scontrol show job "$SLURM_JOB_ID" | grep -o 'EndTime=[^ ]*' | cut -d= -f2)" +%s)
echo "job $SLURM_JOB_ID on $(hostname) $(date) chain_left=$CHAIN_LEFT end=$(date -d @$END +%T)"
# the HIP-CPU binaries must have been built on this node (the campaign does that); stop rather than time stale ones
for d in dense-linear-algebra/lud graph-traversal/bfs; do [ -x "hip/$d/build-cpu/$(ls hip/$d/build-cpu 2>/dev/null | grep -v obj | head -1)" ] || { echo "ABORT: no HIP-CPU build in hip/$d"; exit 1; }; done
more=0
for t in 8 32 128 1; do
  scripts/perf_final.sh --outdir "$REPO/omp/results/perf-sweep-hip-t$t" --threads $t --devices cpu --cfgs "omp-clang hip-cpu" --reps 3 --warmup 1 --timeout 900 --end-epoch "$END" --reserve 900
  rc=$?; echo "point t=$t exit $rc at $(date)"; [ $rc -eq 75 ] && { more=1; break; }
done
if [ $more -eq 1 ] && [ "$CHAIN_LEFT" -gt 0 ]; then
  sbatch --export=ALL,CHAIN_LEFT=$((CHAIN_LEFT-1)) --dependency=afterany:$SLURM_JOB_ID "$REPO/scripts/slurm/perf_sweep_hip.sbatch"
fi
exit 0
