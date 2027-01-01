#!/bin/bash
# Queue the HIP campaign as a chain of 4-hour chunks on the hudson partition. Chunk k+1 starts only after chunk k has ended
# (afterany), so the node is never held by more than one chunk and the queue wait of later chunks overlaps with earlier ones.
# A chunk that finds the campaign complete exits at once, and the last chunk to run cancels the ones still queued.
#   scripts/slurm/hip_campaign_submit.sh [CHUNKS] [--hold-timed]
#     CHUNKS        number of chunks to queue (default 4 = at most 16 node hours)
#     --hold-timed  stop after the validation stages (HOLD_TIMED=1), to fix the port before the timed matrix
# Resubmit it any time: finished stages are skipped. Status:  cat omp/results/hip-campaign/REPORT.md    Cancel:  scancel $(cat omp/results/hip-campaign/state/chain.jobs)
REPO=${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}
N=4; EXPORT="ALL"
for a in "$@"; do case $a in --hold-timed) EXPORT="ALL,HOLD_TIMED=1";; [0-9]*) N=$a;; esac; done
CAMP=$REPO/omp/results/hip-campaign; mkdir -p "$CAMP/state"; : > "$CAMP/state/chain.jobs"
prev=""
for i in $(seq 1 "$N"); do
  dep=(); [ -n "$prev" ] && dep=(--dependency=afterany:$prev)
  id=$(sbatch --parsable --export="$EXPORT" "${dep[@]}" "$REPO/scripts/slurm/hip_campaign.sbatch") || { echo "sbatch failed"; exit 1; }
  echo "$id" >> "$CAMP/state/chain.jobs"; prev=$id; echo "queued chunk $i: job $id"
done
echo "chain recorded in $CAMP/state/chain.jobs"
