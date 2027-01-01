#!/bin/bash
# Resumable CUDA-optimized campaign. One Slurm job runs every stage that is ready and not yet done, in order, as long as the walltime left covers the stage.
# A stage is ready when scripts/cudaopt/<stage>_run.sh exists and is executable (probe uses libs_probe.sh). Stage scripts are read when the stage starts, so they can
# be written or edited while the job waits in the queue.  State: results-cudaopt/state/<stage>.done (finished), <stage>.fail (number of failures; three failures skip the stage).
# To rerun a stage, delete its state files.  Each stage writes results-cudaopt/<stage>-c<jobid>/.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; STATE="$HERE/results-cudaopt/state"; mkdir -p "$STATE"
JOB=${SLURM_JOB_ID:-local}; LOG="$HERE/results-cudaopt/campaign-$JOB.log"; exec > >(tee -a "$LOG") 2>&1
STAGES="probe kmeans nqueens swat crc hmm lud prof nqlevel improved nqabl sass"          # fft and spmv have no stage: see cuda/OPTIMIZED.md
need() { case $1 in probe) echo 20;; kmeans) echo 45;; prof) echo 60;; improved) echo 60;; sass) echo 125;; *) echo 30;; esac; }      # minutes of walltime a stage needs
left_min() { local l d=0 h m s; l=$(squeue -h -j "$JOB" -o %L 2>/dev/null); [ -z "$l" ] && { echo 999; return; }; [[ $l == *-* ]] && { d=${l%%-*}; l=${l#*-}; }
  IFS=: read -r a b c <<<"$l"; if [ -z "$c" ]; then h=0; m=$a; s=$b; else h=$a; m=$b; s=$c; fi; echo $(( 10#$d*1440 + 10#$h*60 + 10#$m )); }
echo "campaign job $JOB on $(hostname) at $(date); branch $(git -C "$HERE" branch --show-current)"
# Phase 1: build every ready stage once (BUILD_ONLY), so that one visit to the node reports all compile errors even if the walltime is short. A stage whose build fails is skipped in phase 2.
declare -A BUILT
for s in $STAGES; do
  script="$HERE/scripts/cudaopt/${s}_run.sh"; [ "$s" = probe ] && continue; [ "$s" = prof ] && continue; [ "$s" = sass ] && continue; [ -f "$STATE/$s.done" ] && continue; [ -x "$script" ] || continue
  if [ -n "$DRYRUN" ]; then echo "[$s] would build-check"; BUILT[$s]=1; continue; fi
  if BUILD_ONLY=1 timeout 1200 "$script" "$HERE/results-cudaopt/$s-build-c$JOB" > /dev/null 2>&1; then echo "[$s] build ok"; BUILT[$s]=1; else echo "[$s] BUILD FAILED, see results-cudaopt/$s-build-c$JOB/log.txt"; echo $(( $(cat "$STATE/$s.fail" 2>/dev/null || echo 0) + 1 )) > "$STATE/$s.fail"; fi
done
for s in $STAGES; do
  script="$HERE/scripts/cudaopt/${s}_run.sh"; [ "$s" = probe ] && script="$HERE/scripts/cudaopt/libs_probe.sh"
  [ -f "$STATE/$s.done" ] && { echo "[$s] done earlier"; continue; }
  [ -x "$script" ] || { echo "[$s] not written yet, skipped"; continue; }
  [ "$s" != probe ] && [ "$s" != prof ] && [ "$s" != sass ] && [ -z "${BUILT[$s]}" ] && { echo "[$s] build failed in phase 1, skipped"; continue; }
  f=$(cat "$STATE/$s.fail" 2>/dev/null || echo 0); [ "$f" -ge 3 ] && { echo "[$s] failed $f times, skipped (delete $STATE/$s.fail to retry)"; continue; }
  n=$(need $s); r=$(left_min); [ "$r" -lt "$n" ] && { echo "[$s] needs $n min, $r min left: leaving it to the next job"; continue; }
  [ -n "$DRYRUN" ] && { echo "[$s] would run (needs $n min)"; continue; }
  echo "[$s] start $(date)"; timeout $(( n * 60 )) "$script" "$HERE/results-cudaopt/$s-c$JOB"; ec=$?
  if [ $ec -eq 75 ]; then echo "[$s] partial (work left), will continue in the next job"
  elif [ $ec -eq 0 ]; then touch "$STATE/$s.done"; echo "[$s] finished ok $(date)"; else echo $(( f + 1 )) > "$STATE/$s.fail"; echo "[$s] FAILED exit $ec (failure $(( f + 1 )))"; fi
done
# keep work in the queue: resubmit while a stage is ready, not done, and not failed three times (a failed build counts as a failure, so this ends)
left=0; for s in $STAGES; do script="$HERE/scripts/cudaopt/${s}_run.sh"; [ "$s" = probe ] && script="$HERE/scripts/cudaopt/libs_probe.sh"
  [ -f "$STATE/$s.done" ] && continue; [ -x "$script" ] || continue; [ "$(cat "$STATE/$s.fail" 2>/dev/null || echo 0)" -ge 3 ] && continue; left=$((left+1)); done
echo "stages still to do: $left"
if [ "$left" -gt 0 ] && [ -n "$SLURM_JOB_ID" ] && [ -z "$NO_RESUBMIT" ] && [ "$(squeue -u "$USER" -h -n odwarfs-cudaopt-campaign | wc -l)" -le 1 ]; then echo "resubmitted as job $(sbatch --parsable --job-name=odwarfs-cudaopt-campaign "$HERE/scripts/slurm/cudaopt_campaign.sbatch")"; fi
echo "campaign job $JOB ends $(date)"
