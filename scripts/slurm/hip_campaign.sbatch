#!/bin/bash
# One 4-hour chunk of the HIP campaign (scripts/hip_campaign.sh). Resumable: a finished stage or application is never repeated.
# Do not submit this file directly; use scripts/slurm/hip_campaign_submit.sh, which queues several chunks that each wait for the previous one.
#SBATCH --job-name=odwarfs-hip
#SBATCH --partition=hudson
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --gres=gpu:2
#SBATCH --mem=0
#SBATCH --time=04:00:00
#SBATCH --output=/home/nabayanc/SOURCES/OpenDwarfs2.0/omp/results/hip-campaign/slurm-%j.out
REPO=${REPO:-/home/nabayanc/SOURCES/OpenDwarfs2.0}
cd "$REPO" || exit 1
CAMP=$REPO/omp/results/hip-campaign; ST=$CAMP/state
if [ -e "$ST/ALL_DONE" ]; then echo "campaign already complete"; exit 0; fi
END=$(date -d "$(scontrol show job "$SLURM_JOB_ID" | grep -o 'EndTime=[^ ]*' | cut -d= -f2)" +%s)
echo "chunk $SLURM_JOB_ID on $(hostname) $(date); ends $(date -d @$END +%T)"
scripts/hip_campaign.sh --end-epoch "$END" --reserve "${RESERVE:-900}"
rc=$?
echo "campaign exit $rc at $(date)"
# finished (or stopped for good): release the chunks that are still queued behind this one
if [ $rc -ne 75 ] && [ -s "$ST/chain.jobs" ]; then for j in $(cat "$ST/chain.jobs"); do [ "$j" != "$SLURM_JOB_ID" ] && scancel "$j" 2>/dev/null; done; fi
exit 0
