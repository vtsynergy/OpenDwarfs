# Sourced by scripts/hip_campaign.sh and scripts/perf_final.sh. The campaign decides inside a job how HIP is built (which driver, which
# HIP headers, which -x flag) and records that as make-variable files in $HIP_STATE; every later stage reads them back through hip_args.
#   hip_args <app> <nvidia|cpu>   fills the array HIPENV with KEY=VALUE words:   env "${HIPENV[@]}" make -C hip/<dir> ... HIP_BACKEND=<b>
: "${HIP_STATE:=${HERE:?}/omp/results/hip-campaign/state}"
hip_args() {
  HIPENV=(); local f
  if [ "$2" = cpu ]; then f="$HIP_STATE/cpu.args"; else f="$HIP_STATE/build.$1.nvidia.args"; [ -s "$f" ] || f="$HIP_STATE/route.args"; fi
  [ -s "$f" ] && mapfile -t HIPENV < "$f"
  return 0
}
hip_gpu_ready() { [ -s "$HIP_STATE/route.args" ] && [ ! -e "$HIP_STATE/route.none" ]; }
hip_cpu_ready() { [ -e "$HIP_STATE/hipcpu.ready" ]; }
