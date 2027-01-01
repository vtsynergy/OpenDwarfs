# HIP translation

Generated from `../cuda` by `scripts/hip_port.sh` (hipify-perl, mechanical renames of the suite's helpers, patches in `patches/`).
Do not edit generated sources; put a fix in `patches/<app>.patch` so that the tree can be regenerated.

Two toolchains build the same sources (`make HIP_BACKEND=nvidia|cpu`, see `common.mk`):
* `nvidia`: HIP on an NVIDIA GPU. `hipcc` with `HIP_PLATFORM=nvidia` calls the NVHPC `nvcc` (CUDA 12.9), so the generated device code comes from nvcc.
  `HIP_DRIVER=nvcc` calls nvcc directly with the HIP headers, for hosts without hipcc.
* `cpu`: HIP-CPU, a header-only HIP runtime for x86 (experimental). g++ with C++17, TBB, `-march=native`.

Run only through Slurm on hudson. Everything is one resumable campaign: `scripts/slurm/hip_campaign_submit.sh [CHUNKS] [--hold-timed]`
(see the header of `scripts/hip_campaign.sh` for the stages; status in `omp/results/hip-campaign/REPORT.md`). `scripts/slurm/hip_probe.sbatch` and
`hip_port.sbatch` are the manual single-step versions. The study design is Addendum 21 of
`omp/results/PROTOCOL-final.md`.
