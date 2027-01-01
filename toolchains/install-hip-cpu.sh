#!/bin/bash
# Installs HIP-CPU (header-only HIP runtime for x86, experimental) into $HIPCPU_PREFIX. Needs network access (run on a login node)
# and nothing else: no build step. The commit that was fetched is recorded in $HIPCPU_PREFIX/COMMIT so a run can state it.
#   toolchains/install-hip-cpu.sh            fetch the default branch
#   HIPCPU_REF=<tag-or-commit> toolchains/install-hip-cpu.sh
set -e
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
URL="${HIPCPU_URL:-https://github.com/ROCm/HIP-CPU.git}"
if [ -d "$HIPCPU_PREFIX/include/hip" ]; then echo "already installed: $HIPCPU_PREFIX ($(cat "$HIPCPU_PREFIX/COMMIT" 2>/dev/null))"; exit 0; fi
mkdir -p "$(dirname "$HIPCPU_PREFIX")"
git clone "$URL" "$HIPCPU_PREFIX"
[ -n "${HIPCPU_REF:-}" ] && git -C "$HIPCPU_PREFIX" checkout "$HIPCPU_REF"
git -C "$HIPCPU_PREFIX" rev-parse HEAD > "$HIPCPU_PREFIX/COMMIT"
echo "HIP-CPU at $(cat "$HIPCPU_PREFIX/COMMIT") in $HIPCPU_PREFIX"
echo "Build requirements: g++ with -std=c++17 and parallel STL (libtbb, headers tbb/tbb.h), pthreads."
