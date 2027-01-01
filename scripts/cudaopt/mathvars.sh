# Sourced by the stage scripts: finds the CUDA math libraries of the node's NVHPC installation and sets MATHV (make variables for the include and library paths).
# Per-application Makefiles name the libraries they need in EXTRA_LDLIBS (-lcublas, -lcufft, -lcusparse -lnvJitLink, ...).
INCS=(); LIBS=()
for h in cublas_v2.h cufft.h cusparse.h cusolverDn.h; do d=$(find "$NVHPC_ROOT" -name "$h" 2>/dev/null | head -1); [ -n "$d" ] && INCS+=("-I$(dirname "$d")"); done
for l in libcublas.so libcufft.so libcusparse.so libcusolver.so libnvJitLink.so; do d=$(find "$NVHPC_ROOT" -name "$l" 2>/dev/null | head -1); [ -n "$d" ] && LIBS+=("-L$(dirname "$d") -Xlinker -rpath -Xlinker $(dirname "$d")"); done
MATHV=(MATH_INC="$(printf '%s\n' "${INCS[@]}" | sort -u | tr '\n' ' ')" MATH_LIB="$(printf '%s\n' "${LIBS[@]}" | sort -u | tr '\n' ' ')")
echo "math include dirs: ${MATHV[0]#MATH_INC=}"; echo "math library dirs: ${MATHV[1]#MATH_LIB=}"
# the loader needs libnvJitLink.so.12 (libcusparse, libcusolver depend on it); the NVHPC tree may keep it outside the directories searched at link time
NJ=$(find "$NVHPC_ROOT" -name 'libnvJitLink.so.12*' ! -path '*/stubs/*' 2>/dev/null | head -1)
[ -z "$NJ" ] && NJ=$(find /opt /usr/lib /usr/local "$HOME/.local" -name 'libnvJitLink.so.12*' ! -path '*/stubs/*' 2>/dev/null | head -1)
if [ -n "$NJ" ]; then export LD_LIBRARY_PATH="$(dirname "$NJ"):$LD_LIBRARY_PATH"; fi
echo "libnvJitLink runtime library: ${NJ:-NOT FOUND}"; find "$NVHPC_ROOT" -name 'libnvJitLink*' 2>/dev/null | head -6
