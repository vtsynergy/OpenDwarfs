#!/usr/bin/env python3
"""Minimal CUDA -> HIP source converter, used only when hipify-perl is unavailable or leaves CUDA constructs behind.
It covers what the suite's CUDA tree uses: the CUDA runtime calls and types listed in RENAME, the CUDA headers, and <<<...>>> launches.
Anything else is left unchanged (the build then fails and the failure is reported, not guessed around).
   python3 -I cuda2hip_fallback.py IN > OUT                  (exit 0; prints a one-line summary of what it changed to stderr)
   python3 -I cuda2hip_fallback.py --launches-only IN > OUT  (only the <<<...>>> launches; for output of hipify-perl, which keeps that syntax)"""
import re, sys

RENAME = {  # CUDA runtime name -> HIP name (hip/nvidia_detail maps these back to CUDA on NVIDIA GPUs)
    "cudaMalloc": "hipMalloc", "cudaFree": "hipFree", "cudaMemcpy": "hipMemcpy", "cudaMemcpyAsync": "hipMemcpyAsync", "cudaMemset": "hipMemset",
    "cudaMemcpyHostToDevice": "hipMemcpyHostToDevice", "cudaMemcpyDeviceToHost": "hipMemcpyDeviceToHost",
    "cudaMemcpyDeviceToDevice": "hipMemcpyDeviceToDevice", "cudaMemcpyHostToHost": "hipMemcpyHostToHost", "cudaMemcpyDefault": "hipMemcpyDefault",
    "cudaMemcpyToSymbol": "hipMemcpyToSymbol", "cudaMemcpyFromSymbol": "hipMemcpyFromSymbol",
    "cudaMallocHost": "hipHostMalloc", "cudaFreeHost": "hipHostFree", "cudaDeviceSynchronize": "hipDeviceSynchronize",
    "cudaGetLastError": "hipGetLastError", "cudaGetErrorString": "hipGetErrorString", "cudaSuccess": "hipSuccess", "cudaError_t": "hipError_t",
    "cudaGetDeviceProperties": "hipGetDeviceProperties", "cudaDeviceProp": "hipDeviceProp_t", "cudaSetDevice": "hipSetDevice", "cudaGetDevice": "hipGetDevice",
    "cudaStream_t": "hipStream_t", "cudaStreamCreate": "hipStreamCreate", "cudaStreamSynchronize": "hipStreamSynchronize", "cudaStreamDestroy": "hipStreamDestroy",
    "cudaEvent_t": "hipEvent_t", "cudaEventCreate": "hipEventCreate", "cudaEventRecord": "hipEventRecord", "cudaEventSynchronize": "hipEventSynchronize",
    "cudaEventElapsedTime": "hipEventElapsedTime", "cudaEventDestroy": "hipEventDestroy", "cudaMemGetInfo": "hipMemGetInfo", "cudaDeviceReset": "hipDeviceReset",
}
HEADERS = {"cuda_runtime.h": "hip/hip_runtime.h", "cuda_runtime_api.h": "hip/hip_runtime_api.h", "cuda.h": "hip/hip_runtime.h"}

def split_top(s):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch in "([{": depth += 1
        elif ch in ")]}": depth -= 1
        if ch == "," and depth == 0: out.append(cur.strip()); cur = ""
        else: cur += ch
    if cur.strip(): out.append(cur.strip())
    return out

def match_paren(s, i):  # s[i] == '(' -> index of the matching ')'
    depth = 0
    for j in range(i, len(s)):
        if s[j] == "(": depth += 1
        elif s[j] == ")":
            depth -= 1
            if depth == 0: return j
    raise ValueError("unbalanced parentheses in a kernel launch")

def convert_launches(src):
    """Rewrite kernel<<<grid, block[, shmem[, stream]]>>>(args) as hipLaunchKernelGGL(kernel, dim3(grid), dim3(block), shmem, stream, args).
    A '<<<' that is inside a string literal or does not form a launch (identifier before it, '>>>' and '(' after it) is left alone."""
    n = 0; pos = 0
    while True:
        i = src.find("<<<", pos)
        if i < 0: return src, n
        if src[src.rfind("\n", 0, i) + 1:i].count('"') % 2 == 1: pos = i + 3; continue      # inside a string literal
        m = re.search(r"([A-Za-z_][\w:]*(?:<[^<>;]*>)?)\s*$", src[:i])
        k = src.find(">>>", i); p = src.find("(", k) if k >= 0 else -1
        if not m or k < 0 or p < 0 or src[k + 3:p].strip(): pos = i + 3; continue
        cfg = split_top(src[i + 3:k])
        if len(cfg) < 2: pos = i + 3; continue
        name = m.group(1); q = match_paren(src, p); args = src[p + 1:q].strip()
        grid, block = cfg[0], cfg[1]; shmem = cfg[2] if len(cfg) > 2 else "0"; stream = cfg[3] if len(cfg) > 3 else "0"
        call = f"hipLaunchKernelGGL({name}, dim3({grid}), dim3({block}), {shmem}, {stream}" + (f", {args}" if args else "") + ")"
        src = src[:m.start(1)] + call + src[q + 1:]; n += 1; pos = m.start(1) + len(call)

def convert(src):
    changed = 0
    def ren(mo):
        nonlocal changed; changed += 1; return RENAME[mo.group(0)]
    src = re.sub(r"\bcuda\w+\b", lambda mo: ren(mo) if mo.group(0) in RENAME else mo.group(0), src)
    for old, new in HEADERS.items():
        src, c = re.subn(r"#\s*include\s*[<\"]" + re.escape(old) + r"[>\"]", f"#include <{new}>", src); changed += c
    src, nl = convert_launches(src)
    if "hipLaunchKernelGGL" in src and "hip_runtime.h" not in src and "dwarf_cuda.h" not in src and "dwarf_hip.h" not in src:
        src = "#include <hip/hip_runtime.h>\n" + src
    return src, changed, nl

if __name__ == "__main__":
    launches_only = "--launches-only" in sys.argv; path = [a for a in sys.argv[1:] if not a.startswith("--")][0]
    text = open(path, errors="surrogateescape").read()
    if launches_only: out, nl = convert_launches(text); c = 0
    else: out, c, nl = convert(text)
    sys.stdout.reconfigure(errors="surrogateescape")
    left = sorted(set(re.findall(r"\bcuda[A-Z]\w*", out)))
    sys.stdout.write(out)
    print(f"fallback: {c} renames, {nl} launches; unconverted: {left if left else 'none'}", file=sys.stderr)
