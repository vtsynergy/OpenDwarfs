# CUDA build for dense-linear-algebra/lud.  Usage: make [CUDACC=...] [RUN_ARGS=...] {build|run}   (see ../../common.mk)
NAME    := lud
SRCS    := lud.cu common.c
# [OPT-2] cuSOLVER (LU without pivoting) and cuBLAS (transposes); libcusparse needs libnvJitLink
EXTRA_CUDAFLAGS = $(MATH_INC)
EXTRA_LDLIBS = $(MATH_LIB) -lcusolver -lcublas -lcusparse -lnvJitLink

include ../../common.mk
