# CUDA build for dense-linear-algebra/kmeans.  Usage: make [CUDACC=...] [RUN_ARGS=...] {build|run}   (see ../../common.mk)
NAME    := kmeans
SRCS    := kmeans.c cluster.c getopt.c kmeans_clustering.c kmeans_cuda.cu rmse.c
# [OPT-1/2] cuBLAS (and Thrust, which ships with the CUDA toolkit)
EXTRA_CUDAFLAGS = $(MATH_INC)
EXTRA_LDLIBS = $(MATH_LIB) -lcublas

include ../../common.mk
