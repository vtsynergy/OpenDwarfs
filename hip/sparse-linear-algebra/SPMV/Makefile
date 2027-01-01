# HIP build (generated from the CUDA tree by scripts/hip_port.sh) for sparse-linear-algebra/SPMV.  Usage: make [HIP_BACKEND=nvidia|cpu] [RUN_ARGS=...] {build|run}   (see ../../common.mk)
NAME    := csr
SRCS    := src/csr.hip.cpp src-common/sparse_formats.c src-common/ziggurat.c src-common/common.c ../../include/common_args.c
EXTRA_CPPFLAGS := -I$(CURDIR)/inc
EXTRA_HIPFLAGS := -I$(CURDIR)/src

include ../../common.mk

# Input generator (same program and options as the OpenCL tree)
$(BUILD_DIR)/createcsr: src-test/createcsr.c src-common/sparse_formats.c src-common/ziggurat.c src-common/common.c ../../include/common_args.c
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS_ALL) $(CPPFLAGS_ALL) $^ -o $@ -lm
build: $(BUILD_DIR)/createcsr
