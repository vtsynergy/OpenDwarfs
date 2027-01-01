# HIP build (generated from the CUDA tree by scripts/hip_port.sh) for combinational-logic/crc.  Usage: make [HIP_BACKEND=nvidia|cpu] [RUN_ARGS=...] {build|run}   (see ../../common.mk)
NAME    := crc
SRCS    := src/crc_algo.hip.cpp src-common/crc_formats.c ../../include/common_args.c
EXTRA_CPPFLAGS := -I$(CURDIR)/inc
EXTRA_HIPFLAGS := -I$(CURDIR)/src

# [VAR-CRC-LUT] table placement. Default: global memory, the placement every programming model can express (common design).
# CRC_LUT=constant keeps the original constant-memory placement, built into its own directory.
CRC_LUT ?= global
ifeq ($(CRC_LUT),global)
EXTRA_CPPFLAGS += -DCRC_LUT_GLOBAL
else ifeq ($(CRC_LUT),constant)
BUILD_DIR ?= build-lutconstant
else
$(error CRC_LUT must be constant or global)
endif

include ../../common.mk

# Input generator (same program and options as the OpenCL tree)
$(BUILD_DIR)/createcrc: src-test/createcrc.c src-common/crc_formats.c ../../include/common_args.c
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS_ALL) $(CPPFLAGS_ALL) $^ -o $@ -lm
build: $(BUILD_DIR)/createcrc
