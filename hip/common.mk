# =============================================================================
# Shared rules for every HIP benchmark Makefile (counterpart of ../cuda/common.mk). The HIP tree is GENERATED from ../cuda by
# scripts/hip_port.sh (hipify-perl, mechanical renames, patches in hip/patches); do not edit generated sources by hand.
#
# A benchmark Makefile sets (before `include`):
#   NAME      binary name                                      (required)
#   SRCS      sources relative to the bench dir: *.hip.cpp (HIP), .c (CC), other .cpp (CXX, host only)
#   EXTRA_CPPFLAGS / EXTRA_CXXFLAGS / EXTRA_HIPFLAGS / EXTRA_LDLIBS   optional
# Then:   make            build into $(BUILD_DIR)
#         make run        run with RUN_ARGS
#
# Toolchain knob:  HIP_BACKEND=nvidia | cpu
#   nvidia  HIP on an NVIDIA GPU. HIP_DRIVER=hipcc (default: hipcc with HIP_PLATFORM=nvidia, which calls nvcc of NVHPC_CUDA_ROOT)
#           or HIP_DRIVER=nvcc (nvcc called directly with the HIP headers of HIP_PATH; same compiler, no hipcc wrapper).
#   amd     HIP on an AMD GPU (hipcc, HIP_PLATFORM=amd); only used to compile-check the sources, not part of the study.
#   cpu     HIP-CPU: the HIP-CPU headers (HIPCPU_PREFIX) compiled by the host g++ (C++17, TBB), -march=native like the Clang CPU builds.
# =============================================================================
comma := ,
HIP_TREE    := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
HIP_BACKEND ?= nvidia
ifeq ($(HIP_BACKEND),nvidia)
BUILD_DIR   ?= build
else ifeq ($(HIP_BACKEND),cpu)
BUILD_DIR   ?= build-cpu
else ifeq ($(HIP_BACKEND),amd)
BUILD_DIR   ?= build-amd
else
$(error HIP_BACKEND must be nvidia, cpu or amd)
endif
CC          ?= gcc
CXX         ?= g++
OPT         ?= -O3
HIP_PATH    ?= /opt/rocm
HIPCC       ?= $(HIP_PATH)/bin/hipcc
HIP_DRIVER  ?= hipcc
HIPCPU_PREFIX ?= $(HOME)/.local/apps/hipcpu-$(shell uname -n | cut -d. -f1)
NVHPC_CUDA_ROOT ?= /opt/nvidia/hpc_sdk/Linux_x86_64/25.7/cuda/12.9
GPU_ARCH_SM ?= 90
GPU_INDEX   ?= 0
CUDA_ARCHFLAGS ?= -gencode arch=compute_$(GPU_ARCH_SM),code=sm_$(GPU_ARCH_SM)
# Floating point: the same options as the CUDA build, so that HIP and CUDA compile identical arithmetic (see ../cuda/NOTES.md).
FPFLAGS     ?= -prec-div=false -prec-sqrt=false
# Language selection for sources that do not end in .cu: empty for hipcc (it decides), "-x cu" when nvcc is called directly.
HIPXFLAG    ?=

ifeq ($(HIP_BACKEND),nvidia)
ifeq ($(HIP_DRIVER),hipcc)
HIPCXX      := env CUDA_PATH=$(NVHPC_CUDA_ROOT) HIP_PLATFORM=nvidia HIP_COMPILER=nvcc HIP_RUNTIME=cuda $(HIPCC) $(HIPXFLAG)
LINK        := env CUDA_PATH=$(NVHPC_CUDA_ROOT) HIP_PLATFORM=nvidia HIP_COMPILER=nvcc HIP_RUNTIME=cuda $(HIPCC) $(CUDA_ARCHFLAGS)
else
HIPCXX      := $(NVHPC_CUDA_ROOT)/bin/nvcc -x cu -D__HIP_PLATFORM_NVIDIA__ -I$(HIP_PATH)/include
LINK        := $(NVHPC_CUDA_ROOT)/bin/nvcc $(CUDA_ARCHFLAGS)
endif
HIPFLAGS_ALL := $(OPT) $(CUDA_ARCHFLAGS) -std=c++14 -w -Xcompiler -fpermissive $(FPFLAGS) $(EXTRA_HIPFLAGS) $(HIPFLAGS)
LDLIBS_ALL  := -lm -ldl $(EXTRA_LDLIBS)
DWARF_TOOLCHAIN_LABEL ?= hipcc-nvcc
DWARF_DEVICE_LABEL := gpu
else ifeq ($(HIP_BACKEND),amd)
# HIP on an AMD GPU (hipcc of the system ROCm). Not part of the study; used to compile the converted sources with a second HIP front end.
AMD_ARCH    ?= gfx90a
HIPCXX      := env HIP_PLATFORM=amd $(HIPCC)
HIPFLAGS_ALL := $(OPT) -std=c++14 -w --offload-arch=$(AMD_ARCH) $(EXTRA_HIPFLAGS) $(HIPFLAGS)
LINK        := env HIP_PLATFORM=amd $(HIPCC) --offload-arch=$(AMD_ARCH)
LDLIBS_ALL  := -lm -ldl $(EXTRA_LDLIBS)
DWARF_TOOLCHAIN_LABEL ?= hipcc-amd
DWARF_DEVICE_LABEL := gpu
else
HIPCXX      := $(CXX) -x c++
# TBB (needed by the C++17 parallel algorithms that HIP-CPU uses): TBB_INC / TBB_LIB for hosts where it is not a system package; rpath so the binary finds it
HIPFLAGS_ALL := $(OPT) -march=native -std=c++17 -w -fpermissive -I$(HIPCPU_PREFIX)/include $(if $(TBB_INC),-I$(TBB_INC)) -include $(HIP_TREE)/include/hipcpu_compat.h $(EXTRA_HIPFLAGS) $(HIPFLAGS)
LINK        := $(CXX)
LDLIBS_ALL  := $(if $(TBB_LIB),-L$(TBB_LIB) -Wl$(comma)-rpath$(comma)$(TBB_LIB)) -ltbb -lpthread -lm -ldl $(EXTRA_LDLIBS)
DWARF_TOOLCHAIN_LABEL ?= hipcpu
DWARF_DEVICE_LABEL := cpu
endif

CPPFLAGS_ALL := -I$(HIP_TREE)/include -I$(HIP_TREE)/../common $(EXTRA_CPPFLAGS)
WARN         ?= -w
CFLAGS_ALL   := $(OPT) $(WARN) -std=gnu89 -fcommon $(CFLAGS)
CXXFLAGS_ALL := $(OPT) $(WARN) -fpermissive -std=gnu++14 $(EXTRA_CXXFLAGS) $(CXXFLAGS)

OBJ  := $(BUILD_DIR)/obj
define objname
$(OBJ)/$(subst /,_,$(subst ..,UP,$(1))).o
endef
OBJS := $(foreach s,$(SRCS),$(call objname,$(s)))
BIN  := $(BUILD_DIR)/$(NAME)
HDRS := $(wildcard *.h *.hip.h inc/*.h src/*.hip.h $(HIP_TREE)/include/*.h $(HIP_TREE)/../common/*.h)

.PHONY: build run clean
build: $(BIN)

$(BIN): $(OBJS)
	@mkdir -p $(BUILD_DIR)
	$(LINK) $(OBJS) -o $@ $(LDLIBS_ALL)

define mkrule
$(call objname,$(1)): $(1) $$(HDRS) $$(wildcard $$(dir $(1))*.hip.h $$(dir $(1))*.h)
	@mkdir -p $(OBJ)
	$$(if $$(filter %.hip.cpp,$(1)),$$(HIPCXX) $$(HIPFLAGS_ALL),$$(if $$(filter %.c,$(1)),$$(CC) $$(CFLAGS_ALL),$$(CXX) $$(CXXFLAGS_ALL))) $$(CPPFLAGS_ALL) -c $(1) -o $$@
endef
$(foreach s,$(SRCS),$(eval $(call mkrule,$(s))))

ifeq ($(HIP_BACKEND),nvidia)
RUN_ENV = CUDA_VISIBLE_DEVICES=$(GPU_INDEX) DWARF_TOOLCHAIN=$(DWARF_TOOLCHAIN_LABEL) DWARF_DEVICE=$(DWARF_DEVICE_LABEL)
else
RUN_ENV = DWARF_TOOLCHAIN=$(DWARF_TOOLCHAIN_LABEL) DWARF_DEVICE=$(DWARF_DEVICE_LABEL)
endif
PLATFORM_ARGS ?= -p 0 -d 0 --
RUN_ARGS ?=
run: build
	cd $(BUILD_DIR) && env $(RUN_ENV) ./$(NAME) $(PLATFORM_ARGS) $(RUN_ARGS)

clean:
	@echo "To clean, delete the directory $(abspath $(BUILD_DIR)) by hand."
