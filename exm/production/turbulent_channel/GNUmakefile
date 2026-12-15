DIM = 3
COMP = gnu
CXXSTD = c++20
PRECISION = DOUBLE
USE_MPI = TRUE
USE_CUDA = TRUE
CUDA_ARCH = 80  # A100
USE_OMP = FALSE
USE_GPIBM = FALSE
AMREX_NO_PROBINIT = TRUE

# Point AMR_SOLVER at a full Cerisse checkout when using this example externally.
AMR_SOLVER ?= $(abspath ../../../)
AMREX_HOME ?= $(AMR_SOLVER)/lib/amrex

SCHEME ?= weno5
SGS ?= none
MACH ?= supersonic
scheme_weno5 = 1
scheme_teno5 = 2
scheme_keep6 = 3
sgs_none = 0
sgs_wale = 1
mach_supersonic = 0
mach_subsonic = 1

ifeq ($(and $(scheme_$(SCHEME)),$(sgs_$(SGS)),$(mach_$(MACH))),)
  $(error Choose SCHEME=weno5/teno5/keep6, SGS=none/wale, MACH=supersonic/subsonic)
endif
EBASE = channel-$(SCHEME)-$(SGS)-$(MACH)
TMP_BUILD_DIR = tmp_build_dir/$(SCHEME)-$(SGS)-$(MACH)
DEFINES += -DCHANNEL_SCHEME=$(scheme_$(SCHEME)) -DCHANNEL_WALE=$(sgs_$(SGS)) -DCHANNEL_SUBSONIC=$(mach_$(MACH))

include ./Make.package
include $(AMR_SOLVER)/src/Make.CNS
