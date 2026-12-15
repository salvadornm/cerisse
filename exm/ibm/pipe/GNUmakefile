DIM = 3
COMP = gnu
CXXSTD = c++20
PRECISION = DOUBLE
USE_MPI = TRUE
USE_CUDA = FALSE
USE_OMP = FALSE
USE_GPIBM = TRUE
AMREX_NO_PROBINIT = TRUE
AMR_SOLVER = $(abspath ../../../)
AMREX_HOME = $(AMR_SOLVER)/lib/amrex
# Separate objects so switching schemes never reuses a stale prob.h build.
SCHEME ?= skew
ifeq ($(SCHEME),weno5)
  DEFINES += -DPIPE_WENO5
  EBASE = pipe-weno5
  TMP_BUILD_DIR = tmp_build_dir/weno5
else ifneq ($(SCHEME),skew)
  $(error Choose SCHEME=skew or SCHEME=weno5)
endif
CEXE_headers += prob.h
include $(AMR_SOLVER)/src/Make.CNS
