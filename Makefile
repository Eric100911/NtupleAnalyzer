# The Python interface resolves the versioned configuration and delegates to Make.
# Usage: source the LCG setup, then make CONFIG=configs/analysis/jjp.yaml plots
CONFIG ?= configs/analysis/jjp.yaml
PYTHON ?= python3
JOBS ?= 1
export NTUPLE_CONFIG := $(CONFIG)
export NTUPLE_JOBS := $(JOBS)
ANALYSIS_TARGETS := merge splot kinematics systematics maps
MASS_LIFETIME_TARGETS := mass-binned lifetime-fit joint-fit mass-lifetime-plots mass-lifetime
.PHONY: $(MASS_LIFETIME_TARGETS) $(ANALYSIS_TARGETS) plan training validation plots acceptance efficiency correction
TARGET ?= validation
export NTUPLE_TARGET := $(TARGET)
plan:
	$(PYTHON) -m ntuple_analyzer --config "$$NTUPLE_CONFIG" plan --target "$$NTUPLE_TARGET"
training validation plots acceptance efficiency correction $(MASS_LIFETIME_TARGETS) $(ANALYSIS_TARGETS):
	$(PYTHON) -m ntuple_analyzer --config "$$NTUPLE_CONFIG" run --target $@ --jobs "$$NTUPLE_JOBS"
