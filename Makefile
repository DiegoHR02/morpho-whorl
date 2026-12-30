# ==============================================================================
# Makefile for morpho_whorl (Fortran 2023 + OpenMP on WSL2 / gfortran-16)
# ==============================================================================

FC       := gfortran-16
BUILD    := build
BIN      := bin

# Strict Fortran 2023 debug/verification flags
FFLAGS_DEBUG := -std=f2023 -Wall -Wextra -Wpedantic -Wimplicit-interface \
                -Wimplicit-procedure -Wconversion-extra -Wunused-parameter \
                -fcheck=all -finit-real=snan -ffpe-trap=invalid,zero,overflow \
                -fbacktrace -g -O0 -fopenmp

# Production / OpenMP sweep flags (Intel Core Ultra 7 155H)
FFLAGS_OPT   := -std=f2023 -O3 -march=native -fopenmp -Wall -Wextra

MODE ?= opt
ifeq ($(MODE),debug)
  FFLAGS := $(FFLAGS_DEBUG)
else
  FFLAGS := $(FFLAGS_OPT)
endif

MODFLAGS := -J$(BUILD) -I$(BUILD)

# Core library objects (ordered by module dependencies)
CORE_OBJS := \
	$(BUILD)/mod_kinds.o \
	$(BUILD)/mod_liang_shell.o \
	$(BUILD)/mod_params.o \
	$(BUILD)/mod_potentials.o \
	$(BUILD)/mod_integrator.o \
	$(BUILD)/mod_diagnostics.o \
	$(BUILD)/mod_io.o

APP_BINS := \
	$(BIN)/run_single \
	$(BIN)/run_sweep \
	$(BIN)/run_mc_check \
	$(BIN)/run_sensitivity_suite \
	$(BIN)/run_semianalytical_b5 \
	$(BIN)/run_study1_kc_invariance \
	$(BIN)/run_mc_canalization \
	$(BIN)/run_mc_hires200

TEST_BINS := \
	$(BIN)/test_liang_shell \
	$(BIN)/test_contact_grad \
	$(BIN)/test_kitazawa_limit

.PHONY: all dirs apps tests test-debug test-opt clean

all: dirs $(CORE_OBJS) $(APP_BINS) $(TEST_BINS)

apps: dirs $(APP_BINS)

dirs:
	@mkdir -p $(BUILD) $(BIN) data configs

$(BUILD)/mod_kinds.o: src/mod_kinds.f90 | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) -c $< -o $@

$(BUILD)/mod_liang_shell.o: src/mod_liang_shell.f90 $(BUILD)/mod_kinds.o | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) -c $< -o $@

$(BUILD)/mod_params.o: src/mod_params.f90 $(BUILD)/mod_kinds.o $(BUILD)/mod_liang_shell.o | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) -c $< -o $@

$(BUILD)/mod_potentials.o: src/mod_potentials.f90 $(BUILD)/mod_kinds.o $(BUILD)/mod_liang_shell.o $(BUILD)/mod_params.o | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) -c $< -o $@

$(BUILD)/mod_integrator.o: src/mod_integrator.f90 $(BUILD)/mod_kinds.o $(BUILD)/mod_liang_shell.o $(BUILD)/mod_params.o $(BUILD)/mod_potentials.o | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) -c $< -o $@

$(BUILD)/mod_diagnostics.o: src/mod_diagnostics.f90 $(BUILD)/mod_kinds.o $(BUILD)/mod_params.o $(BUILD)/mod_integrator.o | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) -c $< -o $@

$(BUILD)/mod_io.o: src/mod_io.f90 $(BUILD)/mod_kinds.o $(BUILD)/mod_liang_shell.o $(BUILD)/mod_params.o $(BUILD)/mod_potentials.o $(BUILD)/mod_integrator.o $(BUILD)/mod_diagnostics.o | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) -c $< -o $@

$(BIN)/run_single: app/run_single.f90 $(CORE_OBJS) | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/run_sweep: app/run_sweep.f90 $(CORE_OBJS) | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/run_mc_check: app/run_mc_check.f90 $(CORE_OBJS) | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/run_sensitivity_suite: app/run_sensitivity_suite.f90 $(CORE_OBJS) | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/run_semianalytical_b5: app/run_semianalytical_b5.f90 $(CORE_OBJS) | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/run_study1_kc_invariance: app/run_study1_kc_invariance.f90 $(CORE_OBJS) | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/run_mc_canalization: app/run_mc_canalization.f90 $(CORE_OBJS) | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/run_mc_hires200: app/run_mc_hires200.f90 $(CORE_OBJS) | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/test_liang_shell: test/test_liang_shell.f90 $(BUILD)/mod_kinds.o $(BUILD)/mod_liang_shell.o | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/test_contact_grad: test/test_contact_grad.f90 $(BUILD)/mod_kinds.o $(BUILD)/mod_liang_shell.o $(BUILD)/mod_params.o $(BUILD)/mod_potentials.o | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

$(BIN)/test_kitazawa_limit: test/test_kitazawa_limit.f90 $(BUILD)/mod_kinds.o $(BUILD)/mod_liang_shell.o $(BUILD)/mod_params.o $(BUILD)/mod_potentials.o $(BUILD)/mod_integrator.o $(BUILD)/mod_diagnostics.o | dirs
	$(FC) $(FFLAGS) $(MODFLAGS) $^ -o $@

tests: $(TEST_BINS)
	@for t in $(TEST_BINS); do \
		echo ">>> Running $$t"; \
		$$t || exit 1; \
	done

test-debug:
	@$(MAKE) clean
	@$(MAKE) MODE=debug tests

test-opt:
	@$(MAKE) clean
	@$(MAKE) MODE=opt tests

clean:
	@rm -rf $(BUILD) $(BIN)
