CC ?= gcc
CFLAGS ?= -std=c17 -O3 -Wall -Wextra -Werror -fopenmp
LDFLAGS ?= -lm -fopenmp

SRCS_Z2 = src/z2/z2_scalar.c src/z2/z2_packed.c
SRCS_SU2 = src/su2/su2_quat.c
SRCS_SU2_MEAS = src/su2/su2_quat.c src/su2/su2_measure.c

.PHONY: all cuda test bench lean clean

all: configs/gates.h build/lattice-bench build/test_gate01 build/z2_scan build/z2_branch build/z2_muca build/su2_gate03 build/su2_run build/su2_chi4_run build/su2_poly_chi4_run build/test_chi4_gauge

configs/gates.h: configs/gates.json
	python3 -c 'import json; d=json.load(open("configs/gates.json")); g1=d["gate01"]; g2=d["gate02"]; open("configs/gates.h","w").write("#ifndef GATES_H\n#define GATES_H\n#define GATE01_MIN_UPDATES %dULL\n#define GATE01_MIN_SHAPES %d\n#define GATE01_DB_BETA0 %.17g\n#define GATE01_DB_BETA1 %.17g\n#define GATE01_DB_BETA2 %.17g\n#define GATE01_DB_TOL %.17g\n#define GATE01_EMP_MAX_Z %.17g\n#define GATE01_MAX_DISAGREEMENTS %dULL\n#define GATE01_REQUIRE_AVX512 %d\n#define GATE02_BETA_C_INF_TARGET %.17g\n#define GATE02_BETA_C_INF_TOL %.17g\n#define GATE02_MIN_ROUND_TRIPS %d\n#define GATE02_MIN_SWAP_ACC %.17g\n#define GATE02_MAX_SWAP_ACC %.17g\n#define GATE02_JUMP_RATIO %.17g\n#define GATE02_BRANCH_BETA_MIN %.17g\n#define GATE02_BRANCH_BETA_MAX %.17g\n#define GATE02_BRANCH_STEP %.17g\n#define GATE02_BRANCH_MIN_SWEEPS %d\n#define GATE02_BRANCH_CROSS_LOW %.17g\n#define GATE02_BRANCH_CROSS_HIGH %.17g\n#define GATE02_BRANCH_REQ_ZERO_CROSS %d\n#define GATE02_PASS_SWEEPS %d\n#define GATE02_WALKERS_PER_PASS %d\n#define GATE02_MIN_BIAS_PASSES %d\n#define GATE02_MAX_BIAS_PASSES %d\n#define GATE02_BIAS_CONV_REL %.17g\n#define GATE02_PROD_SWEEPS %d\n#define GATE02_PROD_WALKERS %d\n#define GATE02_PROD_DISCARD %d\n#endif\n" % (g1["min_proposed_updates"], g1["min_shapes"], g1["detailed_balance_betas"][0], g1["detailed_balance_betas"][1], g1["detailed_balance_betas"][2], g1["detailed_balance_abs_tol"], g1["empirical_max_z"], g1["max_disagreements"], int(g1.get("require_avx512", True)), g2["beta_c_inf_target"], g2["beta_c_inf_tol"], g2["min_round_trips"], g2["min_swap_accept_rate"], g2["max_swap_accept_rate"], g2["jump_monotonicity_ratio"], g2["branch_beta_min"], g2["branch_beta_max"], g2["branch_ladder_step"], g2["branch_min_sweeps"], g2["branch_cross_low"], g2["branch_cross_high"], int(g2["branch_require_zero_crossings"]), g2["pass_sweeps"], g2["walkers_per_pass"], g2["min_bias_passes"], g2["max_bias_passes"], g2["bias_convergence_rel"], g2["production_sweeps"], g2["production_walkers"], g2["production_discard"]))'

build/lattice-bench: src/main.c $(SRCS_Z2) configs/gates.h
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ src/main.c $(SRCS_Z2) $(LDFLAGS)

build/z2_scan: src/z2/z2_scan.c $(SRCS_Z2) configs/gates.h
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ src/z2/z2_scan.c $(SRCS_Z2) $(LDFLAGS)

build/z2_branch: src/z2/z2_branch.c $(SRCS_Z2) configs/gates.h
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ src/z2/z2_branch.c $(SRCS_Z2) $(LDFLAGS)

build/z2_muca: src/z2/z2_muca.c $(SRCS_Z2) configs/gates.h
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ src/z2/z2_muca.c $(SRCS_Z2) $(LDFLAGS)

build/test_gate01: tests/test_gate01.c $(SRCS_Z2) configs/gates.h
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ tests/test_gate01.c $(SRCS_Z2) $(LDFLAGS)

build/su2_gate03: src/su2/su2_gate03.c $(SRCS_SU2) src/su2/su2_quat.h
	@mkdir -p build
	$(CC) $(CFLAGS) -march=native -o $@ src/su2/su2_gate03.c $(SRCS_SU2) $(LDFLAGS)

GIT_HEAD := $(shell git rev-parse HEAD 2>/dev/null || echo unestablished)
GIT_DIRTY := $(shell git status --porcelain 2>/dev/null | grep -q . && echo true || echo false)
PROV_FLAGS := -D_POSIX_C_SOURCE=200809L -DSU2_GIT_HEAD='"$(GIT_HEAD)"' -DSU2_GIT_DIRTY='"$(GIT_DIRTY)"'

NVCC ?= /opt/cuda/bin/nvcc
CUDA_ARCH ?= sm_120

cuda: build/su2_cuda_run

build/su2_cuda_run: src/su2/su2_cuda_run.cu src/su2/su2_provenance.h
	@mkdir -p build
	$(NVCC) -O3 -arch=$(CUDA_ARCH) $(PROV_FLAGS) -DSU2_BACKEND='"cuda"' -o $@ src/su2/su2_cuda_run.cu

build/su2_run: src/su2/su2_run.c $(SRCS_SU2_MEAS) src/su2/su2_quat.h src/su2/su2_measure.h src/su2/su2_provenance.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(PROV_FLAGS) -march=native -o $@ src/su2/su2_run.c $(SRCS_SU2_MEAS) $(LDFLAGS)

build/su2_chi4_run: src/su2/su2_chi4_run.c src/su2/su2_chi4.c src/su2/su2_chi4.h src/su2/su2_provenance.h $(SRCS_SU2)
	@mkdir -p build
	$(CC) $(CFLAGS) $(PROV_FLAGS) -march=native -o $@ src/su2/su2_chi4_run.c src/su2/su2_chi4.c $(SRCS_SU2) $(LDFLAGS)

build/su2_poly_chi4_run: src/su2/su2_poly_chi4_run.c src/su2/su2_chi4.c src/su2/su2_chi4.h src/su2/su2_provenance.h $(SRCS_SU2)
	@mkdir -p build
	$(CC) $(CFLAGS) $(PROV_FLAGS) -march=native -o $@ src/su2/su2_poly_chi4_run.c src/su2/su2_chi4.c $(SRCS_SU2) $(LDFLAGS)

build/test_chi4_gauge: tests/test_chi4_gauge.c src/su2/su2_chi4.c src/su2/su2_chi4.h $(SRCS_SU2)
	@mkdir -p build
	$(CC) $(CFLAGS) -march=native -o $@ tests/test_chi4_gauge.c src/su2/su2_chi4.c $(SRCS_SU2) $(LDFLAGS)

test: build/test_gate01 build/test_chi4_gauge
	@mkdir -p runs
	./build/test_gate01
	./build/test_chi4_gauge
	python3 tests/test_gate02_controls.py
	python3 tests/test_su2_prereg_lock.py

test-lean: lean

test-all: test test-lean

bench: build/lattice-bench
	./build/lattice-bench --group z2 --backend packed --beta 0.44 --shape 8x8x8x8 --seed 42 --sweeps 100

lean:
	cd lean && lake build

clean:
	rm -rf build
