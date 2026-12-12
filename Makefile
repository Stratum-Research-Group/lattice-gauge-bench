CC ?= gcc
CFLAGS ?= -std=c17 -O3 -Wall -Wextra -Werror -fopenmp
LDFLAGS ?= -lm -fopenmp

SRCS_Z2 = src/z2/z2_scalar.c src/z2/z2_packed.c

.PHONY: all test bench clean

all: build/lattice-bench build/test_gate01 build/z2_scan

build/lattice-bench: src/main.c $(SRCS_Z2)
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

build/z2_scan: src/z2/z2_scan.c $(SRCS_Z2)
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

build/test_gate01: tests/test_gate01.c $(SRCS_Z2)
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

test: build/test_gate01
	@mkdir -p runs
	./build/test_gate01

bench: build/lattice-bench
	./build/lattice-bench --group z2 --backend packed --beta 0.44 --shape 8x8x8x8 --seed 42 --sweeps 100

clean:
	rm -rf build
