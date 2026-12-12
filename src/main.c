#include "z2/z2_scalar.h"
#include "z2/z2_packed.h"
#include "../configs/gates.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_sec(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

int main(int argc, char **argv) {
    const char *group = "z2";
    const char *backend = "packed";
    double beta = 0.44;
    int Lt = 8, Lx = 8, Ly = 8, Lz = 8;
    uint64_t seed = 42;
    uint64_t therm = 200;
    uint64_t sweeps = 100;

    for (int i = 1; i + 1 < argc; i += 2) {
        if (strcmp(argv[i], "--group") == 0) group = argv[i + 1];
        else if (strcmp(argv[i], "--backend") == 0) backend = argv[i + 1];
        else if (strcmp(argv[i], "--beta") == 0) beta = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--shape") == 0) {
            if (sscanf(argv[i + 1], "%dx%dx%dx%d", &Lt, &Lx, &Ly, &Lz) != 4) {
                fprintf(stderr, "Invalid --shape, expected LtxLxxLyxLz\n");
                return 2;
            }
        }
        else if (strcmp(argv[i], "--seed") == 0) seed = strtoull(argv[i + 1], NULL, 10);
        else if (strcmp(argv[i], "--therm") == 0) therm = strtoull(argv[i + 1], NULL, 10);
        else if (strcmp(argv[i], "--sweeps") == 0) sweeps = strtoull(argv[i + 1], NULL, 10);
    }

    if (strcmp(group, "z2") != 0) {
        fprintf(stderr, "Only --group z2 is enabled in Phase 1.\n");
        return 2;
    }

    uint64_t thresh[7];
    z2_precompute_thresholds(beta, thresh);
    double t0 = now_sec();
    double mean_p = 0.0;
    double sum_p = 0.0;
    uint64_t meas_cnt = 0;
    const char *isa = "scalar";

    if (strcmp(backend, "scalar") == 0) {
        Z2ScalarField f;
        if (!z2_scalar_init(&f, Lt, Lx, Ly, Lz, 1)) return 1;
        for (uint64_t sw = 0; sw < therm + sweeps; ++sw) {
            z2_scalar_sweep(&f, seed, sw, thresh);
            if (sw >= therm) { sum_p += z2_scalar_mean_plaquette(&f); meas_cnt++; }
        }
        mean_p = z2_scalar_mean_plaquette(&f);
        z2_scalar_free(&f);
    } else {
        bool force_scalar = (strcmp(backend, "packed_scalar") == 0);
        Z2PackedField f;
        if (!z2_packed_init(&f, Lt, Lx, Ly, Lz, 1, force_scalar)) return 1;
        isa = (f.popcnt_mode == Z2_POPCNT_AVX512) ? "avx512vpopcntdq" : "packed_scalar";
        for (uint64_t sw = 0; sw < therm + sweeps; ++sw) {
            z2_packed_sweep(&f, seed, sw, thresh);
            if (sw >= therm) { sum_p += z2_packed_mean_plaquette(&f); meas_cnt++; }
        }
        mean_p = z2_packed_mean_plaquette(&f);
        z2_packed_free(&f);
    }

    double avg_p = meas_cnt > 0 ? sum_p / (double)meas_cnt : mean_p;
    double elapsed = now_sec() - t0;
    printf("group=%s backend=%s isa=%s shape=%dx%dx%dx%d beta=%.6f therm=%llu meas=%llu avg_plaq=%.8f final_plaq=%.8f wall_sec=%.4f\n",
           group, backend, isa, Lt, Lx, Ly, Lz, beta, (unsigned long long)therm, (unsigned long long)meas_cnt, avg_p, mean_p, elapsed);
    return 0;
}
