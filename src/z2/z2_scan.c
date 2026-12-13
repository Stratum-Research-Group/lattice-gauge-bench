#include "z2_packed.h"
#include "z2_scalar.h"
#include "../lattice/rng.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static double wall_sec(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

int main(int argc, char **argv) {
    int L = 8;
    int sweeps = 2000;
    int therm = 200;
    uint64_t seed = 1337;
    double single_beta = -1.0;
    const char *out_path = "runs/z2_L8_ts.csv";

    for (int i = 1; i + 1 < argc; i += 2) {
        if (strcmp(argv[i], "--L") == 0) L = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--sweeps") == 0) sweeps = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--therm") == 0) therm = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--seed") == 0) seed = strtoull(argv[i + 1], NULL, 10);
        else if (strcmp(argv[i], "--single-beta") == 0) single_beta = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--out") == 0) out_path = argv[i + 1];
    }

    /* Ultra-dense beta ladder around 0.4407 (step 3e-5) for L=12+ barrier crossing */
    const double betas[20] = {
        0.44040, 0.44043, 0.44046, 0.44049, 0.44052,
        0.44055, 0.44058, 0.44061, 0.44064, 0.44067,
        0.44070, 0.44073, 0.44076, 0.44079, 0.44082,
        0.44085, 0.44088, 0.44091, 0.44094, 0.44097
    };
    const int n_rep = 20;

    Z2PackedField reps[20];
    uint64_t thresh[20][7];
    int rep_beta_idx[20];
    for (int r = 0; r < n_rep; ++r) {
        int init_val = (r & 1) ? 1 : -1; /* alternating cold (+1) and hot-ish/inverted */
        if (!z2_packed_init(&reps[r], L, L, L, L, init_val, false)) return 1;
        /* For odd replicas, randomize initial state for hot start */
        if (r & 1) {
            size_t n_links = 4 * reps[r].lat.vol;
            for (size_t i = 0; i < n_links; ++i) {
                uint64_t w = splitmix64_hash(seed + (uint64_t)r * 1000003ULL + i);
                if (w & 1ULL) reps[r].bits[i >> 6] |= (1ULL << (i & 63));
                else reps[r].bits[i >> 6] &= ~(1ULL << (i & 63));
            }
        }
        rep_beta_idx[r] = r;
        z2_precompute_thresholds(single_beta >= 0.0 ? single_beta : betas[r], thresh[r]);
    }

    FILE *fp = fopen(out_path, "w");
    if (!fp) return 1;
    fprintf(fp, "L,sweep,replica,beta,mean_plaq\n");

    double t0 = wall_sec();
    int64_t plaq_sum[20];
    double n_plaq = 6.0 * (double)reps[0].lat.vol;

    for (int sw = 0; sw < therm + sweeps; ++sw) {
        #pragma omp parallel for schedule(static)
        for (int r = 0; r < n_rep; ++r) {
            int bi = rep_beta_idx[r];
            z2_packed_sweep(&reps[r], seed + (uint64_t)r * 999983ULL, (uint64_t)sw, thresh[bi]);
            plaq_sum[r] = z2_packed_total_plaquette_sum(&reps[r]);
        }
        if (sw >= therm) {
            for (int r = 0; r < n_rep; ++r) {
                int bi = rep_beta_idx[r];
                double b_used = (single_beta >= 0.0) ? single_beta : betas[bi];
                fprintf(fp, "%d,%d,%d,%.8f,%.8f\n",
                        L, sw - therm, r, b_used, (double)plaq_sum[r] / n_plaq);
            }
        }

        if (single_beta >= 0.0) continue;

        /* Replica exchange between adjacent beta slots (even/odd parity) */
        int offset = sw & 1;
        for (int b = offset; b + 1 < n_rep; b += 2) {
            /* Find replicas currently at beta_idx b and b+1 */
            int r1 = -1, r2 = -1;
            for (int r = 0; r < n_rep; ++r) {
                if (rep_beta_idx[r] == b) r1 = r;
                if (rep_beta_idx[r] == b + 1) r2 = r;
            }
            if (r1 >= 0 && r2 >= 0) {
                double d_beta = betas[b + 1] - betas[b];
                double d_S = (double)(plaq_sum[r1] - plaq_sum[r2]);
                double log_acc = d_beta * d_S;
                uint64_t u = lattice_rng_word(seed, (uint64_t)sw, 99, (uint64_t)b);
                double ur = (double)(u >> 11) * (1.0 / 9007199254740992.0);
                if (log_acc >= 0.0 || log(ur + 1e-300) < log_acc) {
                    rep_beta_idx[r1] = b + 1;
                    rep_beta_idx[r2] = b;
                }
            }
        }
    }

    double elapsed = wall_sec() - t0;
    fclose(fp);
    for (int r = 0; r < n_rep; ++r) z2_packed_free(&reps[r]);

    printf("z2_scan: L=%d therm=%d sweeps=%d n_rep=%d wall_sec=%.3f out=%s\n",
           L, therm, sweeps, n_rep, elapsed, out_path);
    return 0;
}
