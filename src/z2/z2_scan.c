#include "z2_packed.h"
#include "z2_scalar.h"
#include "../lattice/rng.h"
#include "../../configs/gates.h"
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
    int n_rep = 20;
    int sweeps = 3000;
    int therm = 200;
    uint64_t seed = 1337;
    double single_beta = -1.0;
    double beta_min = 0.4150;
    double beta_max = 0.4550;
    int use_dense_ladder = 1;
    double beta_step = 0.00015;
    const char *out_path = "runs/z2_L8_ts.csv";

    for (int i = 1; i + 1 < argc; i += 2) {
        if (strcmp(argv[i], "--L") == 0) L = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--n-rep") == 0) n_rep = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--sweeps") == 0) sweeps = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--therm") == 0) therm = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--seed") == 0) seed = strtoull(argv[i + 1], NULL, 10);
        else if (strcmp(argv[i], "--single-beta") == 0) single_beta = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--beta-min") == 0) { beta_min = atof(argv[i + 1]); }
        else if (strcmp(argv[i], "--beta-max") == 0) { beta_max = atof(argv[i + 1]); use_dense_ladder = 1; }
        else if (strcmp(argv[i], "--beta-step") == 0) { beta_step = atof(argv[i + 1]); use_dense_ladder = 0; }
        else if (strcmp(argv[i], "--out") == 0) out_path = argv[i + 1];
    }
    if (n_rep < 4) n_rep = 4;
    if (n_rep > 48) n_rep = 48;

    double betas[48];
    if (!use_dense_ladder) {
        for (int r = 0; r < n_rep; ++r) betas[r] = beta_min + beta_step * (double)r;
    } else {
        /* 3-zone ladder spanning spinodals [beta_min..beta_max] with dense step across coexistence [0.4385..0.4425] */
        double b_lo_c = 0.4385, b_hi_c = 0.4425;
        if (beta_min >= b_lo_c || beta_max <= b_hi_c) {
            for (int r = 0; r < n_rep; ++r)
                betas[r] = beta_min + (beta_max - beta_min) * (double)r / (double)(n_rep - 1);
        } else {
            int n_mid = (n_rep >= 24) ? 10 : (n_rep / 2);
            int n_rem = n_rep - n_mid;
            double span_l = b_lo_c - beta_min;
            double span_r = beta_max - b_hi_c;
            int n_left = (int)llround((double)n_rem * span_l / (span_l + span_r));
            if (n_left < 2) n_left = 2;
            if (n_left > n_rem - 2) n_left = n_rem - 2;
            int n_right = n_rem - n_left;
            int idx = 0;
            for (int i = 0; i < n_left; ++i)
                betas[idx++] = beta_min + span_l * (double)i / (double)n_left;
            for (int i = 0; i < n_mid; ++i)
                betas[idx++] = b_lo_c + (b_hi_c - b_lo_c) * (double)i / (double)(n_mid - 1);
            for (int i = 1; i <= n_right; ++i)
                betas[idx++] = b_hi_c + span_r * (double)i / (double)n_right;
        }
    }

    Z2PackedField reps[48];
    uint64_t thresh[48][7];
    int rep_beta_idx[48];
    int64_t plaq_sum[48];
    for (int r = 0; r < n_rep; ++r) {
        int init_val;
        if (single_beta >= 0.0) {
            init_val = (r & 1) ? 1 : -1;
        } else {
            /* Natural phase start per slot so every coupling slot starts near equilibrium */
            init_val = (betas[r] >= 0.4407) ? 1 : -1;
        }
        if (!z2_packed_init(&reps[r], L, L, L, L, init_val, false)) return 1;
        if (init_val < 0) {
            size_t n_links = 4 * reps[r].lat.vol;
            for (size_t i = 0; i < n_links; ++i) {
                uint64_t w = splitmix64_hash(seed + (uint64_t)r * 1000003ULL + i);
                if (w & 1ULL) reps[r].bits[i >> 6] |= (1ULL << (i & 63));
                else reps[r].bits[i >> 6] &= ~(1ULL << (i & 63));
            }
        }
        rep_beta_idx[r] = r;
        z2_precompute_thresholds(single_beta >= 0.0 ? single_beta : betas[r], thresh[r]);
        plaq_sum[r] = z2_packed_total_plaquette_sum(&reps[r]);
    }

    FILE *fp = fopen(out_path, "w");
    if (!fp) return 1;
    fprintf(fp, "L,sweep,replica,beta,mean_plaq\n");

    double t0 = wall_sec();
    uint64_t swap_attempts[47] = {0};
    uint64_t swap_accepts[47] = {0};
    double n_plaq = 6.0 * (double)reps[0].lat.vol;

    for (int sw = 0; sw < therm + sweeps; ++sw) {
        #pragma omp parallel for schedule(static)
        for (int r = 0; r < n_rep; ++r) {
            int bi = rep_beta_idx[r];
            z2_packed_sweep_biased(&reps[r], seed + (uint64_t)r * 999983ULL, (uint64_t)sw, thresh[bi], 1, &plaq_sum[r]);
            if ((sw % 200) == 199) {
                if (plaq_sum[r] != z2_packed_total_plaquette_sum(&reps[r])) abort();
            }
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
            int r1 = -1, r2 = -1;
            for (int r = 0; r < n_rep; ++r) {
                if (rep_beta_idx[r] == b) r1 = r;
                if (rep_beta_idx[r] == b + 1) r2 = r;
            }
            if (r1 >= 0 && r2 >= 0) {
                if (sw >= therm) swap_attempts[b]++;
                double d_beta = betas[b + 1] - betas[b];
                /* P_old * P_new_ratio = exp((beta_{b+1} - beta_b) * (Q_1 - Q_2)) */
                double d_Q = (double)(plaq_sum[r1] - plaq_sum[r2]);
                double log_acc = d_beta * d_Q;
                uint64_t u = lattice_rng_word(seed, (uint64_t)sw, 99, (uint64_t)b);
                double ur = (double)(u >> 11) * (1.0 / 9007199254740992.0);
                if (log_acc >= 0.0 || log(ur + 1e-300) < log_acc) {
                    rep_beta_idx[r1] = b + 1;
                    rep_beta_idx[r2] = b;
                    if (sw >= therm) swap_accepts[b]++;
                }
            }
        }
    }

    double elapsed = wall_sec() - t0;
    fclose(fp);
    for (int r = 0; r < n_rep; ++r) z2_packed_free(&reps[r]);

    if (single_beta < 0.0) {
        char swap_path[512];
        snprintf(swap_path, sizeof(swap_path), "%s.swaps.json", out_path);
        FILE *sf = fopen(swap_path, "w");
        double min_rate = 1.0, max_rate = 0.0, sum_rate = 0.0;
        if (sf) {
            fprintf(sf, "{\n  \"L\": %d,\n  \"beta_min\": %.8f,\n  \"beta_step\": %.8f,\n  \"min_swap_gate\": %.4f,\n  \"max_swap_gate\": %.4f,\n  \"pair_accept_rates\": [",
                    L, beta_min, beta_step, (double)GATE02_MIN_SWAP_ACC, (double)GATE02_MAX_SWAP_ACC);
            for (int b = 0; b < n_rep - 1; ++b) {
                double rate = (swap_attempts[b] > 0) ? ((double)swap_accepts[b] / (double)swap_attempts[b]) : 0.0;
                if (rate < min_rate) min_rate = rate;
                if (rate > max_rate) max_rate = rate;
                sum_rate += rate;
                fprintf(sf, "%s%.6f", (b == 0) ? "" : ", ", rate);
            }
            fprintf(sf, "]\n}\n");
            fclose(sf);
        }
        printf("z2_scan: L=%d therm=%d sweeps=%d ladder=%.5f..%.5f swap_acc=[%.3f, mean=%.3f, %.3f] wall_sec=%.3f out=%s\n",
               L, therm, sweeps, betas[0], betas[n_rep - 1], min_rate, sum_rate / (double)(n_rep - 1), max_rate, elapsed, out_path);
    } else {
        printf("z2_scan(single): L=%d beta=%.5f therm=%d sweeps=%d wall_sec=%.3f out=%s\n",
               L, single_beta, therm, sweeps, elapsed, out_path);
    }
    return 0;
}
