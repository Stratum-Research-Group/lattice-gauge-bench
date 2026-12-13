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

static void jackknife_20(const double *xs, int n, double *mean_out, double *se_out) {
    int n_bins = 20;
    int b = n / n_bins;
    if (b < 1) b = 1;
    int nb = n / b;
    double bins[20];
    double sum = 0.0;
    for (int i = 0; i < nb; ++i) {
        double s = 0.0;
        for (int j = 0; j < b; ++j) s += xs[i * b + j];
        bins[i] = s / (double)b;
        sum += bins[i];
    }
    double m = sum / (double)nb;
    double var = 0.0;
    for (int i = 0; i < nb; ++i) {
        double d = bins[i] - m;
        var += d * d;
    }
    var *= (double)(nb - 1) / (double)nb;
    *mean_out = m;
    *se_out = sqrt(var);
}

int main(int argc, char **argv) {
    int L = 8;
    int therm = 2000;
    int sweeps = GATE02_BRANCH_MIN_SWEEPS;
    uint64_t seed = 4001;
    const char *out_path = "runs/branch_L8.csv";

    for (int i = 1; i + 1 < argc; i += 2) {
        if (strcmp(argv[i], "--L") == 0) L = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--therm") == 0) therm = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--sweeps") == 0) sweeps = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--seed") == 0) seed = strtoull(argv[i + 1], NULL, 10);
        else if (strcmp(argv[i], "--out") == 0) out_path = argv[i + 1];
    }

    FILE *fp = fopen(out_path, "w");
    if (!fp) return 1;
    fprintf(fp, "L,beta,branch,seed,therm,sweeps,P,jk_se,crossings,status,wall_sec\n");

    double rows_p[2][64], rows_se[2][64], rows_dt[2][64], rows_beta[2][64];
    int rows_cross[2][64];
    unsigned long long rows_seed[2];
    int n_steps = (int)llround((GATE02_BRANCH_BETA_MAX - GATE02_BRANCH_BETA_MIN) / GATE02_BRANCH_STEP);

    #pragma omp parallel for schedule(static)
    for (int br = 0; br < 2; ++br) {
        double *p_buf = (double *)malloc((size_t)sweeps * sizeof(double));
        Z2PackedField f;
        if (!z2_packed_init(&f, L, L, L, L, 1, false) || !p_buf) abort();
        if (br == 1) {
            size_t n_links = 4 * f.lat.vol;
            for (size_t i = 0; i < n_links; ++i) {
                if (splitmix64_hash(seed + i) & 1ULL) f.bits[i >> 6] |= (1ULL << (i & 63));
                else f.bits[i >> 6] &= ~(1ULL << (i & 63));
            }
        }
        uint64_t bseed = seed + (uint64_t)br * 1000003ULL;
        rows_seed[br] = (unsigned long long)bseed;
        uint64_t sw_global = 0;
        int64_t Q = z2_packed_total_plaquette_sum(&f);
        size_t n_bins_1 = 1;
        uint64_t tab1[7];
        double six_V = 6.0 * (double)f.lat.vol;

        for (int step = 0; step <= n_steps; ++step) {
            double beta = (br == 0)
                ? (GATE02_BRANCH_BETA_MAX - GATE02_BRANCH_STEP * step)
                : (GATE02_BRANCH_BETA_MIN + GATE02_BRANCH_STEP * step);
            z2_precompute_thresholds(beta, tab1);
            double t0 = wall_sec();
            for (int t = 0; t < therm; ++t) {
                z2_packed_sweep_biased(&f, bseed, sw_global++, tab1, n_bins_1, &Q);
            }
            if (Q != z2_packed_total_plaquette_sum(&f)) abort();
            int crossings = 0;
            int state = (br == 0) ? 1 : 0;
            for (int m = 0; m < sweeps; ++m) {
                z2_packed_sweep_biased(&f, bseed, sw_global++, tab1, n_bins_1, &Q);
                double p = (double)Q / six_V;
                p_buf[m] = p;
                if (p < GATE02_BRANCH_CROSS_LOW) {
                    if (state == 1) crossings++;
                    state = 0;
                } else if (p > GATE02_BRANCH_CROSS_HIGH) {
                    if (state == 0) crossings++;
                    state = 1;
                }
            }
            if (Q != z2_packed_total_plaquette_sum(&f)) abort();
            double mean_p = 0.0, se_p = 0.0;
            jackknife_20(p_buf, sweeps, &mean_p, &se_p);
            rows_beta[br][step] = beta;
            rows_p[br][step] = mean_p;
            rows_se[br][step] = se_p;
            rows_cross[br][step] = crossings;
            rows_dt[br][step] = wall_sec() - t0;
        }
        z2_packed_free(&f);
        free(p_buf);
    }

    for (int br = 0; br < 2; ++br) {
        const char *bname = (br == 0) ? "ordered" : "disordered";
        for (int step = 0; step <= n_steps; ++step) {
            const char *st = (GATE02_BRANCH_REQ_ZERO_CROSS && rows_cross[br][step] > 0) ? "CONTAMINATED" : "OK";
            fprintf(fp, "%d,%.4f,%s,%llu,%d,%d,%.8f,%.8f,%d,%s,%.3f\n",
                    L, rows_beta[br][step], bname, rows_seed[br], therm, sweeps,
                    rows_p[br][step], rows_se[br][step], rows_cross[br][step], st, rows_dt[br][step]);
        }
    }
    fclose(fp);
    printf("z2_branch: L=%d done -> %s\n", L, out_path);
    return 0;
}
