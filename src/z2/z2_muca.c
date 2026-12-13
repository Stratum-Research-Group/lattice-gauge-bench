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

static void build_biased_table(double beta, const double *Vb, size_t n_bins, uint64_t *tab) {
    for (size_t b = 0; b < n_bins; ++b) {
        for (int k = 0; k < 7; ++k) {
            int dS = (k - 3) * 4;
            int64_t b2 = (int64_t)b - (int64_t)(dS / 2);
            if (b2 < 0 || (size_t)b2 >= n_bins) {
                tab[b * 7 + (size_t)k] = 0ULL;
                continue;
            }
            double arg = -beta * (double)dS + Vb[b2] - Vb[b];
            if (arg >= 0.0) {
                tab[b * 7 + (size_t)k] = UINT64_MAX;
            } else {
                double p = exp(arg);
                if (p >= 1.0) tab[b * 7 + (size_t)k] = UINT64_MAX;
                else if (p <= 0.0) tab[b * 7 + (size_t)k] = 0ULL;
                else tab[b * 7 + (size_t)k] = (uint64_t)(p * 18446744073709551616.0);
            }
        }
    }
}

static void init_vb_from_branches(double *Vb, size_t n_bins, size_t V, double p_dis, double p_ord, double chi_over_v) {
    double six_V = 6.0 * (double)V;
    double q_dis = six_V * p_dis;
    double q_ord = six_V * p_ord;
    double sd_q = six_V * sqrt(chi_over_v / (double)V);
    if (sd_q < 1.0) sd_q = 1.0;

    /* N3(a): full Gaussian barrier -log(g1 + g2) for q_dis < Q < q_ord, 0 outside */
    double vmax = -1e300;
    for (size_t b = 0; b < n_bins; ++b) {
        double Q = 2.0 * (double)b - six_V;
        double v = 0.0;
        if (Q > q_dis && Q < q_ord) {
            double d1 = (Q - q_dis) / sd_q;
            double d2 = (Q - q_ord) / sd_q;
            double g1 = exp(-0.5 * d1 * d1);
            double g2 = exp(-0.5 * d2 * d2);
            double g = g1 + g2;
            if (g > 1e-300) {
                v = -log(g);
            } else {
                double m = (fabs(d1) < fabs(d2)) ? d1 : d2;
                v = 0.5 * m * m;
            }
        }
        Vb[b] = v;
        if (v > vmax) vmax = v;
    }

    /* N3(b): assert barrier height >= 0.9 * 0.5 * ((q_ord - q_dis)/(2*sd_q))^2 */
    size_t b_dis = (size_t)((q_dis + six_V) / 2.0);
    if (b_dis >= n_bins) b_dis = n_bins - 1;
    double expected_barrier = 0.5 * pow((q_ord - q_dis) / (2.0 * sd_q), 2.0);
    double actual_barrier = vmax - Vb[b_dis];
    if (actual_barrier < 0.9 * expected_barrier) {
        fprintf(stderr, "FATAL: initial Vb barrier %.2f < 0.9 * expected %.2f (shortfall %.2f)\n",
                actual_barrier, 0.9 * expected_barrier, 0.9 * expected_barrier - actual_barrier);
        abort();
    }

    for (size_t b = 0; b < n_bins; ++b) Vb[b] -= vmax;
}

int main(int argc, char **argv) {
    int L = 8;
    double beta_pass = 0.4407;
    double p_dis = 0.4997;
    double p_ord = 0.9144;
    double chi_over_v = 0.18;
    int pass_sweeps = GATE02_PASS_SWEEPS;
    int max_passes = GATE02_MAX_BIAS_PASSES;
    int prod_sweeps = GATE02_PROD_SWEEPS;
    int prod_discard = GATE02_PROD_DISCARD;
    uint64_t seed = 5001;
    const char *prefix = "runs/muca_L8";

    for (int i = 1; i + 1 < argc; i += 2) {
        if (strcmp(argv[i], "--L") == 0) L = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--beta") == 0) beta_pass = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--p-dis") == 0) p_dis = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--p-ord") == 0) p_ord = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--pass-sweeps") == 0) pass_sweeps = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--max-passes") == 0) max_passes = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--prod-sweeps") == 0) prod_sweeps = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--discard") == 0) prod_discard = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--seed") == 0) seed = strtoull(argv[i + 1], NULL, 10);
        else if (strcmp(argv[i], "--prefix") == 0) prefix = argv[i + 1];
    }

    size_t V = (size_t)L * (size_t)L * (size_t)L * (size_t)L;
    size_t n_bins = 6 * V + 1;
    int64_t six_V = 6 * (int64_t)V;

    double *Vb = (double *)calloc(n_bins, sizeof(double));
    double *Vb_old = (double *)calloc(n_bins, sizeof(double));
    uint64_t *tab = (uint64_t *)malloc(n_bins * 7 * sizeof(uint64_t));
    uint64_t *H_pass = (uint64_t *)calloc(n_bins, sizeof(uint64_t));
    if (!Vb || !Vb_old || !tab || !H_pass) return 1;

    init_vb_from_branches(Vb, n_bins, V, p_dis, p_ord, chi_over_v);
    build_biased_table(beta_pass, Vb, n_bins, tab);

    double t0 = wall_sec();
    int passes_done = 0;
    int converged = 0;
    double last_max_dVb = 0.0;

    for (int pass = 0; pass < max_passes; ++pass) {
        memset(H_pass, 0, n_bins * sizeof(uint64_t));
        const int n_pass_walk = GATE02_WALKERS_PER_PASS;
        Z2PackedField walkers[GATE02_WALKERS_PER_PASS];
        int64_t Qw[GATE02_WALKERS_PER_PASS];
        for (int w = 0; w < n_pass_walk; ++w) {
            if (!z2_packed_init(&walkers[w], L, L, L, L, (w & 1) ? 1 : -1, false)) return 1;
            if (w & 1) {
                size_t n_links = 4 * walkers[w].lat.vol;
                for (size_t i = 0; i < n_links; ++i) {
                    if (splitmix64_hash(seed + (uint64_t)pass * 100ULL + (uint64_t)w * 1000003ULL + i) & 1ULL)
                        walkers[w].bits[i >> 6] |= (1ULL << (i & 63));
                    else
                        walkers[w].bits[i >> 6] &= ~(1ULL << (i & 63));
                }
            }
            Qw[w] = z2_packed_total_plaquette_sum(&walkers[w]);
        }

        #pragma omp parallel for schedule(static)
        for (int w = 0; w < n_pass_walk; ++w) {
            uint64_t wseed = seed + (uint64_t)pass * 10000ULL + (uint64_t)w * 999983ULL;
            for (int sw = 0; sw < pass_sweeps; ++sw) {
                z2_packed_sweep_biased(&walkers[w], wseed, (uint64_t)sw, tab, n_bins, &Qw[w]);
                if ((sw % 100) == 99) {
                    int64_t q_chk = z2_packed_total_plaquette_sum(&walkers[w]);
                    if (q_chk != Qw[w]) {
                        fprintf(stderr, "FATAL: Q invariant mismatch in pass %d walker %d: %lld != %lld\n",
                                pass, w, (long long)Qw[w], (long long)q_chk);
                        abort();
                    }
                }
                int64_t b = (Qw[w] + six_V) / 2;
                if (b >= 0 && (size_t)b < n_bins) {
                    #pragma omp atomic
                    H_pass[b]++;
                }
            }
        }

        for (int w = 0; w < n_pass_walk; ++w) z2_packed_free(&walkers[w]);

        memcpy(Vb_old, Vb, n_bins * sizeof(double));
        double vmin = 1e300, vmax = -1e300;
        const int smooth_r = 16;
        for (size_t b = 0; b < n_bins; ++b) {
            size_t lo = (b > (size_t)smooth_r) ? (b - (size_t)smooth_r) : 0;
            size_t hi = (b + (size_t)smooth_r < n_bins) ? (b + (size_t)smooth_r) : (n_bins - 1);
            double h_sum = 0.0;
            for (size_t j = lo; j <= hi; ++j) h_sum += (double)H_pass[j];
            double h_avg = h_sum / (double)(hi - lo + 1);
            double d = log(h_avg + 1.0);
            Vb[b] -= d;
        }
        /* N2(b): linearly interpolate Vb across any empty interior gap */
        size_t first_vis = n_bins, last_vis = 0;
        for (size_t b = 0; b < n_bins; ++b) {
            if (H_pass[b] > 0) {
                if (first_vis == n_bins) first_vis = b;
                last_vis = b;
            }
        }
        if (first_vis < last_vis) {
            size_t prev = first_vis;
            for (size_t b = first_vis + 1; b <= last_vis; ++b) {
                if (H_pass[b] > 0) {
                    if (b > prev + 1) {
                        for (size_t k = prev + 1; k < b; ++k) {
                            double t = (double)(k - prev) / (double)(b - prev);
                            Vb[k] = Vb[prev] + t * (Vb[b] - Vb[prev]);
                        }
                    }
                    prev = b;
                }
            }
        }
        for (size_t b = 0; b < n_bins; ++b) {
            if (Vb[b] < vmin) vmin = Vb[b];
            if (Vb[b] > vmax) vmax = Vb[b];
        }
        for (size_t b = 0; b < n_bins; ++b) Vb[b] -= vmax;

        /* N4: compare Vb_new vs Vb_old after subtracting mean shift */
        double mean_shift = 0.0;
        for (size_t b = 0; b < n_bins; ++b) mean_shift += (Vb[b] - Vb_old[b]);
        mean_shift /= (double)n_bins;
        double max_diff = 0.0;
        for (size_t b = 0; b < n_bins; ++b) {
            double df = fabs((Vb[b] - Vb_old[b]) - mean_shift);
            if (df > max_diff) max_diff = df;
        }
        last_max_dVb = max_diff;

        build_biased_table(beta_pass, Vb, n_bins, tab);
        passes_done = pass + 1;
        double range = vmax - vmin;
        if (passes_done >= GATE02_MIN_BIAS_PASSES && range > 0.0 && max_diff < GATE02_BIAS_CONV_REL * range) {
            converged = 1;
            break;
        }
    }

    /* Production: GATE02_PROD_WALKERS independent walkers */
    const int n_walk = GATE02_PROD_WALKERS;
    uint64_t *H_prod = (uint64_t *)calloc((size_t)n_walk * n_bins, sizeof(uint64_t));
    int64_t *Q_series = (int64_t *)malloc((size_t)n_walk * (size_t)prod_sweeps * sizeof(int64_t));
    if (!H_prod || !Q_series) return 1;

    Z2PackedField pwalkers[GATE02_PROD_WALKERS];
    int64_t pQw[GATE02_PROD_WALKERS];
    for (int w = 0; w < n_walk; ++w) {
        if (!z2_packed_init(&pwalkers[w], L, L, L, L, (w & 1) ? 1 : -1, false)) return 1;
        if (w & 1) {
            size_t n_links = 4 * pwalkers[w].lat.vol;
            for (size_t i = 0; i < n_links; ++i) {
                if (splitmix64_hash(seed + 777777ULL + (uint64_t)w * 1000003ULL + i) & 1ULL)
                    pwalkers[w].bits[i >> 6] |= (1ULL << (i & 63));
                else
                    pwalkers[w].bits[i >> 6] &= ~(1ULL << (i & 63));
            }
        }
        pQw[w] = z2_packed_total_plaquette_sum(&pwalkers[w]);
    }

    #pragma omp parallel for schedule(static)
    for (int w = 0; w < n_walk; ++w) {
        uint64_t wseed = seed + 900000ULL + (uint64_t)w * 999983ULL;
        for (int sw = 0; sw < prod_sweeps; ++sw) {
            z2_packed_sweep_biased(&pwalkers[w], wseed, (uint64_t)sw, tab, n_bins, &pQw[w]);
            if ((sw % 100) == 99) {
                int64_t q_chk = z2_packed_total_plaquette_sum(&pwalkers[w]);
                if (q_chk != pQw[w]) {
                    fprintf(stderr, "FATAL: Q invariant mismatch in prod walker %d: %lld != %lld\n",
                            w, (long long)pQw[w], (long long)q_chk);
                    abort();
                }
            }
            Q_series[(size_t)w * (size_t)prod_sweeps + (size_t)sw] = pQw[w];
            if (sw >= prod_discard) {
                int64_t b = (pQw[w] + six_V) / 2;
                if (b >= 0 && (size_t)b < n_bins) {
                    H_prod[(size_t)w * n_bins + (size_t)b]++;
                }
            }
        }
    }
    for (int w = 0; w < n_walk; ++w) z2_packed_free(&pwalkers[w]);

    char h_path[256], q_path[256];
    snprintf(h_path, sizeof(h_path), "%s_H.csv", prefix);
    snprintf(q_path, sizeof(q_path), "%s_Q.csv", prefix);

    FILE *fh = fopen(h_path, "w");
    if (fh) {
        fprintf(fh, "bin,Q,Vb,H_pooled,H0,H1,H2,H3,H4,H5,H6,H7\n");
        for (size_t b = 0; b < n_bins; ++b) {
            uint64_t hp = 0;
            for (int w = 0; w < n_walk; ++w) hp += H_prod[(size_t)w * n_bins + b];
            if (hp == 0) continue;
            int64_t Q = 2 * (int64_t)b - six_V;
            fprintf(fh, "%zu,%lld,%.8f,%llu", b, (long long)Q, Vb[b], (unsigned long long)hp);
            for (int w = 0; w < n_walk; ++w) {
                fprintf(fh, ",%llu", (unsigned long long)H_prod[(size_t)w * n_bins + b]);
            }
            fprintf(fh, "\n");
        }
        fclose(fh);
    }

    FILE *fq = fopen(q_path, "w");
    if (fq) {
        fprintf(fq, "walker,sweep,Q\n");
        for (int w = 0; w < n_walk; ++w) {
            for (int sw = prod_discard; sw < prod_sweeps; ++sw) {
                fprintf(fq, "%d,%d,%lld\n", w, sw - prod_discard,
                        (long long)Q_series[(size_t)w * (size_t)prod_sweeps + (size_t)sw]);
            }
        }
        fclose(fq);
    }

    double elapsed = wall_sec() - t0;
    size_t b_mid = (size_t)((0.5 * (p_dis + p_ord) * (double)six_V + (double)six_V) / 2.0);
    if (b_mid >= n_bins) b_mid = n_bins - 1;
    double acc_down = (double)tab[b_mid * 7 + 2] / 18446744073709551616.0;
    double acc_up = (double)tab[b_mid * 7 + 4] / 18446744073709551616.0;
    printf("z2_muca: L=%d passes=%d converged=%d max_dVb=%.4f barrier_acc=(%.4f,%.4f) prod=%dx%d wall_sec=%.3f out=%s\n",
           L, passes_done, converged, last_max_dVb, acc_down, acc_up, n_walk, prod_sweeps, elapsed, h_path);

    free(Vb);
    free(Vb_old);
    free(tab);
    free(H_pass);
    free(H_prod);
    free(Q_series);
    return 0;
}
