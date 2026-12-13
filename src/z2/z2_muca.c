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

static void clamp_vb_tails(double *Vb, size_t n_bins, size_t b_lo, size_t b_hi) {
    double v_lo = Vb[b_lo];
    double v_hi = Vb[b_hi];
    for (size_t b = 0; b < b_lo; ++b) Vb[b] = v_lo;
    for (size_t b = b_hi + 1; b < n_bins; ++b) Vb[b] = v_hi;
    double vmax = -1e300;
    for (size_t b = b_lo; b <= b_hi; ++b) {
        if (Vb[b] > vmax) vmax = Vb[b];
    }
    for (size_t b = 0; b < n_bins; ++b) Vb[b] -= vmax;
}

static int parse_branch_csv(const char *path, double beta_target, double *p_dis_out, double *p_ord_out) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "FATAL: cannot open branch CSV %s\n", path);
        return 0;
    }
    char line[512];
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 0; }

    double ord_b[64], ord_p[64], dis_b[64], dis_p[64];
    int n_ord = 0, n_dis = 0;
    while (fgets(line, sizeof(line), fp)) {
        int L_r = 0, therm = 0, sweeps = 0, crossings = 0;
        unsigned long long seed_r = 0;
        double beta = 0.0, P = 0.0, jk_se = 0.0, wsec = 0.0;
        char branch[32] = {0}, status[32] = {0};
        if (sscanf(line, "%d,%lf,%31[^,],%llu,%d,%d,%lf,%lf,%d,%31[^,],%lf",
                   &L_r, &beta, branch, &seed_r, &therm, &sweeps, &P, &jk_se, &crossings, status, &wsec) >= 10) {
            if (strcmp(status, "OK") != 0) {
                if (fabs(beta - beta_target) <= 0.003) {
                    fprintf(stderr, "FATAL: CONTAMINATED branch row in %s at beta=%.4f (%s, crossings=%d)\n",
                            path, beta, branch, crossings);
                    fclose(fp);
                    return 0;
                }
                continue;
            }
            if (strcmp(branch, "ordered") == 0 && n_ord < 64) {
                ord_b[n_ord] = beta; ord_p[n_ord] = P; n_ord++;
            } else if (strcmp(branch, "disordered") == 0 && n_dis < 64) {
                dis_b[n_dis] = beta; dis_p[n_dis] = P; n_dis++;
            }
        }
    }
    fclose(fp);
    if (n_ord < 2 || n_dis < 2) {
        fprintf(stderr, "FATAL: insufficient OK rows in %s (n_ord=%d, n_dis=%d)\n", path, n_ord, n_dis);
        return 0;
    }

    /* Sort ascending by beta and linearly interpolate at beta_target */
    for (int arr = 0; arr < 2; ++arr) {
        double *bs = (arr == 0) ? ord_b : dis_b;
        double *ps = (arr == 0) ? ord_p : dis_p;
        int n = (arr == 0) ? n_ord : n_dis;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                if (bs[j] < bs[i]) {
                    double tb = bs[i]; bs[i] = bs[j]; bs[j] = tb;
                    double tp = ps[i]; ps[i] = ps[j]; ps[j] = tp;
                }
            }
        }
        double val = ps[n - 1];
        if (beta_target <= bs[0]) val = ps[0];
        else {
            for (int i = 0; i + 1 < n; ++i) {
                if (bs[i] <= beta_target && beta_target <= bs[i + 1]) {
                    double t = (beta_target - bs[i]) / (bs[i + 1] - bs[i]);
                    val = ps[i] + t * (ps[i + 1] - ps[i]);
                    break;
                }
            }
        }
        if (arr == 0) *p_ord_out = val;
        else *p_dis_out = val;
    }
    return 1;
}

static int load_scaled_vb_csv(const char *path, int L_prev, int L_cur, double beta_prev, double beta_cur,
                              double *Vb, size_t n_bins, int64_t six_V_cur, size_t b_lo, size_t b_hi) {
    FILE *fp = fopen(path, "r");
    if (!fp) return 0;
    char line[1024];
    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 0; }

    size_t cap = 65536, n = 0;
    double *p_arr = (double *)malloc(cap * sizeof(double));
    double *v_arr = (double *)malloc(cap * sizeof(double));
    if (!p_arr || !v_arr) { fclose(fp); free(p_arr); free(v_arr); return 0; }

    double six_V_prev = 6.0 * pow((double)L_prev, 4.0);
    while (fgets(line, sizeof(line), fp)) {
        size_t bin_r = 0;
        long long q_r = 0;
        double vb_r = 0.0;
        if (sscanf(line, "%zu,%lld,%lf", &bin_r, &q_r, &vb_r) == 3) {
            if (n >= cap) {
                cap *= 2;
                p_arr = (double *)realloc(p_arr, cap * sizeof(double));
                v_arr = (double *)realloc(v_arr, cap * sizeof(double));
            }
            p_arr[n] = (double)q_r / six_V_prev;
            v_arr[n] = vb_r;
            n++;
        }
    }
    fclose(fp);
    if (n < 10) { free(p_arr); free(v_arr); return 0; }

    /* Interface free-energy scales as (L_cur / L_prev)^3 */
    double scale = pow((double)L_cur / (double)L_prev, 3.0);
    for (size_t b = b_lo; b <= b_hi; ++b) {
        int64_t Q = 2 * (int64_t)b - six_V_cur;
        double p = (double)Q / (double)six_V_cur;
        double v_interp = v_arr[n - 1];
        if (p <= p_arr[0]) v_interp = v_arr[0];
        else {
            for (size_t i = 0; i + 1 < n; ++i) {
                if (p_arr[i] <= p && p <= p_arr[i + 1]) {
                    double t = (p - p_arr[i]) / fmax(1e-15, p_arr[i + 1] - p_arr[i]);
                    v_interp = v_arr[i] + t * (v_arr[i + 1] - v_arr[i]);
                    break;
                }
            }
        }
        /* Shift linear tilt for beta_cur - beta_prev */
        Vb[b] = scale * v_interp + (beta_cur - beta_prev) * (double)Q;
    }
    clamp_vb_tails(Vb, n_bins, b_lo, b_hi);
    free(p_arr);
    free(v_arr);
    return 1;
}

static void bridge_delta_across_unvisited(double *delta, const uint8_t *vis, size_t n, size_t slope_span) {
    size_t first_v = n, last_v = 0;
    for (size_t i = 0; i < n; ++i) {
        if (vis[i]) {
            if (first_v == n) first_v = i;
            last_v = i;
        }
    }
    if (first_v >= last_v) return;
    for (size_t i = 0; i < first_v; ++i) delta[i] = delta[first_v];
    for (size_t i = last_v + 1; i < n; ++i) delta[i] = delta[last_v];

    size_t prev = first_v;
    for (size_t i = first_v + 1; i <= last_v; ++i) {
        if (!vis[i]) continue;
        if (i > prev + 1) {
            size_t gap_len = i - prev;
            if (gap_len <= 4 || slope_span == 0) {
                for (size_t k = prev + 1; k < i; ++k) {
                    double t = (double)(k - prev) / (double)gap_len;
                    delta[k] = delta[prev] + t * (delta[i] - delta[prev]);
                }
            } else {
                size_t l_back = (prev > first_v + slope_span) ? (prev - slope_span) : first_v;
                while (l_back < prev && !vis[l_back]) l_back++;
                double s_left = (prev > l_back) ? ((delta[prev] - delta[l_back]) / (double)(prev - l_back)) : 0.0;
                if (s_left < 0.0) s_left = 0.0;

                size_t r_fwd = (i + slope_span < last_v) ? (i + slope_span) : last_v;
                while (r_fwd > i && !vis[r_fwd]) r_fwd--;
                double s_right = (r_fwd > i) ? ((delta[i] - delta[r_fwd]) / (double)(r_fwd - i)) : 0.0;
                if (s_right < 0.0) s_right = 0.0;

                double v0 = delta[prev], v1 = delta[i];
                /* Cap Hermite tangent overshoot to <= 8 k_B T per pass so delta never constructs an upside-down well */
                double m0 = fmin(32.0, s_left * (double)gap_len);
                double m1 = -fmin(32.0, s_right * (double)gap_len);
                for (size_t k = prev + 1; k < i; ++k) {
                    double t = (double)(k - prev) / (double)gap_len;
                    double t2 = t * t, t3 = t2 * t;
                    double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
                    double h10 = t3 - 2.0 * t2 + t;
                    double h01 = -2.0 * t3 + 3.0 * t2;
                    double h11 = t3 - t2;
                    delta[k] = h00 * v0 + h10 * m0 + h01 * v1 + h11 * m1;
                }
            }
        }
        prev = i;
    }
}

static void init_subvolume_droplet_or_slab(Z2PackedField *f, double target_p, uint64_t seed) {
    /* Smooth geometric interpolation across the 4D torus:
       - target_p in [0.50, 0.59]: compact 4D hypercube droplet of ordered phase inside disordered bulk
       - target_p in (0.59, 0.82): 3D slab along t in [0, t_ord)
       - target_p in [0.82, 0.92]: compact 4D hypercube droplet of disordered phase inside ordered bulk */
    int Lt = f->lat.L[0], Lx = f->lat.L[1], Ly = f->lat.L[2], Lz = f->lat.L[3];
    double frac_ord = (target_p - 0.500) / 0.414;
    if (frac_ord < 0.0) frac_ord = 0.0;
    if (frac_ord > 1.0) frac_ord = 1.0;
    memset(f->bits, 0, f->n_words * sizeof(uint64_t));

    if (frac_ord > 0.22 && frac_ord < 0.78) {
        int t_ord = (int)llround(frac_ord * (double)Lt);
        for (int t = t_ord; t < Lt; ++t)
            for (int x = 0; x < Lx; ++x)
                for (int y = 0; y < Ly; ++y)
                    for (int z = 0; z < Lz; ++z) {
                        size_t s = lattice4d_site_idx(&f->lat, t, x, y, z);
                        for (int mu = 0; mu < 4; ++mu) {
                            size_t lidx = s * 4 + (size_t)mu;
                            if ((splitmix64_hash(seed + lidx * 2654435761ULL) & 1023ULL) < 305ULL)
                                f->bits[lidx >> 6] |= (1ULL << (lidx & 63));
                        }
                    }
    } else if (frac_ord <= 0.22) {
        /* 2D flux-tube / cylinder along (y, z) with square cross-section r_c x r_c in (t, x):
           smoothly connects compact droplet to 3D slab across frac_ord in [0.10, 0.22]! */
        if (frac_ord >= 0.09) {
            int r_c = (int)llround(sqrt(frac_ord) * (double)Lt);
            if (r_c < 2) r_c = 2;
            for (int t = 0; t < Lt; ++t)
                for (int x = 0; x < Lx; ++x)
                    for (int y = 0; y < Ly; ++y)
                        for (int z = 0; z < Lz; ++z) {
                            if (t < r_c && x < r_c) continue;
                            size_t s = lattice4d_site_idx(&f->lat, t, x, y, z);
                            for (int mu = 0; mu < 4; ++mu) {
                                size_t lidx = s * 4 + (size_t)mu;
                                if ((splitmix64_hash(seed + lidx * 2654435761ULL) & 1023ULL) < 305ULL)
                                    f->bits[lidx >> 6] |= (1ULL << (lidx & 63));
                            }
                        }
        } else {
            int r_ord = (int)llround(pow(fmax(0.0, frac_ord), 0.25) * (double)Lt);
            for (int t = 0; t < Lt; ++t)
                for (int x = 0; x < Lx; ++x)
                    for (int y = 0; y < Ly; ++y)
                        for (int z = 0; z < Lz; ++z) {
                            if (t < r_ord && x < r_ord && y < r_ord && z < r_ord) continue;
                            size_t s = lattice4d_site_idx(&f->lat, t, x, y, z);
                            for (int mu = 0; mu < 4; ++mu) {
                                size_t lidx = s * 4 + (size_t)mu;
                                if ((splitmix64_hash(seed + lidx * 2654435761ULL) & 1023ULL) < 305ULL)
                                    f->bits[lidx >> 6] |= (1ULL << (lidx & 63));
                            }
                        }
        }
    } else {
        double frac_dis = 1.0 - frac_ord;
        if (frac_dis >= 0.09) {
            int r_c = (int)llround(sqrt(frac_dis) * (double)Lt);
            if (r_c < 2) r_c = 2;
            for (int t = 0; t < r_c; ++t)
                for (int x = 0; x < r_c; ++x)
                    for (int y = 0; y < Ly; ++y)
                        for (int z = 0; z < Lz; ++z) {
                            size_t s = lattice4d_site_idx(&f->lat, t, x, y, z);
                            for (int mu = 0; mu < 4; ++mu) {
                                size_t lidx = s * 4 + (size_t)mu;
                                if ((splitmix64_hash(seed + lidx * 2654435761ULL) & 1023ULL) < 305ULL)
                                    f->bits[lidx >> 6] |= (1ULL << (lidx & 63));
                            }
                        }
        } else {
            int r_dis = (int)llround(pow(fmax(0.0, frac_dis), 0.25) * (double)Lt);
            for (int t = 0; t < r_dis; ++t)
                for (int x = 0; x < r_dis; ++x)
                    for (int y = 0; y < r_dis; ++y)
                        for (int z = 0; z < r_dis; ++z) {
                            size_t s = lattice4d_site_idx(&f->lat, t, x, y, z);
                            for (int mu = 0; mu < 4; ++mu) {
                                size_t lidx = s * 4 + (size_t)mu;
                                if ((splitmix64_hash(seed + lidx * 2654435761ULL) & 1023ULL) < 305ULL)
                                    f->bits[lidx >> 6] |= (1ULL << (lidx & 63));
                            }
                        }
        }
    }
}

static void run_windowed_muca_preconditioner(int L, double beta, int n_win, int adapt_passes, int pass_sweeps,
                                             int stitch_sweeps, size_t n_bins, int64_t six_V,
                                             size_t b_lo, size_t b_hi, double *Vb, double *Vb_prev1, double *Vb_prev2,
                                             uint64_t seed) {
    /* Overlap adjacent windows by 50% across [b_lo, b_hi] so every transition throat (droplet <-> cylinder <-> slab)
       sits squarely in the interior of at least one window and overlaps never fall empty! */
    double total_span = (double)(b_hi - b_lo);
    double win_w = total_span / (1.0 + 0.50 * (double)(n_win - 1));
    size_t *w_lo = (size_t *)calloc((size_t)n_win, sizeof(size_t));
    size_t *w_hi = (size_t *)calloc((size_t)n_win, sizeof(size_t));
    double **Vw = (double **)calloc((size_t)n_win, sizeof(double *));
    uint64_t **Hw = (uint64_t **)calloc((size_t)n_win, sizeof(uint64_t *));

    for (int u = 0; u < n_win; ++u) {
        size_t lo = b_lo + (size_t)llround(0.50 * (double)u * win_w);
        size_t hi = (u == n_win - 1) ? b_hi : (lo + (size_t)llround(win_w));
        if (hi > b_hi) hi = b_hi;
        w_lo[u] = lo;
        w_hi[u] = hi;
        Vw[u] = (double *)malloc(n_bins * sizeof(double));
        Hw[u] = (uint64_t *)calloc(n_bins, sizeof(uint64_t));
        memcpy(Vw[u], Vb, n_bins * sizeof(double));
        clamp_vb_tails(Vw[u], n_bins, lo, hi);
    }

    const int smooth_r = (L <= 8) ? 8 : ((L <= 12) ? 24 : 48);

    #pragma omp parallel for schedule(dynamic)
    for (int u = 0; u < n_win; ++u) {
        size_t lo = w_lo[u], hi = w_hi[u];
        size_t b_target = (lo + hi) / 2;
        uint64_t *utab = (uint64_t *)malloc(n_bins * 7 * sizeof(uint64_t));
        uint64_t *h_tmp = (uint64_t *)calloc(n_bins, sizeof(uint64_t));
        Z2PackedField wf;
        z2_packed_init(&wf, L, L, L, L, 1, false);
        double p_tgt = (2.0 * (double)b_target - (double)six_V) / (double)six_V;
        init_subvolume_droplet_or_slab(&wf, p_tgt, seed + (uint64_t)u * 1000003ULL);
        int64_t q_cur = z2_packed_total_plaquette_sum(&wf);
        uint64_t useed = seed + 300000ULL + (uint64_t)u * 999983ULL;

        /* Steer walker smoothly into window [lo, hi] using adaptive quadratic pull */
        double *v_steer = (double *)malloc(n_bins * sizeof(double));
        for (size_t b = 0; b < n_bins; ++b) {
            double db = (double)b - (double)b_target;
            v_steer[b] = Vw[u][b] - 0.002 * db * db;
        }
        build_biased_table(beta, v_steer, n_bins, utab);
        free(v_steer);
        for (int sw = 0; sw < 2500; ++sw) {
            z2_packed_sweep_biased(&wf, useed, (uint64_t)sw, utab, n_bins, &q_cur);
            int64_t b_cur = (q_cur + six_V) / 2;
            if (b_cur >= (int64_t)lo && b_cur <= (int64_t)hi && sw >= 400) break;
        }

        for (int pass = 0; pass < adapt_passes; ++pass) {
            for (size_t b = 0; b < n_bins; ++b) {
                if (b < lo) {
                    double d = (double)(lo - b);
                    Vw[u][b] = Vw[u][lo] - 0.03 * d * d;
                } else if (b > hi) {
                    double d = (double)(b - hi);
                    Vw[u][b] = Vw[u][hi] - 0.03 * d * d;
                }
            }
            build_biased_table(beta, Vw[u], n_bins, utab);
            memset(h_tmp, 0, n_bins * sizeof(uint64_t));
            for (int sw = 0; sw < pass_sweeps; ++sw) {
                z2_packed_sweep_biased(&wf, useed + (uint64_t)(pass + 1) * 10007ULL, (uint64_t)sw, utab, n_bins, &q_cur);
                if ((sw % 100) == 99 && q_cur != z2_packed_total_plaquette_sum(&wf)) abort();
                int64_t b_cur = (q_cur + six_V) / 2;
                if (b_cur >= 0 && (size_t)b_cur < n_bins) h_tmp[b_cur]++;
            }

            double gain = 0.80 / (1.0 + 0.25 * (double)pass);
            size_t n_sub = hi - lo + 1;
            uint8_t *vm = (uint8_t *)calloc(n_sub, sizeof(uint8_t));
            double *dw = (double *)calloc(n_sub, sizeof(double));
            for (size_t b = lo; b <= hi; ++b) {
                size_t slo = (b > lo + (size_t)smooth_r) ? (b - (size_t)smooth_r) : lo;
                size_t shi = (b + (size_t)smooth_r < hi) ? (b + (size_t)smooth_r) : hi;
                double hs = 0.0;
                for (size_t j = slo; j <= shi; ++j) hs += (double)h_tmp[j];
                double ha = hs / (double)(shi - slo + 1);
                if (ha >= 1.0) {
                    dw[b - lo] = -gain * log(ha);
                    vm[b - lo] = 1;
                }
            }
            bridge_delta_across_unvisited(dw, vm, n_sub, (size_t)(2 * smooth_r));
            double vmax = -1e300;
            for (size_t b = lo; b <= hi; ++b) {
                Vw[u][b] += dw[b - lo];
                if (Vw[u][b] > vmax) vmax = Vw[u][b];
            }
            for (size_t b = lo; b <= hi; ++b) Vw[u][b] -= vmax;
            free(dw);
            free(vm);
        }

        /* Replica exchange of Q-configurations across adjacent bias windows ONLY when both sit inside their shared overlap [w_lo[b+1], w_hi[b]]:
           because Vw is flat/identical up to an additive constant inside each window interior, Delta_log_P = (Vw[b+1][b1] - Vw[b+1][b2]) - (Vw[b][b1] - Vw[b][b2])! */
        for (size_t b = 0; b < n_bins; ++b) {
            if (b < lo) {
                double d = (double)(lo - b);
                Vw[u][b] = Vw[u][lo] - 0.03 * d * d;
            } else if (b > hi) {
                double d = (double)(b - hi);
                Vw[u][b] = Vw[u][hi] - 0.03 * d * d;
            }
        }
        build_biased_table(beta, Vw[u], n_bins, utab);
        for (int sw = 0; sw < stitch_sweeps; ++sw) {
            z2_packed_sweep_biased(&wf, useed + 700000ULL, (uint64_t)sw, utab, n_bins, &q_cur);
            if ((sw % 100) == 99 && q_cur != z2_packed_total_plaquette_sum(&wf)) abort();
            if (sw >= 200) {
                int64_t b_cur = (q_cur + six_V) / 2;
                if (b_cur >= (int64_t)lo && b_cur <= (int64_t)hi) Hw[u][b_cur]++;
            }
        }

        z2_packed_free(&wf);
        free(utab);
        free(h_tmp);
    }

    /* Stitch overlapping window free energies ln w_u(b) = ln Hw_smooth[u][b] - Vw[u][b] + offset_u */
    double **lw_win = (double **)calloc((size_t)n_win, sizeof(double *));
    uint8_t **vis_win = (uint8_t **)calloc((size_t)n_win, sizeof(uint8_t *));
    for (int u = 0; u < n_win; ++u) {
        size_t lo = w_lo[u], hi = w_hi[u];
        lw_win[u] = (double *)calloc(n_bins, sizeof(double));
        vis_win[u] = (uint8_t *)calloc(n_bins, sizeof(uint8_t));
        for (size_t b = lo; b <= hi; ++b) {
            size_t slo = (b > lo + (size_t)smooth_r) ? (b - (size_t)smooth_r) : lo;
            size_t shi = (b + (size_t)smooth_r < hi) ? (b + (size_t)smooth_r) : hi;
            double hs = 0.0;
            for (size_t j = slo; j <= shi; ++j) hs += (double)Hw[u][j];
            double ha = hs / (double)(shi - slo + 1);
            if (ha > 0.0) {
                lw_win[u][b] = log(ha) - Vw[u][b];
                vis_win[u][b] = 1;
            }
        }
    }

    double *offsets = (double *)calloc((size_t)n_win, sizeof(double));
    for (int u = 1; u < n_win; ++u) {
        size_t ov_lo = w_lo[u];
        size_t ov_hi = w_hi[u - 1];
        double sum_diff = 0.0;
        size_t cnt = 0;
        for (size_t b = ov_lo; b <= ov_hi; ++b) {
            if (vis_win[u - 1][b] && vis_win[u][b]) {
                sum_diff += (lw_win[u - 1][b] + offsets[u - 1]) - lw_win[u][b];
                cnt++;
            }
        }
        if (cnt > 0) {
            offsets[u] = sum_diff / (double)cnt;
        } else {
            /* Nearest visited boundary continuity fallback if overlap was sparse */
            size_t b_left = ov_hi;
            while (b_left > w_lo[u - 1] && !vis_win[u - 1][b_left]) b_left--;
            size_t b_right = ov_lo;
            while (b_right < w_hi[u] && !vis_win[u][b_right]) b_right++;
            offsets[u] = (lw_win[u - 1][b_left] + offsets[u - 1]) - lw_win[u][b_right];
        }
    }

    /* Ideal flat-histogram bias is V_b(b) = -ln w_stitched(b)! */
    uint8_t *vis_all = (uint8_t *)calloc(b_hi - b_lo + 1, sizeof(uint8_t));
    double *v_new = (double *)calloc(b_hi - b_lo + 1, sizeof(double));
    for (size_t b = b_lo; b <= b_hi; ++b) {
        double sum_lw = 0.0;
        int cnt = 0;
        for (int u = 0; u < n_win; ++u) {
            if (b >= w_lo[u] && b <= w_hi[u] && vis_win[u][b]) {
                sum_lw += lw_win[u][b] + offsets[u];
                cnt++;
            }
        }
        if (cnt > 0) {
            v_new[b - b_lo] = -(sum_lw / (double)cnt);
            vis_all[b - b_lo] = 1;
        } else {
            v_new[b - b_lo] = Vb[b];
        }
    }
    bridge_delta_across_unvisited(v_new, vis_all, b_hi - b_lo + 1, 0);
    for (size_t b = b_lo; b <= b_hi; ++b) Vb[b] = v_new[b - b_lo];
    clamp_vb_tails(Vb, n_bins, b_lo, b_hi);
    memcpy(Vb_prev1, Vb, n_bins * sizeof(double));
    memcpy(Vb_prev2, Vb, n_bins * sizeof(double));

    free(vis_all);
    free(v_new);
    for (int u = 0; u < n_win; ++u) {
        free(Vw[u]); free(Hw[u]); free(lw_win[u]); free(vis_win[u]);
    }
    free(w_lo); free(w_hi); free(Vw); free(Hw); free(lw_win); free(vis_win); free(offsets);
}

static void run_wang_landau_preconditioning(int L, double beta, double *Vb, size_t n_bins,
                                            size_t b_lo, size_t b_hi, size_t b_dis, size_t b_ord,
                                            int wl_sweeps_max, double ln_f_init, int preserve_prior, uint64_t seed) {
    /* Coarse-binned Wang-Landau in Q over [b_lo, b_hi] so every sweep fills the local
       free-energy well across the O(L^3) interface barrier without over-shooting to O(L^4). */
    const size_t coarse_w = (L <= 8) ? 8 : ((L <= 12) ? 24 : 64);
    const size_t n_coarse = (b_hi - b_lo) / coarse_w + 1;
    double *Vc_prior = (double *)calloc(n_coarse, sizeof(double));
    double *Vc_delta = (double *)calloc(n_coarse, sizeof(double));
    double *Vc = (double *)calloc(n_coarse, sizeof(double));
    uint64_t *Hc = (uint64_t *)calloc(n_coarse, sizeof(uint64_t));
    uint8_t *vis_c = (uint8_t *)calloc(n_coarse, sizeof(uint8_t));
    uint64_t *tab = (uint64_t *)malloc(n_bins * 7 * sizeof(uint64_t));
    if (!Vc_prior || !Vc_delta || !Vc || !Hc || !vis_c || !tab) {
        free(Vc_prior); free(Vc_delta); free(Vc); free(Hc); free(vis_c); free(tab); return;
    }

    for (size_t c = 0; c < n_coarse; ++c) {
        size_t b_rep = b_lo + c * coarse_w;
        if (b_rep > b_hi) b_rep = b_hi;
        Vc_prior[c] = Vb[b_rep];
        Vc[c] = Vb[b_rep];
    }

    const int n_wl_walk = 2; /* 1 ordered start + 1 disordered start sharing Vc */
    Z2PackedField walkers[2];
    int64_t Qw[2];
    int state[2] = {1, 0};
    int tunnelings = 0;
    int64_t six_V = 6 * (int64_t)L * L * L * L;

    for (int w = 0; w < n_wl_walk; ++w) {
        z2_packed_init(&walkers[w], L, L, L, L, (w == 0) ? 1 : -1, false);
        if (w == 1) {
            size_t n_links = 4 * walkers[w].lat.vol;
            for (size_t i = 0; i < n_links; ++i) {
                if (splitmix64_hash(seed + 333333ULL + i) & 1ULL)
                    walkers[w].bits[i >> 6] |= (1ULL << (i & 63));
                else
                    walkers[w].bits[i >> 6] &= ~(1ULL << (i & 63));
            }
        }
        Qw[w] = z2_packed_total_plaquette_sum(&walkers[w]);
    }

    size_t c_dis = (b_dis > b_lo) ? ((b_dis - b_lo) / coarse_w) : 0;
    size_t c_ord = (b_ord > b_lo) ? ((b_ord - b_lo) / coarse_w) : (n_coarse - 1);
    if (c_ord >= n_coarse) c_ord = n_coarse - 1;

    double ln_f = ln_f_init;
    const int rebuild_every = 10;

    for (int sw = 0; sw < wl_sweeps_max; ++sw) {
        if ((sw % rebuild_every) == 0) {
            for (size_t c = 0; c < n_coarse; ++c) vis_c[c] = (Hc[c] > 0) ? 1 : 0;
            /* Bridge ONLY the incremental delta across unvisited bins (linear if warm-started, cubic Hermite if cold),
               then add to Vc_prior so warm-started prior curve stays C^0/C^1 continuous without step cliffs! */
            bridge_delta_across_unvisited(Vc_delta, vis_c, n_coarse, preserve_prior ? 0 : 6);
            for (size_t c = 0; c < n_coarse; ++c) Vc[c] = Vc_prior[c] + Vc_delta[c];
            for (size_t b = b_lo; b <= b_hi; ++b) {
                double pos = (double)(b - b_lo) / (double)coarse_w;
                size_t c0 = (size_t)pos;
                if (c0 >= n_coarse - 1) {
                    Vb[b] = Vc[n_coarse - 1];
                } else {
                    double t = pos - (double)c0;
                    Vb[b] = Vc[c0] + t * (Vc[c0 + 1] - Vc[c0]);
                }
            }
            clamp_vb_tails(Vb, n_bins, b_lo, b_hi);
            build_biased_table(beta, Vb, n_bins, tab);
        }

        #pragma omp parallel for schedule(static)
        for (int w = 0; w < n_wl_walk; ++w) {
            z2_packed_sweep_biased(&walkers[w], seed + 111111ULL + (uint64_t)w * 999983ULL,
                                   (uint64_t)sw, tab, n_bins, &Qw[w]);
        }

        for (int w = 0; w < n_wl_walk; ++w) {
            int64_t b = (Qw[w] + six_V) / 2;
            if (b < (int64_t)b_lo) b = (int64_t)b_lo;
            if (b > (int64_t)b_hi) b = (int64_t)b_hi;
            size_t c = ((size_t)b - b_lo) / coarse_w;
            if (c >= n_coarse) c = n_coarse - 1;
            Vc_delta[c] -= ln_f;
            Hc[c]++;

            if ((size_t)b <= b_dis) {
                if (state[w] == 1) tunnelings++;
                state[w] = 0;
            } else if ((size_t)b >= b_ord) {
                if (state[w] == 0) tunnelings++;
                state[w] = 1;
            }
        }

        /* Check flatness over [c_dis, c_ord] every 200 sweeps */
        if ((sw % 200) == 199 && tunnelings >= 4) {
            double h_sum = 0.0, h_min = 1e300;
            size_t n_int = 0;
            for (size_t c = c_dis; c <= c_ord; ++c) {
                double h = (double)Hc[c];
                if (h < h_min) h_min = h;
                h_sum += h;
                n_int++;
            }
            double h_mean = (n_int > 0) ? (h_sum / (double)n_int) : 0.0;
            if (h_mean > 15.0 && h_min >= 0.40 * h_mean) {
                /* Commit Vc_prior + bridged Vc_delta into Vc_prior before resetting Hc for next WL stage */
                for (size_t c = 0; c < n_coarse; ++c) vis_c[c] = (Hc[c] > 0) ? 1 : 0;
                bridge_delta_across_unvisited(Vc_delta, vis_c, n_coarse, preserve_prior ? 0 : 6);
                for (size_t c = 0; c < n_coarse; ++c) {
                    Vc_prior[c] += Vc_delta[c];
                    Vc_delta[c] = 0.0;
                    Hc[c] = 0;
                }
                ln_f *= 0.5;
                if (ln_f < 0.002 && tunnelings >= 8) break;
            }
        }
    }

    /* Final sync to Vb */
    for (size_t c = 0; c < n_coarse; ++c) vis_c[c] = (Hc[c] > 0) ? 1 : 0;
    bridge_delta_across_unvisited(Vc_delta, vis_c, n_coarse, preserve_prior ? 0 : 6);
    for (size_t c = 0; c < n_coarse; ++c) Vc[c] = Vc_prior[c] + Vc_delta[c];
    for (size_t b = b_lo; b <= b_hi; ++b) {
        double pos = (double)(b - b_lo) / (double)coarse_w;
        size_t c0 = (size_t)pos;
        if (c0 >= n_coarse - 1) Vb[b] = Vc[n_coarse - 1];
        else {
            double t = pos - (double)c0;
            Vb[b] = Vc[c0] + t * (Vc[c0 + 1] - Vc[c0]);
        }
    }
    clamp_vb_tails(Vb, n_bins, b_lo, b_hi);

    for (int w = 0; w < n_wl_walk; ++w) z2_packed_free(&walkers[w]);
    free(Vc_prior);
    free(Vc_delta);
    free(Vc);
    free(Hc);
    free(vis_c);
    free(tab);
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
    int wl_sweeps = 6000;
    int n_umbrella = 1;
    uint64_t seed = 5001;
    const char *prefix = "runs/muca_L8";
    const char *branch_csv = NULL;
    const char *init_vb_csv = NULL;
    int init_vb_L = 0;
    double init_vb_beta = 0.4407;

    for (int i = 1; i + 1 < argc; i += 2) {
        if (strcmp(argv[i], "--L") == 0) L = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--beta") == 0) beta_pass = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--p-dis") == 0) p_dis = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--p-ord") == 0) p_ord = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--branch-csv") == 0) branch_csv = argv[i + 1];
        else if (strcmp(argv[i], "--init-vb-csv") == 0) init_vb_csv = argv[i + 1];
        else if (strcmp(argv[i], "--init-vb-L") == 0) init_vb_L = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--init-vb-beta") == 0) init_vb_beta = atof(argv[i + 1]);
        else if (strcmp(argv[i], "--wl-sweeps") == 0) wl_sweeps = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--pass-sweeps") == 0) pass_sweeps = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--max-passes") == 0) max_passes = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--prod-sweeps") == 0) prod_sweeps = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--discard") == 0) prod_discard = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--umbrella-windows") == 0) n_umbrella = atoi(argv[i + 1]);
        else if (strcmp(argv[i], "--seed") == 0) seed = strtoull(argv[i + 1], NULL, 10);
        else if (strcmp(argv[i], "--prefix") == 0) prefix = argv[i + 1];
    }

    if (branch_csv) {
        if (!parse_branch_csv(branch_csv, beta_pass, &p_dis, &p_ord)) {
            return 1;
        }
    }

    size_t V = (size_t)L * (size_t)L * (size_t)L * (size_t)L;
    size_t n_bins = 6 * V + 1;
    int64_t six_V = 6 * (int64_t)V;

    double sd_q = (double)six_V * sqrt(chi_over_v / (double)V);
    if (sd_q < 8.0) sd_q = 8.0;
    double q_dis = (double)six_V * p_dis;
    double q_ord = (double)six_V * p_ord;
    double q_lo = fmax(-(double)six_V, q_dis - 5.0 * sd_q);
    double q_hi = fmin((double)six_V, q_ord + 5.0 * sd_q);

    size_t b_lo = (size_t)fmax(0.0, floor((q_lo + (double)six_V) / 2.0));
    size_t b_hi = (size_t)fmin((double)(n_bins - 1), ceil((q_hi + (double)six_V) / 2.0));
    size_t b_dis = (size_t)fmax(0.0, fmin((double)(n_bins - 1), round((q_dis + (double)six_V) / 2.0)));
    size_t b_ord = (size_t)fmax(0.0, fmin((double)(n_bins - 1), round((q_ord + (double)six_V) / 2.0)));

    double *Vb = (double *)calloc(n_bins, sizeof(double));
    double *Vb_prev1 = (double *)calloc(n_bins, sizeof(double));
    double *Vb_prev2 = (double *)calloc(n_bins, sizeof(double));
    uint64_t *tab = (uint64_t *)malloc(n_bins * 7 * sizeof(uint64_t));
    uint64_t *H_pass = (uint64_t *)calloc(n_bins, sizeof(uint64_t));
    if (!Vb || !Vb_prev1 || !Vb_prev2 || !tab || !H_pass) return 1;

    double t0 = wall_sec();
    int warm_loaded = 0;
    if (init_vb_csv && init_vb_L > 0) {
        warm_loaded = load_scaled_vb_csv(init_vb_csv, init_vb_L, L, init_vb_beta, beta_pass,
                                         Vb, n_bins, six_V, b_lo, b_hi);
    }

    if (n_umbrella > 1) {
        run_windowed_muca_preconditioner(L, beta_pass, n_umbrella, 8, 2500, 4000,
                                         n_bins, six_V, b_lo, b_hi, Vb, Vb_prev1, Vb_prev2, seed);
        warm_loaded = 1;
    } else if (wl_sweeps > 0) {
        double wl_ln_f = warm_loaded ? 0.05 : 0.08;
        run_wang_landau_preconditioning(L, beta_pass, Vb, n_bins, b_lo, b_hi, b_dis, b_ord,
                                        wl_sweeps, wl_ln_f, warm_loaded, seed);
    }
    memcpy(Vb_prev1, Vb, n_bins * sizeof(double));
    memcpy(Vb_prev2, Vb, n_bins * sizeof(double));
    build_biased_table(beta_pass, Vb, n_bins, tab);

    int passes_done = 0;
    int converged = 0;
    double last_max_dVb = 0.0;
    const int smooth_r = (L <= 8) ? 16 : ((L <= 12) ? 48 : 128);

    const int n_pass_walk = GATE02_WALKERS_PER_PASS;
    Z2PackedField walkers[GATE02_WALKERS_PER_PASS];
    int64_t Qw[GATE02_WALKERS_PER_PASS];
    int walker_st[GATE02_WALKERS_PER_PASS];
    for (int w = 0; w < n_pass_walk; ++w) {
        if (!z2_packed_init(&walkers[w], L, L, L, L, (w & 1) ? 1 : -1, false)) return 1;
        if (w & 1) {
            size_t n_links = 4 * walkers[w].lat.vol;
            for (size_t i = 0; i < n_links; ++i) {
                if (splitmix64_hash(seed + (uint64_t)w * 1000003ULL + i) & 1ULL)
                    walkers[w].bits[i >> 6] |= (1ULL << (i & 63));
                else
                    walkers[w].bits[i >> 6] &= ~(1ULL << (i & 63));
            }
        }
        Qw[w] = z2_packed_total_plaquette_sum(&walkers[w]);
        walker_st[w] = (w & 1) ? 0 : 1;
    }

    for (int pass = 0; pass < max_passes; ++pass) {
        memset(H_pass, 0, n_bins * sizeof(uint64_t));

        int pass_tunnelings = 0;
        #pragma omp parallel for schedule(static) reduction(+:pass_tunnelings)
        for (int w = 0; w < n_pass_walk; ++w) {
            uint64_t wseed = seed + (uint64_t)pass * 10000ULL + (uint64_t)w * 999983ULL;
            int st = walker_st[w];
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
                    if ((size_t)b <= b_dis) {
                        if (st == 1) pass_tunnelings++;
                        st = 0;
                    } else if ((size_t)b >= b_ord) {
                        if (st == 0) pass_tunnelings++;
                        st = 1;
                    }
                }
            }
            walker_st[w] = st;
        }

        memcpy(Vb_prev2, Vb_prev1, n_bins * sizeof(double));
        memcpy(Vb_prev1, Vb, n_bins * sizeof(double));

        /* Robbins-Monro damped Berg-Neuhaus update (or constant gain 0.85 when warm-started to flatten residual basin) */
        double step_gain = warm_loaded ? (0.85 / (1.0 + 0.15 * (double)pass)) : (0.75 / (1.0 + 0.35 * (double)pass));
        size_t n_win = b_hi - b_lo + 1;
        uint8_t *vis_mask = (uint8_t *)calloc(n_win, sizeof(uint8_t));
        double *delta_win = (double *)calloc(n_win, sizeof(double));
        for (size_t b = b_lo; b <= b_hi; ++b) {
            size_t lo = (b > b_lo + (size_t)smooth_r) ? (b - (size_t)smooth_r) : b_lo;
            size_t hi = (b + (size_t)smooth_r < b_hi) ? (b + (size_t)smooth_r) : b_hi;
            double h_sum = 0.0;
            for (size_t j = lo; j <= hi; ++j) h_sum += (double)H_pass[j];
            double h_avg = h_sum / (double)(hi - lo + 1);
            if (h_avg >= 1.0) {
                delta_win[b - b_lo] = -step_gain * log(h_avg);
                vis_mask[b - b_lo] = 1;
            }
        }
        bridge_delta_across_unvisited(delta_win, vis_mask, n_win, warm_loaded ? 0 : (size_t)(2 * smooth_r));
        for (size_t b = b_lo; b <= b_hi; ++b) {
            Vb[b] += delta_win[b - b_lo];
        }
        free(delta_win);
        free(vis_mask);
        clamp_vb_tails(Vb, n_bins, b_lo, b_hi);

        double vmin = 1e300, vmax = -1e300, mean_shift = 0.0;
        size_t n_int = b_ord - b_dis + 1;
        for (size_t b = b_dis; b <= b_ord; ++b) {
            if (Vb[b] < vmin) vmin = Vb[b];
            if (Vb[b] > vmax) vmax = Vb[b];
            mean_shift += (Vb[b] - Vb_prev1[b]);
        }
        mean_shift /= (double)n_int;
        double max_diff = 0.0;
        for (size_t b = b_dis; b <= b_ord; ++b) {
            double df = fabs((Vb[b] - Vb_prev1[b]) - mean_shift);
            if (df > max_diff) max_diff = df;
        }
        last_max_dVb = max_diff;

        build_biased_table(beta_pass, Vb, n_bins, tab);
        passes_done = pass + 1;
        double range = vmax - vmin;
        if (passes_done >= GATE02_MIN_BIAS_PASSES && pass_tunnelings >= n_pass_walk &&
            range > 0.0 && max_diff < GATE02_BIAS_CONV_REL * range) {
            converged = 1;
            break;
        }
    }
    for (int w = 0; w < n_pass_walk; ++w) z2_packed_free(&walkers[w]);

    /* Production with strictly frozen Vb (exact detailed balance on biased ensemble).
       When n_umbrella > 1, we use MUCA-REWHAM (Replica-Exchange Windowed Multicanonical):
       n_win overlapping frozen-bias windows coupled by exact Metropolis configuration swaps every sweep,
       recording the 8 walkers' continuous Q trajectories across the full barrier and the exact WHAM Vb_eff! */
    const int n_walk = GATE02_PROD_WALKERS;
    uint64_t *H_prod = (uint64_t *)calloc((size_t)n_walk * n_bins, sizeof(uint64_t));
    int64_t *Q_series = (int64_t *)malloc((size_t)n_walk * (size_t)prod_sweeps * sizeof(int64_t));
    if (!H_prod || !Q_series) return 1;

    if (n_umbrella <= 1) {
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
    } else {
        /* MUCA-REWHAM production: n_rep = max(n_umbrella, n_walk) replicas on overlapping frozen sub-windows of Vb */
        int n_rep = (n_umbrella >= n_walk) ? n_umbrella : n_walk;
        if (n_rep > 48) n_rep = 48;
        double total_span = (double)(b_hi - b_lo);
        double win_w = total_span / (1.0 + 0.35 * (double)(n_rep - 1));
        size_t w_lo[48], w_hi[48];
        double *Vw[48];
        uint64_t *utab[48];
        Z2PackedField reps[48];
        int64_t rQ[48];
        int rep_slot[48]; /* which window slot each replica currently occupies */

        for (int u = 0; u < n_rep; ++u) {
            size_t lo = b_lo + (size_t)llround(0.35 * (double)u * win_w);
            size_t hi = (u == n_rep - 1) ? b_hi : (lo + (size_t)llround(win_w));
            if (hi > b_hi) hi = b_hi;
            w_lo[u] = lo;
            w_hi[u] = hi;
            Vw[u] = (double *)malloc(n_bins * sizeof(double));
            utab[u] = (uint64_t *)malloc(n_bins * 7 * sizeof(uint64_t));
            for (size_t b = 0; b < n_bins; ++b) {
                if (b < lo) {
                    double d = (double)(lo - b) / fmax(8.0, 0.015 * win_w);
                    Vw[u][b] = Vb[lo] - 4.0 * d * d;
                } else if (b > hi) {
                    double d = (double)(b - hi) / fmax(8.0, 0.015 * win_w);
                    Vw[u][b] = Vb[hi] - 4.0 * d * d;
                } else {
                    Vw[u][b] = Vb[b];
                }
            }
            build_biased_table(beta_pass, Vw[u], n_bins, utab[u]);

            z2_packed_init(&reps[u], L, L, L, L, 1, false);
            size_t b_tgt_u = (w_lo[u] + w_hi[u]) / 2;
            double p_tgt_u = (2.0 * (double)b_tgt_u - (double)six_V) / (double)six_V;
            init_subvolume_droplet_or_slab(&reps[u], p_tgt_u, seed + 777777ULL + (uint64_t)u * 1000003ULL);
            rQ[u] = z2_packed_total_plaquette_sum(&reps[u]);
            rep_slot[u] = u;
        }

        /* Steer each replica firmly into its initial window [w_lo[r], w_hi[r]] before production */
        #pragma omp parallel for schedule(static)
        for (int r = 0; r < n_rep; ++r) {
            size_t b_tgt = (w_lo[r] + w_hi[r]) / 2;
            double *vs = (double *)malloc(n_bins * sizeof(double));
            uint64_t *st_tab = (uint64_t *)malloc(n_bins * 7 * sizeof(uint64_t));
            for (size_t b = 0; b < n_bins; ++b) {
                double db = (double)b - (double)b_tgt;
                vs[b] = Vb[b] - 0.02 * db * db;
            }
            build_biased_table(beta_pass, vs, n_bins, st_tab);
            free(vs);
            uint64_t rseed = seed + 810000ULL + (uint64_t)r * 999983ULL;
            for (int sw = 0; sw < 2000; ++sw) {
                z2_packed_sweep_biased(&reps[r], rseed, (uint64_t)sw, st_tab, n_bins, &rQ[r]);
                int64_t bc = (rQ[r] + six_V) / 2;
                if (bc >= (int64_t)w_lo[r] && bc <= (int64_t)w_hi[r] && sw >= 300) break;
            }
            free(st_tab);
        }

        uint64_t *H_slot = (uint64_t *)calloc((size_t)n_rep * n_bins, sizeof(uint64_t));
        uint64_t re_swaps_acc = 0, re_swaps_att = 0;
        uint64_t pair_att[48] = {0}, pair_acc[48] = {0};
        int slot_rt_state[48];
        int slot_round_trips = 0, slot_mid_crossings = 0;
        int slot_mid_state[48];
        for (int r = 0; r < n_rep; ++r) {
            slot_rt_state[r] = (rep_slot[r] == 0) ? 0 : ((rep_slot[r] == n_rep - 1) ? 1 : -1);
            slot_mid_state[r] = (rep_slot[r] < n_rep / 3) ? 0 : ((rep_slot[r] >= (2 * n_rep) / 3) ? 1 : -1);
        }

        for (int sw = 0; sw < prod_sweeps; ++sw) {
            #pragma omp parallel for schedule(static)
            for (int r = 0; r < n_rep; ++r) {
                int u = rep_slot[r];
                uint64_t rseed = seed + 900000ULL + (uint64_t)r * 999983ULL;
                z2_packed_sweep_biased(&reps[r], rseed, (uint64_t)sw, utab[u], n_bins, &rQ[r]);
                if ((sw % 200) == 199 && rQ[r] != z2_packed_total_plaquette_sum(&reps[r])) abort();
            }

            /* Exact Metropolis window-exchange between adjacent windows u and u+1 */
            int parity = sw & 1;
            for (int u = parity; u + 1 < n_rep; u += 2) {
                int r1 = -1, r2 = -1;
                for (int r = 0; r < n_rep; ++r) {
                    if (rep_slot[r] == u) r1 = r;
                    else if (rep_slot[r] == u + 1) r2 = r;
                }
                if (r1 >= 0 && r2 >= 0) {
                    int64_t b1 = (rQ[r1] + six_V) / 2;
                    int64_t b2 = (rQ[r2] + six_V) / 2;
                    if (b1 < 0) b1 = 0;
                    if ((size_t)b1 >= n_bins) b1 = (int64_t)(n_bins - 1);
                    if (b2 < 0) b2 = 0;
                    if ((size_t)b2 >= n_bins) b2 = (int64_t)(n_bins - 1);
                    double log_acc = (Vw[u][(size_t)b2] + Vw[u + 1][(size_t)b1])
                                   - (Vw[u][(size_t)b1] + Vw[u + 1][(size_t)b2]);
                    if (sw >= prod_discard) { re_swaps_att++; pair_att[u]++; }
                    uint64_t rw = lattice_rng_word(seed + 555555ULL, (uint64_t)sw, 77, (uint64_t)u);
                    double ur = (double)(rw >> 11) * (1.0 / 9007199254740992.0);
                    if (log_acc >= 0.0 || log(ur + 1e-300) < log_acc) {
                        rep_slot[r1] = u + 1;
                        rep_slot[r2] = u;
                        if (sw >= prod_discard) { re_swaps_acc++; pair_acc[u]++; }
                    }
                }
            }
            if (sw >= prod_discard) {
                for (int r = 0; r < n_rep; ++r) {
                    int u = rep_slot[r];
                    if (u == 0) {
                        if (slot_rt_state[r] == 1) slot_round_trips++;
                        slot_rt_state[r] = 0;
                    } else if (u == n_rep - 1) {
                        if (slot_rt_state[r] == 0) slot_round_trips++;
                        slot_rt_state[r] = 1;
                    }
                    if (u < n_rep / 3) {
                        if (slot_mid_state[r] == 1) slot_mid_crossings++;
                        slot_mid_state[r] = 0;
                    } else if (u >= (2 * n_rep) / 3) {
                        if (slot_mid_state[r] == 0) slot_mid_crossings++;
                        slot_mid_state[r] = 1;
                    }
                }
            }

            /* Record n_walk tracked replicas in Q_series and all n_rep replicas (grouped into n_walk independent subsets
               or per-replica if n_rep == n_walk) into H_prod & H_slot */
            for (int w = 0; w < n_walk; ++w) {
                int r_track = (w * n_rep) / n_walk;
                Q_series[(size_t)w * (size_t)prod_sweeps + (size_t)sw] = rQ[r_track];
            }
            if (sw >= prod_discard) {
                int eff_len = prod_sweeps - prod_discard;
                int w_time_blk = ((sw - prod_discard) * n_walk) / eff_len;
                if (w_time_blk < 0) w_time_blk = 0;
                if (w_time_blk >= n_walk) w_time_blk = n_walk - 1;
                for (int r = 0; r < n_rep; ++r) {
                    int u = rep_slot[r];
                    int64_t b = (rQ[r] + six_V) / 2;
                    if (b >= 0 && (size_t)b < n_bins) {
                        H_slot[(size_t)u * n_bins + (size_t)b]++;
                        /* Partition into n_walk contiguous time blocks across ALL n_rep windows so every H_w
                           is a full-spectrum WHAM block estimate across [b_lo, b_hi]! */
                        H_prod[(size_t)w_time_blk * n_bins + (size_t)b]++;
                    }
                }
            }
        }

        /* Exact WHAM self-consistent free-energy solve across the n_rep frozen-bias windows:
           w(b) = H_pooled(b) / sum_u N_u * exp(Vw[u][b] - f_u),  e^{f_u} = sum_b w(b) * exp(Vw[u][b])
           => Vb_eff(b) = ln( sum_u N_u * exp(Vw[u][b] - f_u) ) up to a global constant! */
        double N_u[48] = {0};
        double f_u[48] = {0};
        for (int u = 0; u < n_rep; ++u) {
            uint64_t s = 0;
            for (size_t b = 0; b < n_bins; ++b) s += H_slot[(size_t)u * n_bins + b];
            N_u[u] = (double)s;
        }
        double *ln_H_tot = (double *)malloc(n_bins * sizeof(double));
        uint8_t *has_H = (uint8_t *)calloc(n_bins, sizeof(uint8_t));
        for (size_t b = 0; b < n_bins; ++b) {
            uint64_t ht = 0;
            for (int u = 0; u < n_rep; ++u) ht += H_slot[(size_t)u * n_bins + b];
            if (ht > 0) {
                has_H[b] = 1;
                ln_H_tot[b] = log((double)ht);
            }
        }
        for (int iter = 0; iter < 300; ++iter) {
            double f_new[48];
            for (int u = 0; u < n_rep; ++u) {
                double m_max = -1e300;
                /* Evaluate ln_w(b) + Vw[u][b] across visited bins */
                for (size_t b = b_lo; b <= b_hi; ++b) {
                    if (!has_H[b]) continue;
                    double dm = -1e300;
                    for (int v = 0; v < n_rep; ++v) {
                        if (N_u[v] <= 0.0) continue;
                        double t = log(N_u[v]) + Vw[v][b] - f_u[v];
                        if (t > dm) dm = t;
                    }
                    double ds = 0.0;
                    for (int v = 0; v < n_rep; ++v) {
                        if (N_u[v] <= 0.0) continue;
                        ds += exp(log(N_u[v]) + Vw[v][b] - f_u[v] - dm);
                    }
                    double lw = ln_H_tot[b] - (dm + log(ds));
                    double val = lw + Vw[u][b];
                    if (val > m_max) m_max = val;
                }
                double s_exp = 0.0;
                for (size_t b = b_lo; b <= b_hi; ++b) {
                    if (!has_H[b]) continue;
                    double dm = -1e300;
                    for (int v = 0; v < n_rep; ++v) {
                        if (N_u[v] <= 0.0) continue;
                        double t = log(N_u[v]) + Vw[v][b] - f_u[v];
                        if (t > dm) dm = t;
                    }
                    double ds = 0.0;
                    for (int v = 0; v < n_rep; ++v) {
                        if (N_u[v] <= 0.0) continue;
                        ds += exp(log(N_u[v]) + Vw[v][b] - f_u[v] - dm);
                    }
                    double lw = ln_H_tot[b] - (dm + log(ds));
                    s_exp += exp(lw + Vw[u][b] - m_max);
                }
                f_new[u] = m_max + log(fmax(1e-300, s_exp));
            }
            double shift0 = f_new[0];
            double max_df = 0.0;
            for (int u = 0; u < n_rep; ++u) {
                f_new[u] -= shift0;
                double df = fabs(f_new[u] - f_u[u]);
                if (df > max_df) max_df = df;
                f_u[u] = f_new[u];
            }
            if (max_df < 1e-9) break;
        }

        /* Write exact WHAM effective bias Vb_eff(b) = ln( sum_u N_u * exp(Vw[u][b] - f_u) )
           (and propagate Vb_prev1/prev2 perturbation shifts for bias_systematic) */
        for (size_t b = b_lo; b <= b_hi; ++b) {
            double d1 = Vb_prev1[b] - Vb[b];
            double d2 = Vb_prev2[b] - Vb[b];
            double dm = -1e300;
            for (int v = 0; v < n_rep; ++v) {
                if (N_u[v] <= 0.0) continue;
                double t = log(N_u[v]) + Vw[v][b] - f_u[v];
                if (t > dm) dm = t;
            }
            double ds = 0.0;
            for (int v = 0; v < n_rep; ++v) {
                if (N_u[v] <= 0.0) continue;
                ds += exp(log(N_u[v]) + Vw[v][b] - f_u[v] - dm);
            }
            Vb[b] = dm + log(ds);
            Vb_prev1[b] = Vb[b] + d1;
            Vb_prev2[b] = Vb[b] + d2;
        }
        clamp_vb_tails(Vb, n_bins, b_lo, b_hi);
        clamp_vb_tails(Vb_prev1, n_bins, b_lo, b_hi);
        clamp_vb_tails(Vb_prev2, n_bins, b_lo, b_hi);

        char meta_path[256];
        snprintf(meta_path, sizeof(meta_path), "%s_rewham.json", prefix);
        FILE *mf = fopen(meta_path, "w");
        if (mf) {
            double sw_rate = re_swaps_att > 0 ? ((double)re_swaps_acc / (double)re_swaps_att) : 0.0;
            fprintf(mf, "{\n  \"mode\": \"MUCA_REWHAM\",\n  \"n_windows\": %d,\n  \"swap_attempts\": %llu,\n  \"swap_accepts\": %llu,\n  \"swap_accept_rate\": %.6f,\n  \"slot_round_trips\": %d,\n  \"slot_mid_crossings\": %d,\n  \"pair_accept_rates\": [",
                    n_rep, (unsigned long long)re_swaps_att, (unsigned long long)re_swaps_acc, sw_rate, slot_round_trips, slot_mid_crossings);
            for (int u = 0; u + 1 < n_rep; ++u) {
                double pr = pair_att[u] > 0 ? ((double)pair_acc[u] / (double)pair_att[u]) : 0.0;
                fprintf(mf, "%s%.6f", (u == 0) ? "" : ", ", pr);
            }
            fprintf(mf, "]\n}\n");
            fclose(mf);
        }
        printf("z2_muca(REWHAM): L=%d n_win=%d swap_acc=%.3f\n",
               L, n_rep, re_swaps_att > 0 ? ((double)re_swaps_acc / (double)re_swaps_att) : 0.0);

        free(ln_H_tot);
        free(has_H);
        free(H_slot);
        for (int u = 0; u < n_rep; ++u) {
            z2_packed_free(&reps[u]);
            free(Vw[u]);
            free(utab[u]);
        }
    }

    char h_path[256], q_path[256];
    snprintf(h_path, sizeof(h_path), "%s_H.csv", prefix);
    snprintf(q_path, sizeof(q_path), "%s_Q.csv", prefix);

    FILE *fh = fopen(h_path, "w");
    if (fh) {
        fprintf(fh, "bin,Q,Vb,Vb_prev1,Vb_prev2,H_pooled");
        for (int w = 0; w < n_walk; ++w) fprintf(fh, ",H%d", w);
        fprintf(fh, "\n");
        for (size_t b = 0; b < n_bins; ++b) {
            uint64_t hp = 0;
            for (int w = 0; w < n_walk; ++w) hp += H_prod[(size_t)w * n_bins + b];
            /* Save all visited bins plus full [b_lo, b_hi] window so warm-start interpolation has full Vb curve */
            if (hp == 0 && (b < b_lo || b > b_hi)) continue;
            int64_t Q = 2 * (int64_t)b - six_V;
            fprintf(fh, "%zu,%lld,%.8f,%.8f,%.8f,%llu",
                    b, (long long)Q, Vb[b], Vb_prev1[b], Vb_prev2[b], (unsigned long long)hp);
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
    size_t b_mid = (b_dis + b_ord) / 2;
    double barrier_h = Vb[b_mid] - 0.5 * (Vb[b_dis] + Vb[b_ord]);
    printf("z2_muca: L=%d beta=%.5f p=[%.4f,%.4f] barrier_dVb=%.2f passes=%d converged=%d max_dVb=%.4f prod=%dx%d wall_sec=%.3f out=%s\n",
           L, beta_pass, p_dis, p_ord, barrier_h, passes_done, converged, last_max_dVb, n_walk, prod_sweeps, elapsed, h_path);

    free(Vb);
    free(Vb_prev1);
    free(Vb_prev2);
    free(tab);
    free(H_pass);
    free(H_prod);
    free(Q_series);
    return 0;
}
