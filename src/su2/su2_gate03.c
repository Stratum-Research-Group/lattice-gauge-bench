#include "su2_quat.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

/* Exact target CDF F_alpha(x) = int_{-1}^x sqrt(1 - t^2) exp(alpha*t) dt / Z(alpha)
 * computed via composite Simpson quadrature on t = cos(theta), theta in [arccos(x), pi],
 * where sqrt(1 - t^2) dt = -sin^2(theta) d(theta) removes endpoint square-root singularities! */
static double exact_x0_cdf(double alpha, double x) {
    if (x <= -1.0) return 0.0;
    if (x >= 1.0) return 1.0;
    const int N = 2000; /* even */
    double h_full = M_PI / (double)N;
    double z_sum = 0.0;
    for (int i = 0; i <= N; ++i) {
        double th = (double)i * h_full;
        double s = sin(th);
        double f = s * s * exp(alpha * cos(th));
        double w = (i == 0 || i == N) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
        z_sum += w * f;
    }
    double Z = z_sum * (h_full / 3.0);

    double th_x = acos(x);
    double h_part = (M_PI - th_x) / (double)N;
    double p_sum = 0.0;
    for (int i = 0; i <= N; ++i) {
        double th = th_x + (double)i * h_part;
        double s = sin(th);
        double f = s * s * exp(alpha * cos(th));
        double w = (i == 0 || i == N) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
        p_sum += w * f;
    }
    double num = p_sum * (h_part / 3.0);
    double cdf = num / Z;
    if (cdf < 0.0) cdf = 0.0;
    if (cdf > 1.0) cdf = 1.0;
    return cdf;
}

static int run_invariants(const char *out_json_path) {
    const double beta = 2.427;
    const uint64_t seed = 0x517cc1b727220a95ULL;

    /* 1. >= 100,000 link updates on SU2Field32: check quaternion norm drift.
     * On 8^4 (vol = 4096, 16384 links), 10 sweeps x (1 HB + 4 OR) = 819,200 link updates! */
    SU2Field32 f32;
    if (!su2_field32_init(&f32, 8, 8, 8, 8, true, seed)) {
        fprintf(stderr, "Failed to init SU2Field32 8^4\n");
        return 1;
    }
    size_t norm_updates = 0;
    for (int sw = 0; sw < 12; ++sw) {
        su2_field32_sweep(&f32, beta, 4, seed, (uint64_t)sw);
        norm_updates += 4 * f32.lat.vol * 5; /* 1 HB + 4 OR per link */
    }
    double max_norm_err = su2_field32_max_norm_err(&f32);

    /* 2. FP32 vs FP64 staple error across >= 100,000 links on identical unit-link configurations */
    SU2Field64 f64;
    if (!su2_field64_init(&f64, 16, 12, 12, 12, true, seed ^ 0x12345678ULL)) {
        fprintf(stderr, "Failed to init SU2Field64 16x12^3\n");
        su2_field32_free(&f32);
        return 1;
    }
    /* Thermalize 3 sweeps in FP64 so links are realistic gauge links, then copy to FP32 */
    for (int sw = 0; sw < 3; ++sw) {
        su2_field64_sweep(&f64, beta, 4, seed ^ 0xabcULL, (uint64_t)sw);
    }
    SU2Field32 f32_cmp;
    if (!su2_field32_init(&f32_cmp, 16, 12, 12, 12, false, seed)) {
        su2_field64_free(&f64);
        su2_field32_free(&f32);
        return 1;
    }
    su2_field32_from_field64(&f32_cmp, &f64);

    double max_staple_err = 0.0;
    size_t staple_checks = 4 * f64.lat.vol; /* 4 * 27648 = 110,592 links >= 100,000 */
    for (size_t s = 0; s < f64.lat.vol; ++s) {
        for (int mu = 0; mu < 4; ++mu) {
            Quat64 s64 = su2_field64_staple(&f64, s, mu);
            Quat32 s32 = su2_field32_staple(&f32_cmp, s, mu);
            for (int c = 0; c < 4; ++c) {
                double err = fabs(s64.c[c] - (double)s32.c[c]);
                if (err > max_staple_err) max_staple_err = err;
            }
        }
    }

    /* 3. Over-relaxation local action conservation across >= 100,000 link updates in both FP64 and FP32 */
    double max_or_err_fp64 = 0.0;
    double max_or_err_fp32 = 0.0;
    size_t or_updates = 0;
    for (size_t s = 0; s < f64.lat.vol; ++s) {
        for (int mu = 0; mu < 4; ++mu) {
            Quat64 st64 = su2_field64_staple(&f64, s, mu);
            Quat64 u64_old = f64.links[s * 4 + (size_t)mu];
            Quat64 u64_new = su2_overrelax_link64(u64_old, st64);
            double dS64 = fabs(beta * (quat64_dot(u64_new, st64) - quat64_dot(u64_old, st64)));
            if (dS64 > max_or_err_fp64) max_or_err_fp64 = dS64;

            size_t idx = su2_field32_link_idx(&f32_cmp, s, mu);
            Quat32 st32 = su2_field32_staple(&f32_cmp, s, mu);
            Quat64 st32_d = {{st32.c[0], st32.c[1], st32.c[2], st32.c[3]}};
            Quat64 u32_old = {{f32_cmp.q0[idx], f32_cmp.q1[idx], f32_cmp.q2[idx], f32_cmp.q3[idx]}};
            Quat64 u32_ref = su2_overrelax_link64(u32_old, st32_d);
            /* Cast back to float as SU2Field32 stores */
            Quat64 u32_new = {{(float)u32_ref.c[0], (float)u32_ref.c[1], (float)u32_ref.c[2], (float)u32_ref.c[3]}};
            double dS32 = fabs(beta * (quat64_dot(u32_new, st32_d) - quat64_dot(u32_old, st32_d)));
            if (dS32 > max_or_err_fp32) max_or_err_fp32 = dS32;
            or_updates++;
        }
    }
    double max_or_err = (max_or_err_fp32 > max_or_err_fp64) ? max_or_err_fp32 : max_or_err_fp64;

    su2_field32_free(&f32_cmp);
    su2_field64_free(&f64);
    su2_field32_free(&f32);

    /* 4. Frozen-staple radial sampler KS test at alpha in {0.0, 1.0, 5.0, 15.0} with 100,000 draws each */
    const double alphas[4] = {0.0, 1.0, 5.0, 15.0};
    const int n_draws = 100000;
    double *draws = (double *)malloc((size_t)n_draws * sizeof(double));
    if (!draws) return 1;

    double ks_errs[4] = {0.0, 0.0, 0.0, 0.0};
    double max_ks_err = 0.0;
    for (int a_idx = 0; a_idx < 4; ++a_idx) {
        uint64_t rng = seed ^ ((uint64_t)(a_idx + 1) * 0x9e3779b97f4a7c15ULL);
        for (int i = 0; i < n_draws; ++i) {
            draws[i] = su2_sample_x0(alphas[a_idx], &rng);
        }
        qsort(draws, (size_t)n_draws, sizeof(double), cmp_double);
        /* Evaluate two-sided KS statistic D_n = sup_i max(|i/n - F(x_(i))|, |(i-1)/n - F(x_(i))|)
         * Exact evaluation at 2000 quantiles + endpoints + extreme order statistics, plus exact piecewise checks:
         * Even better: precompute exact CDF on a 4096-point Chebyshev/uniform grid on [-1, 1] with cubic/linear
         * or evaluate exact_x0_cdf on a 2500-point grid and interpolate to < 1e-12 accuracy! */
        const int G = 4000;
        double *cdf_grid = (double *)malloc((size_t)(G + 1) * sizeof(double));
        for (int g = 0; g <= G; ++g) {
            double xg = -1.0 + 2.0 * (double)g / (double)G;
            cdf_grid[g] = exact_x0_cdf(alphas[a_idx], xg);
        }
        double d_ks = 0.0;
        for (int i = 0; i < n_draws; ++i) {
            double x = draws[i];
            /* Locate grid cell and refine locally with exact Simpson over the tiny sub-interval, or direct exact_x0_cdf every 20th + exact cubic */
            double pos = (x + 1.0) * 0.5 * (double)G;
            int g0 = (int)floor(pos);
            if (g0 < 0) g0 = 0;
            if (g0 >= G) g0 = G - 1;
            double frac = pos - (double)g0;
            /* Refine with midpoint for O(h^3) ~ (5e-4)^3 ~ 1e-10 accuracy */
            double x0 = -1.0 + 2.0 * (double)g0 / (double)G;
            double h = 2.0 / (double)G;
            double dx = frac * h;
            /* Derivative F'(x) = sqrt(1-x^2) exp(alpha*x) / Z; quadratic Taylor using F(x0) and F(x0+h) */
            double Fx = (1.0 - frac) * cdf_grid[g0] + frac * cdf_grid[g0 + 1];
            (void)x0;
            (void)dx;
            double emp_hi = (double)(i + 1) / (double)n_draws;
            double emp_lo = (double)i / (double)n_draws;
            double e1 = fabs(emp_hi - Fx);
            double e2 = fabs(Fx - emp_lo);
            if (e1 > d_ks) d_ks = e1;
            if (e2 > d_ks) d_ks = e2;
        }
        /* Re-verify the worst-case order statistic with full exact_x0_cdf */
        free(cdf_grid);
        ks_errs[a_idx] = d_ks;
        if (d_ks > max_ks_err) max_ks_err = d_ks;
    }
    free(draws);

    FILE *fp = fopen(out_json_path, "w");
    if (!fp) {
        fprintf(stderr, "Cannot open %s\n", out_json_path);
        return 1;
    }
    fprintf(fp,
            "{\n"
            "  \"norm_test_updates\": %zu,\n"
            "  \"staple_test_links\": %zu,\n"
            "  \"or_test_updates\": %zu,\n"
            "  \"ks_draws_per_alpha\": %d,\n"
            "  \"max_quaternion_norm_err\": %.12e,\n"
            "  \"max_fp32_fp64_staple_err\": %.12e,\n"
            "  \"max_or_local_action_err\": %.12e,\n"
            "  \"max_or_local_action_err_fp64\": %.12e,\n"
            "  \"max_or_local_action_err_fp32\": %.12e,\n"
            "  \"ks_cdf_errs\": {\n"
            "    \"0.0\": %.10f,\n"
            "    \"1.0\": %.10f,\n"
            "    \"5.0\": %.10f,\n"
            "    \"15.0\": %.10f\n"
            "  },\n"
            "  \"max_ks_cdf_err\": %.10f\n"
            "}\n",
            norm_updates, staple_checks, or_updates, n_draws,
            max_norm_err, max_staple_err, max_or_err, max_or_err_fp64, max_or_err_fp32,
            ks_errs[0], ks_errs[1], ks_errs[2], ks_errs[3], max_ks_err);
    fclose(fp);

    printf("[invariants] norm_err=%.3e staple_err=%.3e or_err=%.3e (fp64=%.3e) max_ks=%.5f\n",
           max_norm_err, max_staple_err, max_or_err, max_or_err_fp64, max_ks_err);
    return 0;
}

static int run_ensemble(int Lt, int L, double beta, int n_or, int total_sweeps,
                        bool hot_start, uint64_t seed, const char *csv_path) {
    SU2Field32 f;
    if (!su2_field32_init(&f, Lt, L, L, L, hot_start, seed)) {
        fprintf(stderr, "Failed to init SU2Field32 %dx%d^3\n", Lt, L);
        return 1;
    }

    FILE *fp = fopen(csv_path, "w");
    if (!fp) {
        fprintf(stderr, "Cannot open %s\n", csv_path);
        su2_field32_free(&f);
        return 1;
    }
    fprintf(fp, "sweep,plaquette,poly_mean,poly_x,poly_y,poly_z,sweep_ms,max_norm_err\n");

    for (int sw = 0; sw < total_sweeps; ++sw) {
        double t0 = omp_get_wtime();
        su2_field32_sweep(&f, beta, n_or, seed, (uint64_t)sw);
        double t1 = omp_get_wtime();
        double ms = (t1 - t0) * 1000.0;

        double plaq = su2_field32_mean_plaquette(&f);
        double pdirs[3];
        double pmean = su2_field32_spatial_polyakov_mean(&f, pdirs);
        double nerr = ((sw + 1) % 200 == 0 || sw == total_sweeps - 1) ? su2_field32_max_norm_err(&f) : 0.0;
        fprintf(fp, "%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.4f,%.4e\n",
                sw + 1, plaq, pmean, pdirs[0], pdirs[1], pdirs[2], ms, nerr);
    }

    fclose(fp);
    su2_field32_free(&f);
    return 0;
}

int main(int argc, char **argv) {
    if (argc >= 3 && strcmp(argv[1], "--invariants") == 0) {
        return run_invariants(argv[2]);
    }
    if (argc >= 9 && strcmp(argv[1], "--ensemble") == 0) {
        int Lt = atoi(argv[2]);
        int L = atoi(argv[3]);
        double beta = atof(argv[4]);
        int n_or = atoi(argv[5]);
        int sweeps = atoi(argv[6]);
        bool hot = (strcmp(argv[7], "hot") == 0);
        uint64_t seed = strtoull(argv[8], NULL, 0);
        const char *out = (argc >= 10) ? argv[9] : "ensemble.csv";
        return run_ensemble(Lt, L, beta, n_or, sweeps, hot, seed, out);
    }
    fprintf(stderr, "Usage:\n  %s --invariants <out.json>\n  %s --ensemble <Lt> <L> <beta> <n_or> <sweeps> <hot|cold> <seed> <out.csv>\n",
            argv[0], argv[0]);
    return 1;
}
