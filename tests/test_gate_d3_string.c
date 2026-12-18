#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "../src/su2/su2_quat.h"

/* 3D SU(2) convention:
 *   S = beta * sum_p (1 - 1/2 Re Tr U_p),  beta = 4 / (a * g3^2)
 *   => sqrt(sigma) / g3^2 = (beta / 4) * (a * sqrt(sigma))
 * Pre-registered expectation at beta = 6.0 (Teper 1998, PRD 59, 014512):
 *   sqrt(sigma)/g3^2 = 0.3353(18)  =>  a*sqrt(sigma) ~ 0.2235
 */
int main(void) {
    const int Lt = 16, L = 16;
    const int L_box[3] = {Lt, L, L};
    const double beta = 6.0;
    const int n_burn = 400;
    const int n_meas = 2000;

    SU2Field32 f;
    if (!su2_field32_init_nd(&f, L_box, 3, false, 6001)) {
        fprintf(stderr, "Failed to init D=3 16x16x16\n");
        return 1;
    }

    for (int sw = 0; sw < n_burn; ++sw) {
        su2_field32_sweep(&f, beta, 4, 6002, (uint64_t)sw);
    }

    double sum_p = 0.0, sum_p2 = 0.0;
    double corr[16];
    for (int dt = 0; dt < Lt; ++dt) corr[dt] = 0.0;

    double *px = (double *)malloc((size_t)Lt * sizeof(double));
    double *py = (double *)malloc((size_t)Lt * sizeof(double));

    for (int m = 0; m < n_meas; ++m) {
        su2_field32_sweep(&f, beta, 4, 6002, (uint64_t)(n_burn + m));
        double p = su2_field32_mean_plaquette(&f);
        sum_p += p;
        sum_p2 += p * p;

        /* Measure zero-momentum spatial Polyakov loops P_x(t), P_y(t) */
        for (int t = 0; t < Lt; ++t) {
            double sx = 0.0, sy = 0.0;
            for (int y = 0; y < L; ++y) {
                Quat64 prod = quat64_unit();
                for (int x = 0; x < L; ++x) {
                    int c[3] = {t, x, y};
                    size_t s = lattice_nd_site_idx(&f.lat, c);
                    size_t idx = su2_field32_link_idx(&f, s, 1);
                    Quat64 u = {{f.q0[idx], f.q1[idx], f.q2[idx], f.q3[idx]}};
                    prod = quat64_mul(prod, u);
                }
                sx += prod.c[0];
            }
            for (int x = 0; x < L; ++x) {
                Quat64 prod = quat64_unit();
                for (int y = 0; y < L; ++y) {
                    int c[3] = {t, x, y};
                    size_t s = lattice_nd_site_idx(&f.lat, c);
                    size_t idx = su2_field32_link_idx(&f, s, 2);
                    Quat64 u = {{f.q0[idx], f.q1[idx], f.q2[idx], f.q3[idx]}};
                    prod = quat64_mul(prod, u);
                }
                sy += prod.c[0];
            }
            px[t] = sx / (double)L;
            py[t] = sy / (double)L;
        }
        for (int dt = 0; dt < Lt; ++dt) {
            double csum = 0.0;
            for (int t = 0; t < Lt; ++t) {
                int t2 = (t + dt) % Lt;
                csum += px[t] * px[t2] + py[t] * py[t2];
            }
            corr[dt] += csum / (2.0 * (double)Lt);
        }
    }
    free(px);
    free(py);

    double mean_p = sum_p / (double)n_meas;
    double var_p = (sum_p2 / (double)n_meas) - mean_p * mean_p;
    if (var_p < 0.0) var_p = 0.0;
    double se_p = sqrt(var_p / (double)n_meas);
    printf("D=3 16^3 beta=6.0: plaq=%.6f +/- %.6f (ag3^2=%.4f)\n", mean_p, se_p, 4.0 / beta);

    for (int dt = 0; dt <= 4; ++dt) {
        double c_curr = corr[dt] / (double)n_meas;
        double c_next = corr[dt + 1] / (double)n_meas;
        if (c_curr > 0.0 && c_next > 0.0) {
            double a_ew = -log(c_next / c_curr);
            double c_ng = 3.14159265358979323846 / (6.0 * (double)(L * L)); /* D=3: (D-2)*pi/(6*L^2) */
            double a_sqrt_sig = sqrt(c_ng + sqrt(c_ng * c_ng + (a_ew / (double)L) * (a_ew / (double)L)));
            double sig_g3 = (beta / 4.0) * a_sqrt_sig;
            printf("  dt=%d: C=%.6e, a_Ew=%.4f, a*sqrt(sigma)=%.4f, sqrt(sigma)/g3^2=%.4f\n",
                   dt, c_curr, a_ew, a_sqrt_sig, sig_g3);
        }
    }
    su2_field32_free(&f);
    return 0;
}
