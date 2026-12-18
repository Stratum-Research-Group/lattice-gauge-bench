#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "../src/su2/su2_quat.h"

/* 3D SU(2) convention:
 *   S = beta * sum_p (1 - 1/2 Re Tr U_p),  beta = 4 / (a * g3^2)
 *   => sqrt(sigma) / g3^2 = (beta / 4) * (a * sqrt(sigma))
 * Pre-registered expectation at beta = 6.0 (Teper 1998, PRD 59, 014512):
 *   sqrt(sigma)/g3^2 = 0.3353(18)  =>  a*sqrt(sigma) ~ 0.2235
 * Volume 24^3 => L*sqrt(sigma) ~ 5.36 (asymptotic flux-tube regime).
 */
static Quat32 q32_mul_c(Quat32 a, Quat32 b) {
    Quat32 r;
    r.c[0] = a.c[0]*b.c[0] - a.c[1]*b.c[1] - a.c[2]*b.c[2] - a.c[3]*b.c[3];
    r.c[1] = a.c[0]*b.c[1] + a.c[1]*b.c[0] + a.c[2]*b.c[3] - a.c[3]*b.c[2];
    r.c[2] = a.c[0]*b.c[2] - a.c[1]*b.c[3] + a.c[2]*b.c[0] + a.c[3]*b.c[1];
    r.c[3] = a.c[0]*b.c[3] + a.c[1]*b.c[2] - a.c[2]*b.c[1] + a.c[3]*b.c[0];
    return r;
}

static Quat32 q32_conj_c(Quat32 a) {
    Quat32 r = {{a.c[0], -a.c[1], -a.c[2], -a.c[3]}};
    return r;
}

static Quat32 q32_proj_c(Quat32 a) {
    float n = sqrtf(a.c[0]*a.c[0] + a.c[1]*a.c[1] + a.c[2]*a.c[2] + a.c[3]*a.c[3]);
    if (n < 1e-12f) {
        Quat32 u = {{1.0f, 0.0f, 0.0f, 0.0f}};
        return u;
    }
    float inv = 1.0f / n;
    Quat32 r = {{a.c[0]*inv, a.c[1]*inv, a.c[2]*inv, a.c[3]*inv}};
    return r;
}

int main(void) {
    const int Lt = 24, L = 24;
    const int L_box[3] = {Lt, L, L};
    const double beta = 6.0;
    const int n_burn = 400;
    const int n_meas = 1500;
    const int n_ape = 6;
    const float alpha = 0.5f;
    const float w_self = 1.0f - alpha;
    const float w_stap = alpha / 2.0f; /* D=3: 2*(D-2) = 2 staples per spatial link */

    SU2Field32 f;
    if (!su2_field32_init_nd(&f, L_box, 3, false, 6001)) {
        fprintf(stderr, "Failed to init D=3 24^3\n");
        return 1;
    }

    for (int sw = 0; sw < n_burn; ++sw) {
        su2_field32_sweep(&f, beta, 4, 6002, (uint64_t)sw);
    }

    double corr[24];
    for (int dt = 0; dt < Lt; ++dt) corr[dt] = 0.0;

    Quat32 *sp_a = (Quat32 *)malloc((size_t)(2 * L * L) * sizeof(Quat32));
    Quat32 *sp_b = (Quat32 *)malloc((size_t)(2 * L * L) * sizeof(Quat32));
    double *px = (double *)malloc((size_t)Lt * sizeof(double));
    double *py = (double *)malloc((size_t)Lt * sizeof(double));

    for (int m = 0; m < n_meas; ++m) {
        su2_field32_sweep(&f, beta, 4, 6002, (uint64_t)(n_burn + m));

        for (int t = 0; t < Lt; ++t) {
            /* Extract 2D spatial slice at time t */
            for (int x = 0; x < L; ++x) {
                for (int y = 0; y < L; ++y) {
                    int c[3] = {t, x, y};
                    size_t s = lattice_nd_site_idx(&f.lat, c);
                    for (int d = 0; d < 2; ++d) {
                        size_t idx = su2_field32_link_idx(&f, s, d + 1);
                        sp_a[(d * L + x) * L + y] = (Quat32){{f.q0[idx], f.q1[idx], f.q2[idx], f.q3[idx]}};
                    }
                }
            }
            /* APE smear in D=3 (w_stap = alpha / 2) */
            Quat32 *src = sp_a, *dst = sp_b;
            for (int step = 0; step < n_ape; ++step) {
                for (int d = 0; d < 2; ++d) {
                    int e = 1 - d;
                    for (int x = 0; x < L; ++x) {
                        for (int y = 0; y < L; ++y) {
                            int xp = (x + 1) % L, xm = (x - 1 + L) % L;
                            int yp = (y + 1) % L, ym = (y - 1 + L) % L;
                            int xd = (d == 0) ? xp : x, yd = (d == 1) ? yp : y;
                            int xe = (e == 0) ? xp : x, ye = (e == 1) ? yp : y;
                            int xme = (e == 0) ? xm : x, yme = (e == 1) ? ym : y;
                            int xmed = (d == 0) ? ((xme + 1) % L) : xme;
                            int ymed = (d == 1) ? ((yme + 1) % L) : yme;

                            Quat32 u_self = src[(d * L + x) * L + y];
                            /* Forward staple */
                            Quat32 s_fwd = q32_mul_c(
                                src[(e * L + x) * L + y],
                                q32_mul_c(src[(d * L + xe) * L + ye], q32_conj_c(src[(e * L + xd) * L + yd]))
                            );
                            /* Backward staple */
                            Quat32 s_bwd = q32_mul_c(
                                q32_conj_c(src[(e * L + xme) * L + yme]),
                                q32_mul_c(src[(d * L + xme) * L + yme], src[(e * L + xmed) * L + ymed])
                            );
                            Quat32 sum;
                            for (int k = 0; k < 4; ++k) {
                                sum.c[k] = w_self * u_self.c[k] + w_stap * (s_fwd.c[k] + s_bwd.c[k]);
                            }
                            dst[(d * L + x) * L + y] = q32_proj_c(sum);
                        }
                    }
                }
                Quat32 *tmp = src; src = dst; dst = tmp;
            }
            /* Measure smeared Polyakov loops */
            double sx = 0.0, sy = 0.0;
            for (int y = 0; y < L; ++y) {
                Quat64 prod = quat64_unit();
                for (int x = 0; x < L; ++x) {
                    Quat32 u = src[(0 * L + x) * L + y];
                    Quat64 u64 = {{u.c[0], u.c[1], u.c[2], u.c[3]}};
                    prod = quat64_mul(prod, u64);
                }
                sx += prod.c[0];
            }
            for (int x = 0; x < L; ++x) {
                Quat64 prod = quat64_unit();
                for (int y = 0; y < L; ++y) {
                    Quat32 u = src[(1 * L + x) * L + y];
                    Quat64 u64 = {{u.c[0], u.c[1], u.c[2], u.c[3]}};
                    prod = quat64_mul(prod, u64);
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
    free(sp_a); free(sp_b); free(px); free(py);

    printf("D=3 24^3 beta=6.0 (APE n=%d, alpha=%.2f, w_stap=alpha/2):\n", n_ape, alpha);
    for (int dt = 0; dt <= 5; ++dt) {
        double c_curr = corr[dt] / (double)n_meas;
        double c_next = corr[dt + 1] / (double)n_meas;
        if (c_curr > 0.0 && c_next > 0.0) {
            double a_ew = -log(c_next / c_curr);
            double c_ng = 3.14159265358979323846 / (6.0 * (double)(L * L));
            double a_sqrt_sig = sqrt(c_ng + sqrt(c_ng * c_ng + (a_ew / (double)L) * (a_ew / (double)L)));
            double sig_g3 = (beta / 4.0) * a_sqrt_sig;
            printf("  dt=%d: C=%.6e, a_Ew=%.4f, a*sqrt(sigma)=%.4f, sqrt(sigma)/g3^2=%.4f\n",
                   dt, c_curr, a_ew, a_sqrt_sig, sig_g3);
        }
    }
    su2_field32_free(&f);
    return 0;
}
