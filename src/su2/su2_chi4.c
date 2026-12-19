#include <stdlib.h>
#include <string.h>
#include "su2_chi4.h"

static inline Quat64 link64(const SU2Field32 *f, size_t site, int mu) {
    size_t i = su2_field32_link_idx(f, site, mu);
    Quat64 q = {{(double)f->q0[i], (double)f->q1[i], (double)f->q2[i], (double)f->q3[i]}};
    return q;
}

bool su2_chi4_measure(const SU2Field32 *f, int Lsub, int R, float *out) {
    if (f->lat.D != 4) return false;
    int Lt = f->lat.L[0], L = f->lat.L[1];
    if (f->lat.L[2] != L || f->lat.L[3] != L) return false;
    if (Lsub < 1 || L % Lsub != 0) return false;
    if (R < 1 || R > L) return false;
    int ns = L / Lsub;
    int nsub = ns * ns * ns;
    size_t cnt_per_sub = (size_t)Lsub * Lsub * Lsub;

    double *acc = (double *)calloc((size_t)nsub * (size_t)Lt, sizeof(double));
    if (!acc) return false;

    /* Loop over start-time t0, spatial site x, spatial direction d. */
    #pragma omp parallel
    {
        double *loc = (double *)calloc((size_t)nsub * (size_t)Lt, sizeof(double));
        #pragma omp for collapse(2) schedule(static)
        for (int t0 = 0; t0 < Lt; ++t0) {
            for (int xyz = 0; xyz < L * L * L; ++xyz) {
                int x = xyz / (L * L), y = (xyz / L) % L, z = xyz % L;
                int s_idx = ((x / Lsub) * ns + (y / Lsub)) * ns + (z / Lsub);
                int c0[4] = {t0, x, y, z};
                size_t site0 = lattice_nd_site_idx(&f->lat, c0);
                for (int d = 0; d < 3; ++d) {
                    const int mu = 1 + d;
                    /* Bottom row: U_d(x, t0) ... U_d(x + (R-1)d, t0); s_bot ends at x + R d. */
                    Quat64 w_bot = quat64_unit();
                    size_t s_bot = site0;
                    for (int k = 0; k < R; ++k) {
                        w_bot = quat64_mul(w_bot, link64(f, s_bot, mu));
                        s_bot = f->nbr[s_bot * 8 + mu];
                    }
                    Quat64 t_near = quat64_unit();   /* temporal string at x */
                    Quat64 t_far = quat64_unit();    /* temporal string at x + R d */
                    size_t s_near = site0, s_far = s_bot;
                    loc[(size_t)s_idx * Lt + 0] += 0.0;   /* q(0) = 0 */
                    for (int t = 1; t < Lt; ++t) {
                        t_near = quat64_mul(t_near, link64(f, s_near, 0));
                        t_far = quat64_mul(t_far, link64(f, s_far, 0));
                        s_near = f->nbr[s_near * 8 + 0];
                        s_far = f->nbr[s_far * 8 + 0];
                        /* Top row at t0+t: R spatial links back from x + R d down to x, daggers.
                         * s_far is now (x + R d, t0 + t). */
                        Quat64 w = quat64_mul(w_bot, t_far);
                        size_t s_top = s_far;
                        for (int k = 0; k < R; ++k) {
                            s_top = f->nbr[s_top * 8 + 4 + mu];
                            w = quat64_mul(w, quat64_conj(link64(f, s_top, mu)));
                        }
                        w = quat64_mul(w, quat64_conj(t_near));
                        loc[(size_t)s_idx * Lt + t] += 1.0 - w.c[0];
                    }
                }
            }
        }
        #pragma omp critical
        {
            for (size_t i = 0; i < (size_t)nsub * (size_t)Lt; ++i) acc[i] += loc[i];
        }
        free(loc);
    }

    double norm = 1.0 / ((double)cnt_per_sub * 3.0 * (double)Lt);
    for (size_t i = 0; i < (size_t)nsub * (size_t)Lt; ++i) out[i] = (float)(acc[i] * norm);
    free(acc);
    return true;
}

bool su2_poly_chi4_measure(const SU2Field32 *f, int Lsub, float *out) {
    if (f->lat.D != 4) return false;
    int Lt = f->lat.L[0], L = f->lat.L[1];
    if (f->lat.L[2] != L || f->lat.L[3] != L) return false;
    if (Lsub < 1 || L % Lsub != 0) return false;
    int ns = L / Lsub;
    int nsub = ns * ns * ns;
    double *acc = (double *)calloc((size_t)nsub, sizeof(double));
    if (!acc) return false;

    #pragma omp parallel
    {
        double *loc = (double *)calloc((size_t)nsub, sizeof(double));
        #pragma omp for schedule(static)
        for (int xyz = 0; xyz < L * L * L; ++xyz) {
            int x = xyz / (L * L), y = (xyz / L) % L, z = xyz % L;
            int s_idx = ((x / Lsub) * ns + (y / Lsub)) * ns + (z / Lsub);
            int c0[4] = {0, x, y, z};
            size_t s = lattice_nd_site_idx(&f->lat, c0);
            Quat64 p = quat64_unit();
            for (int t = 0; t < Lt; ++t) {
                p = quat64_mul(p, link64(f, s, 0));
                s = f->nbr[s * 8 + 0];
            }
            loc[s_idx] += p.c[0]; /* (1/2) Re Tr P(x) */
        }
        #pragma omp critical
        {
            for (int i = 0; i < nsub; ++i) acc[i] += loc[i];
        }
        free(loc);
    }
    double norm = 1.0 / (double)((size_t)Lsub * Lsub * Lsub);
    for (int i = 0; i < nsub; ++i) out[i] = (float)(acc[i] * norm);
    free(acc);
    return true;
}
