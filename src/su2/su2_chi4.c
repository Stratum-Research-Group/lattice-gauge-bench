#include <stdlib.h>
#include <string.h>
#include "su2_chi4.h"

static inline Quat64 link64(const SU2Field32 *f, size_t site, int mu) {
    size_t i = su2_field32_link_idx(f, site, mu);
    Quat64 q = {{(double)f->q0[i], (double)f->q1[i], (double)f->q2[i], (double)f->q3[i]}};
    return q;
}

bool su2_chi4_measure(const SU2Field32 *f, int Lsub, float *out) {
    if (f->lat.D != 4) return false;
    int Lt = f->lat.L[0], L = f->lat.L[1];
    if (f->lat.L[2] != L || f->lat.L[3] != L) return false;
    if (Lsub < 1 || L % Lsub != 0) return false;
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
                    size_t site_d = f->nbr[site0 * 8 + 1 + d]; /* x + d at t0 */
                    Quat64 u_bot = link64(f, site0, 1 + d);    /* U_d(x, t0) */
                    Quat64 t_x = quat64_unit();                /* prod U_t(x, t0+k) */
                    Quat64 t_xd = quat64_unit();               /* prod U_t(x+d, t0+k) */
                    size_t sx = site0, sxd = site_d;
                    loc[(size_t)s_idx * Lt + 0] += 0.0;        /* q(0) = 0 */
                    for (int t = 1; t < Lt; ++t) {
                        t_x = quat64_mul(t_x, link64(f, sx, 0));
                        t_xd = quat64_mul(t_xd, link64(f, sxd, 0));
                        sx = f->nbr[sx * 8 + 0];
                        sxd = f->nbr[sxd * 8 + 0];
                        /* top spatial link at time t0+t: sx is now (x, t0+t) */
                        Quat64 u_top = link64(f, sx, 1 + d);
                        /* W = U_d(x,t0) * T(x+d) * U_d(x,t0+t)^dag * T(x)^dag */
                        Quat64 w = quat64_mul(u_bot, t_xd);
                        w = quat64_mul(w, quat64_conj(u_top));
                        w = quat64_mul(w, quat64_conj(t_x));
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
