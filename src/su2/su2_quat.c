#include "su2_quat.h"
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static inline double rng_uniform01(uint64_t *st) {
    *st += 0x9e3779b97f4a7c15ULL;
    uint64_t w = *st;
    w = (w ^ (w >> 30)) * 0xbf58476d1ce4e5b9ULL;
    w = (w ^ (w >> 27)) * 0x94d049bb133111ebULL;
    w = w ^ (w >> 31);
    /* Open interval (0, 1) in 53-bit precision so log(u) never sees 0 */
    return ((double)(w >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

static Quat64 su2_haar_random64(uint64_t *st) {
    /* Marsaglia 4-sphere uniform unit quaternion */
    double u1, u2, s1, u3, u4, s2;
    do {
        u1 = 2.0 * rng_uniform01(st) - 1.0;
        u2 = 2.0 * rng_uniform01(st) - 1.0;
        s1 = u1 * u1 + u2 * u2;
    } while (s1 >= 1.0 || s1 <= 0.0);
    do {
        u3 = 2.0 * rng_uniform01(st) - 1.0;
        u4 = 2.0 * rng_uniform01(st) - 1.0;
        s2 = u3 * u3 + u4 * u4;
    } while (s2 >= 1.0 || s2 <= 0.0);
    double f = sqrt((1.0 - s1) / s2);
    Quat64 q = {{u1, u2, u3 * f, u4 * f}};
    return quat64_normalize(q);
}

double su2_sample_x0(double alpha, uint64_t *rng_state) {
    if (alpha <= 1e-12) {
        Quat64 q = su2_haar_random64(rng_state);
        return q.c[0];
    }
    if (alpha < 1.5) {
        /* Creutz (1980) exact rejection for small alpha:
         * Sample x0 from exp(alpha * x0) on [-1, 1], accept with prob sqrt(1 - x0^2). */
        double e_neg2 = exp(-2.0 * alpha);
        for (;;) {
            double r1 = rng_uniform01(rng_state);
            double x0 = 1.0 + log(e_neg2 + r1 * (1.0 - e_neg2)) / alpha;
            if (x0 < -1.0) x0 = -1.0;
            if (x0 > 1.0) x0 = 1.0;
            double r2 = rng_uniform01(rng_state);
            if (r2 * r2 <= 1.0 - x0 * x0) {
                return x0;
            }
        }
    } else {
        /* Kennedy-Pendleton (1985) exact rejection for alpha >= 1.5:
         * Set x0 = 1 - 2*delta^2, delta^2 = -(ln(r1) + ln(r2)*cos^2(2*pi*r3)) / (2*alpha),
         * accept if r4^2 <= 1 - delta^2. */
        for (;;) {
            double r1 = rng_uniform01(rng_state);
            double r2 = rng_uniform01(rng_state);
            double r3 = rng_uniform01(rng_state);
            double r4 = rng_uniform01(rng_state);
            double c = cos(2.0 * M_PI * r3);
            double delta2 = -(log(r1) + log(r2) * c * c) / (2.0 * alpha);
            if (delta2 <= 1.0 && r4 * r4 <= 1.0 - delta2) {
                double x0 = 1.0 - 2.0 * delta2;
                if (x0 < -1.0) x0 = -1.0;
                if (x0 > 1.0) x0 = 1.0;
                return x0;
            }
        }
    }
}

Quat64 su2_heatbath_link64(Quat64 staple, double beta, uint64_t *rng_state) {
    double k = quat64_norm(staple);
    double alpha = beta * k;
    if (alpha <= 1e-12 || k <= 1e-15) {
        return su2_haar_random64(rng_state);
    }
    double x0 = su2_sample_x0(alpha, rng_state);
    double r_perp = sqrt(fmax(0.0, 1.0 - x0 * x0));

    /* Uniform unit 3-vector on S^2 via Marsaglia rejection */
    double v1, v2, s;
    do {
        v1 = 2.0 * rng_uniform01(rng_state) - 1.0;
        v2 = 2.0 * rng_uniform01(rng_state) - 1.0;
        s = v1 * v1 + v2 * v2;
    } while (s >= 1.0 || s <= 0.0);
    double f = 2.0 * sqrt(1.0 - s);
    double nx = v1 * f;
    double ny = v2 * f;
    double nz = 1.0 - 2.0 * s;

    Quat64 x = {{x0, r_perp * nx, r_perp * ny, r_perp * nz}};
    /* X = U_new * V_hat^dag => U_new = X * V_hat, so U_new . V_hat = X . 1 = x0 */
    double inv_k = 1.0 / k;
    Quat64 v_hat = {{staple.c[0] * inv_k, staple.c[1] * inv_k, staple.c[2] * inv_k, staple.c[3] * inv_k}};
    return quat64_normalize(quat64_mul(x, v_hat));
}

Quat64 su2_overrelax_link64(Quat64 u, Quat64 staple) {
    double k2 = quat64_dot(staple, staple);
    if (k2 <= 1e-24) {
        return u;
    }
    /* Exact reflection across V_hat: U' = V_hat * U^dag * V_hat = 2*(u . V_hat)*V_hat - u (Wait:
     * Let's verify in quaternion algebra!
     * For unit quaternions v and u:
     * (v * conj(u) * v) . v = (v * conj(u)) . (1) = v . u = u . v!
     * And in 4D Euclidean space, 2*(u.v)*v - u ALSO has norm^2 = 4(u.v)^2 - 4(u.v)^2 + |u|^2 = 1
     * AND (2*(u.v)*v - u) . v = 2(u.v) - (u.v) = u.v, AND is an involution with Jacobian 1!
     * Wait: v * conj(u) * v vs 2*(u.v)*v - u: let's check if they are identical!
     * Let v = 1: v*conj(u)*v = conj(u) = (u0, -u1, -u2, -u3), and 2*(u.1)*1 - u = (2u0 - u0, -u1, -u2, -u3) = conj(u)!
     * Yes! For EVERY unit quaternion v and u, v * conj(u) * v == 2 * (u . v) * v - u identically!) */
    double inv_k = 1.0 / sqrt(k2);
    Quat64 v = {{staple.c[0] * inv_k, staple.c[1] * inv_k, staple.c[2] * inv_k, staple.c[3] * inv_k}};
    double dot2 = 2.0 * quat64_dot(u, v);
    Quat64 r = {{
        dot2 * v.c[0] - u.c[0],
        dot2 * v.c[1] - u.c[1],
        dot2 * v.c[2] - u.c[2],
        dot2 * v.c[3] - u.c[3]
    }};
    return quat64_normalize(r);
}

bool su2_field64_init(SU2Field64 *f, int Lt, int Lx, int Ly, int Lz, bool hot_start, uint64_t seed) {
    int dims[4] = {Lt, Lx, Ly, Lz};
    if (!lattice_nd_init(&f->lat, dims, 4)) return false;
    int D = f->lat.D;
    size_t vol = f->lat.vol;
    f->links = (Quat64 *)malloc((size_t)D * vol * sizeof(Quat64));
    f->nbr = (uint32_t *)malloc((size_t)(2 * D) * vol * sizeof(uint32_t));
    f->parity = (uint8_t *)malloc(vol * sizeof(uint8_t));
    if (!f->links || !f->nbr || !f->parity) {
        su2_field64_free(f);
        return false;
    }
    for (size_t s = 0; s < vol; ++s) {
        int c[LGB_MAX_D];
        lattice_nd_coords(&f->lat, s, c);
        f->parity[s] = (uint8_t)lattice_nd_parity(&f->lat, c);
        for (int mu = 0; mu < D; ++mu) {
            f->nbr[s * (size_t)(2 * D) + mu] = (uint32_t)lattice_nd_step(&f->lat, s, mu, 1);
            f->nbr[s * (size_t)(2 * D) + D + mu] = (uint32_t)lattice_nd_step(&f->lat, s, mu, -1);
        }
    }
    for (size_t i = 0; i < (size_t)D * vol; ++i) {
        if (hot_start) {
            uint64_t st = seed ^ (i * 0x9e3779b97f4a7c15ULL);
            f->links[i] = su2_haar_random64(&st);
        } else {
            f->links[i] = quat64_unit();
        }
    }
    return true;
}

void su2_field64_free(SU2Field64 *f) {
    free(f->links);
    free(f->nbr);
    free(f->parity);
    f->links = NULL;
    f->nbr = NULL;
    f->parity = NULL;
}

/* Staple V_mu(x) such that (1/2) Re Tr(U_mu(x) * V_mu(x)^dag) = u . v:
 * Forward plaquette: (1/2) Re Tr(U_mu(x) U_nu(x+mu) U_mu^dag(x+nu) U_nu^dag(x))
 *   = (1/2) Re Tr(U_mu(x) * [U_nu(x) U_mu(x+nu) U_nu^dag(x+mu)]^dag)
 *   => V_fwd = U_nu(x) * U_mu(x+nu) * U_nu^dag(x+mu).
 * Backward plaquette at x - nu:
 *   (1/2) Re Tr(U_mu(x-nu) U_nu(x-nu+mu) U_mu^dag(x) U_nu^dag(x-nu))
 *   = (1/2) Re Tr(U_mu(x) * [U_nu^dag(x-nu) U_mu(x-nu) U_nu(x-nu+mu)]^dag)
 *   => V_bwd = U_nu^dag(x-nu) * U_mu(x-nu) * U_nu(x-nu+mu). */
Quat64 su2_field64_staple(const SU2Field64 *f, size_t site, int mu) {
    const uint32_t *nb = f->nbr + site * (size_t)(2 * f->lat.D);
    size_t x_plus_mu = nb[mu];
    Quat64 sum = {{0.0, 0.0, 0.0, 0.0}};

    for (int nu = 0; nu < 4; ++nu) {
        if (nu == mu) continue;
        size_t x_plus_nu = nb[nu];
        Quat64 u_nu_x = f->links[site * 4 + nu];
        Quat64 u_mu_xnu = f->links[x_plus_nu * 4 + mu];
        Quat64 u_nu_xmu = f->links[x_plus_mu * 4 + nu];
        Quat64 fwd = quat64_mul(quat64_mul(u_nu_x, u_mu_xnu), quat64_conj(u_nu_xmu));

        size_t x_minus_nu = nb[f->lat.D + nu];
        size_t x_minus_nu_plus_mu = f->nbr[x_minus_nu * (size_t)(2 * f->lat.D) + mu];
        Quat64 u_nu_xm = f->links[x_minus_nu * 4 + nu];
        Quat64 u_mu_xm = f->links[x_minus_nu * 4 + mu];
        Quat64 u_nu_xmp = f->links[x_minus_nu_plus_mu * 4 + nu];
        Quat64 bwd = quat64_mul(quat64_mul(quat64_conj(u_nu_xm), u_mu_xm), u_nu_xmp);

        for (int c = 0; c < 4; ++c) sum.c[c] += fwd.c[c] + bwd.c[c];
    }
    return sum;
}

void su2_field64_sweep(SU2Field64 *f, double beta, int n_or, uint64_t seed, uint64_t sweep_idx) {
    size_t vol = f->lat.vol;
    /* 1 heat-bath pass */
    for (int mu = 0; mu < 4; ++mu) {
        for (int par = 0; par < 2; ++par) {
            uint32_t color = (uint32_t)(mu * 2 + par);
            #pragma omp parallel for schedule(static)
            for (size_t s = 0; s < vol; ++s) {
                if ((int)f->parity[s] != par) continue;
                Quat64 stap = su2_field64_staple(f, s, mu);
                uint64_t rng = lattice_rng_word(seed, sweep_idx, color, (uint64_t)s);
                f->links[s * 4 + mu] = su2_heatbath_link64(stap, beta, &rng);
            }
        }
    }
    /* n_or over-relaxation passes */
    for (int o = 0; o < n_or; ++o) {
        for (int mu = 0; mu < f->lat.D; ++mu) {
            for (int par = 0; par < 2; ++par) {
                #pragma omp parallel for schedule(static)
                for (size_t s = 0; s < vol; ++s) {
                    if ((int)f->parity[s] != par) continue;
                    Quat64 stap = su2_field64_staple(f, s, mu);
                    f->links[s * 4 + mu] = su2_overrelax_link64(f->links[s * 4 + mu], stap);
                }
            }
        }
    }
}

double su2_field64_mean_plaquette(const SU2Field64 *f) {
    size_t vol = f->lat.vol;
    double total = 0.0;
    #pragma omp parallel for reduction(+:total) schedule(static)
    for (size_t s = 0; s < vol; ++s) {
        const uint32_t *nb = f->nbr + s * (size_t)(2 * f->lat.D);
        for (int mu = 0; mu < f->lat.D; ++mu) {
            size_t x_mu = nb[mu];
            Quat64 u_mu_x = f->links[s * 4 + mu];
            for (int nu = mu + 1; nu < 4; ++nu) {
                size_t x_nu = nb[nu];
                Quat64 u_nu_xmu = f->links[x_mu * 4 + nu];
                Quat64 u_mu_xnu = f->links[x_nu * 4 + mu];
                Quat64 u_nu_x = f->links[s * 4 + nu];
                Quat64 top = quat64_mul(u_mu_x, u_nu_xmu);
                Quat64 bot = quat64_mul(u_nu_x, u_mu_xnu);
                total += quat64_dot(top, bot);
            }
        }
    }
    return total / ((double)f->lat.n_planes * (double)vol);
}

/* ==================== FP32 SoA / SIMD-Friendly Production Backend ==================== */

static inline void q32_mul(float a0, float a1, float a2, float a3,
                           float b0, float b1, float b2, float b3,
                           float *r0, float *r1, float *r2, float *r3) {
    *r0 = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3;
    *r1 = a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2;
    *r2 = a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1;
    *r3 = a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0;
}

bool su2_field32_init_nd(SU2Field32 *f, const int *L, int D, bool hot_start, uint64_t seed) {
    memset(f, 0, sizeof(*f));
    if (!lattice_nd_init(&f->lat, L, D)) return false;
    size_t vol = f->lat.vol;
    size_t hvol = f->lat.half_vol;
    f->q0 = (float *)aligned_alloc(64, (((size_t)D * vol * sizeof(float) + 63) / 64) * 64);
    f->q1 = (float *)aligned_alloc(64, (((size_t)D * vol * sizeof(float) + 63) / 64) * 64);
    f->q2 = (float *)aligned_alloc(64, (((size_t)D * vol * sizeof(float) + 63) / 64) * 64);
    f->q3 = (float *)aligned_alloc(64, (((size_t)D * vol * sizeof(float) + 63) / 64) * 64);
    f->nbr = (uint32_t *)malloc((size_t)(2 * D) * vol * sizeof(uint32_t));
    f->site_to_cb = (uint32_t *)malloc(vol * sizeof(uint32_t));
    f->site_par = (uint8_t *)malloc(vol * sizeof(uint8_t));
    f->cb_sites[0] = (uint32_t *)aligned_alloc(64, ((hvol * sizeof(uint32_t) + 63) / 64) * 64);
    f->cb_sites[1] = (uint32_t *)aligned_alloc(64, ((hvol * sizeof(uint32_t) + 63) / 64) * 64);
    if (!f->q0 || !f->q1 || !f->q2 || !f->q3 || !f->nbr || !f->site_to_cb || !f->site_par ||
        !f->cb_sites[0] || !f->cb_sites[1]) {
        su2_field32_free(f);
        return false;
    }

    size_t idx0 = 0, idx1 = 0;
    for (size_t s = 0; s < vol; ++s) {
        int c[LGB_MAX_D];
        lattice_nd_coords(&f->lat, s, c);
        int p = lattice_nd_parity(&f->lat, c);
        f->site_par[s] = (uint8_t)p;
        if (p == 0) {
            f->site_to_cb[s] = (uint32_t)idx0;
            f->cb_sites[0][idx0++] = (uint32_t)s;
        } else {
            f->site_to_cb[s] = (uint32_t)idx1;
            f->cb_sites[1][idx1++] = (uint32_t)s;
        }
        for (int mu = 0; mu < D; ++mu) {
            f->nbr[s * (size_t)(2 * D) + mu] = (uint32_t)lattice_nd_step(&f->lat, s, mu, 1);
            f->nbr[s * (size_t)(2 * D) + D + mu] = (uint32_t)lattice_nd_step(&f->lat, s, mu, -1);
        }
    }

    size_t cb_bytes = ((hvol * sizeof(uint32_t) + 63) / 64) * 64;
    for (int par = 0; par < 2; ++par) {
        for (int mu = 0; mu < D; ++mu) {
            int pl = 0;
            for (int nu = 0; nu < D; ++nu) {
                if (nu == mu) continue;
                for (int k = 0; k < 6; ++k) {
                    f->cb_staple_idx[par][mu][pl][k] = (uint32_t *)aligned_alloc(64, cb_bytes);
                    if (!f->cb_staple_idx[par][mu][pl][k]) {
                        su2_field32_free(f);
                        return false;
                    }
                }
                for (size_t idx = 0; idx < hvol; ++idx) {
                    size_t s = f->cb_sites[par][idx];
                    const uint32_t *nb = f->nbr + s * (size_t)(2 * D);
                    size_t x_plus_mu = nb[mu];
                    size_t x_plus_nu = nb[nu];
                    size_t x_minus_nu = nb[f->lat.D + nu];
                    size_t x_minus_nu_plus_mu = f->nbr[x_minus_nu * (size_t)(2 * f->lat.D) + mu];
                    f->cb_staple_idx[par][mu][pl][0][idx] = (uint32_t)su2_field32_link_idx(f, s, nu);
                    f->cb_staple_idx[par][mu][pl][1][idx] = (uint32_t)su2_field32_link_idx(f, x_plus_nu, mu);
                    f->cb_staple_idx[par][mu][pl][2][idx] = (uint32_t)su2_field32_link_idx(f, x_plus_mu, nu);
                    f->cb_staple_idx[par][mu][pl][3][idx] = (uint32_t)su2_field32_link_idx(f, x_minus_nu, nu);
                    f->cb_staple_idx[par][mu][pl][4][idx] = (uint32_t)su2_field32_link_idx(f, x_minus_nu, mu);
                    f->cb_staple_idx[par][mu][pl][5][idx] = (uint32_t)su2_field32_link_idx(f, x_minus_nu_plus_mu, nu);
                }
                pl++;
            }
        }
    }

    for (int mu = 0; mu < D; ++mu) {
        for (size_t s = 0; s < vol; ++s) {
            size_t soa = su2_field32_link_idx(f, s, mu);
            size_t aos = s * (size_t)D + (size_t)mu;
            if (hot_start) {
                uint64_t st = seed ^ (aos * 0x9e3779b97f4a7c15ULL);
                Quat64 q = su2_haar_random64(&st);
                f->q0[soa] = (float)q.c[0];
                f->q1[soa] = (float)q.c[1];
                f->q2[soa] = (float)q.c[2];
                f->q3[soa] = (float)q.c[3];
            } else {
                f->q0[soa] = 1.0f;
                f->q1[soa] = 0.0f;
                f->q2[soa] = 0.0f;
                f->q3[soa] = 0.0f;
            }
        }
    }
    return true;
}

bool su2_field32_init(SU2Field32 *f, int Lt, int Lx, int Ly, int Lz, bool hot_start, uint64_t seed) {
    int dims[4] = {Lt, Lx, Ly, Lz};
    return su2_field32_init_nd(f, dims, 4, hot_start, seed);
}

void su2_field32_free(SU2Field32 *f) {
    free(f->q0);
    free(f->q1);
    free(f->q2);
    free(f->q3);
    free(f->nbr);
    free(f->site_to_cb);
    free(f->site_par);
    free(f->cb_sites[0]);
    free(f->cb_sites[1]);
    for (int par = 0; par < 2; ++par) {
        for (int mu = 0; mu < LGB_MAX_D; ++mu) {
            for (int pl = 0; pl < LGB_MAX_D - 1; ++pl) {
                for (int k = 0; k < 6; ++k) {
                    free(f->cb_staple_idx[par][mu][pl][k]);
                    f->cb_staple_idx[par][mu][pl][k] = NULL;
                }
            }
        }
    }
    f->q0 = f->q1 = f->q2 = f->q3 = NULL;
    f->nbr = f->site_to_cb = f->cb_sites[0] = f->cb_sites[1] = NULL;
    f->site_par = NULL;
}

void su2_field32_from_field64(SU2Field32 *dst, const SU2Field64 *src) {
    size_t vol = src->lat.vol;
    for (int mu = 0; mu < 4; ++mu) {
        for (size_t s = 0; s < vol; ++s) {
            Quat64 q = src->links[s * 4 + (size_t)mu];
            size_t idx = su2_field32_link_idx(dst, s, mu);
            dst->q0[idx] = (float)q.c[0];
            dst->q1[idx] = (float)q.c[1];
            dst->q2[idx] = (float)q.c[2];
            dst->q3[idx] = (float)q.c[3];
        }
    }
}

Quat32 su2_field32_staple(const SU2Field32 *f, size_t site, int mu) {
    int par = f->site_par[site];
    size_t cb_idx = f->site_to_cb[site];
    const float * restrict q0 = f->q0;
    const float * restrict q1 = f->q1;
    const float * restrict q2 = f->q2;
    const float * restrict q3 = f->q3;
    float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f, s3 = 0.0f;
    for (int pl = 0; pl < f->lat.D - 1; ++pl) {
        uint32_t i0 = f->cb_staple_idx[par][mu][pl][0][cb_idx];
        uint32_t i1 = f->cb_staple_idx[par][mu][pl][1][cb_idx];
        uint32_t i2 = f->cb_staple_idx[par][mu][pl][2][cb_idx];
        uint32_t i3 = f->cb_staple_idx[par][mu][pl][3][cb_idx];
        uint32_t i4 = f->cb_staple_idx[par][mu][pl][4][cb_idx];
        uint32_t i5 = f->cb_staple_idx[par][mu][pl][5][cb_idx];

        float t0, t1, t2, t3, f0, f1, f2, f3, k0, k1, k2, k3;
        q32_mul(q0[i0], q1[i0], q2[i0], q3[i0],
                q0[i1], q1[i1], q2[i1], q3[i1],
                &t0, &t1, &t2, &t3);
        q32_mul(t0, t1, t2, t3,
                q0[i2], -q1[i2], -q2[i2], -q3[i2],
                &f0, &f1, &f2, &f3);

        q32_mul(q0[i3], -q1[i3], -q2[i3], -q3[i3],
                q0[i4], q1[i4], q2[i4], q3[i4],
                &t0, &t1, &t2, &t3);
        q32_mul(t0, t1, t2, t3,
                q0[i5], q1[i5], q2[i5], q3[i5],
                &k0, &k1, &k2, &k3);

        s0 += f0 + k0;
        s1 += f1 + k1;
        s2 += f2 + k2;
        s3 += f3 + k3;
    }
    Quat32 r = {{s0, s1, s2, s3}};
    return r;
}

static inline Quat32 su2_field32_staple_cb(const SU2Field32 * restrict f, int par, int mu, size_t idx) {
    const float * restrict q0 = f->q0;
    const float * restrict q1 = f->q1;
    const float * restrict q2 = f->q2;
    const float * restrict q3 = f->q3;
    float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f, s3 = 0.0f;
    for (int pl = 0; pl < f->lat.D - 1; ++pl) {
        uint32_t i0 = f->cb_staple_idx[par][mu][pl][0][idx];
        uint32_t i1 = f->cb_staple_idx[par][mu][pl][1][idx];
        uint32_t i2 = f->cb_staple_idx[par][mu][pl][2][idx];
        uint32_t i3 = f->cb_staple_idx[par][mu][pl][3][idx];
        uint32_t i4 = f->cb_staple_idx[par][mu][pl][4][idx];
        uint32_t i5 = f->cb_staple_idx[par][mu][pl][5][idx];

        float t0, t1, t2, t3, f0, f1, f2, f3, k0, k1, k2, k3;
        q32_mul(q0[i0], q1[i0], q2[i0], q3[i0],
                q0[i1], q1[i1], q2[i1], q3[i1],
                &t0, &t1, &t2, &t3);
        q32_mul(t0, t1, t2, t3,
                q0[i2], -q1[i2], -q2[i2], -q3[i2],
                &f0, &f1, &f2, &f3);

        q32_mul(q0[i3], -q1[i3], -q2[i3], -q3[i3],
                q0[i4], q1[i4], q2[i4], q3[i4],
                &t0, &t1, &t2, &t3);
        q32_mul(t0, t1, t2, t3,
                q0[i5], q1[i5], q2[i5], q3[i5],
                &k0, &k1, &k2, &k3);

        s0 += f0 + k0;
        s1 += f1 + k1;
        s2 += f2 + k2;
        s3 += f3 + k3;
    }
    Quat32 r = {{s0, s1, s2, s3}};
    return r;
}

void su2_field32_sweep(SU2Field32 *f, double beta, int n_or, uint64_t seed, uint64_t sweep_idx) {
    size_t hvol = f->lat.half_vol;

    #pragma omp parallel
    {
        /* 1 heat-bath pass */
        for (int mu = 0; mu < f->lat.D; ++mu) {
            for (int par = 0; par < 2; ++par) {
                uint32_t color = (uint32_t)(mu * 2 + par);
                size_t base = ((size_t)par * (size_t)f->lat.D + (size_t)mu) * hvol;
                const uint32_t * restrict sites = f->cb_sites[par];
                #pragma omp for schedule(static)
                for (size_t idx = 0; idx < hvol; ++idx) {
                    size_t s = sites[idx];
                    Quat32 st32 = su2_field32_staple_cb(f, par, mu, idx);
                    Quat64 st64 = {{(double)st32.c[0], (double)st32.c[1], (double)st32.c[2], (double)st32.c[3]}};
                    uint64_t rng = lattice_rng_word(seed, sweep_idx, color, (uint64_t)s);
                    Quat64 u_new = su2_heatbath_link64(st64, beta, &rng);
                    f->q0[base + idx] = (float)u_new.c[0];
                    f->q1[base + idx] = (float)u_new.c[1];
                    f->q2[base + idx] = (float)u_new.c[2];
                    f->q3[base + idx] = (float)u_new.c[3];
                }
            }
        }

        /* n_or over-relaxation passes: contiguous unit-stride loads & stores over base + idx! */
        for (int o = 0; o < n_or; ++o) {
            for (int mu = 0; mu < f->lat.D; ++mu) {
                for (int par = 0; par < 2; ++par) {
                    size_t base = ((size_t)par * (size_t)f->lat.D + (size_t)mu) * hvol;
                    float * restrict lq0 = f->q0 + base;
                    float * restrict lq1 = f->q1 + base;
                    float * restrict lq2 = f->q2 + base;
                    float * restrict lq3 = f->q3 + base;
                    #pragma omp for simd schedule(static)
                    for (size_t idx = 0; idx < hvol; ++idx) {
                        Quat32 st = su2_field32_staple_cb(f, par, mu, idx);
                        float k2 = st.c[0] * st.c[0] + st.c[1] * st.c[1] + st.c[2] * st.c[2] + st.c[3] * st.c[3];
                        if (k2 > 1e-20f) {
                            float inv_k2 = 1.0f / k2;
                            float u0 = lq0[idx], u1 = lq1[idx], u2 = lq2[idx], u3 = lq3[idx];
                            float coeff = 2.0f * (u0 * st.c[0] + u1 * st.c[1] + u2 * st.c[2] + u3 * st.c[3]) * inv_k2;
                            float r0 = coeff * st.c[0] - u0;
                            float r1 = coeff * st.c[1] - u1;
                            float r2 = coeff * st.c[2] - u2;
                            float r3 = coeff * st.c[3] - u3;
                            float inv_r = 1.0f / sqrtf(r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3);
                            lq0[idx] = r0 * inv_r;
                            lq1[idx] = r1 * inv_r;
                            lq2[idx] = r2 * inv_r;
                            lq3[idx] = r3 * inv_r;
                        }
                    }
                }
            }
        }
    }
}

double su2_field32_mean_plaquette(const SU2Field32 *f) {
    int D = f->lat.D;
    size_t vol = f->lat.vol;
    double total = 0.0;
    #pragma omp parallel for reduction(+:total) schedule(static)
    for (size_t s = 0; s < vol; ++s) {
        const uint32_t *nb = f->nbr + s * (size_t)(2 * D);
        for (int mu = 0; mu < D; ++mu) {
            size_t x_mu = nb[mu];
            size_t im_s = su2_field32_link_idx(f, s, mu);
            float um0 = f->q0[im_s], um1 = f->q1[im_s], um2 = f->q2[im_s], um3 = f->q3[im_s];
            for (int nu = mu + 1; nu < D; ++nu) {
                size_t x_nu = nb[nu];
                size_t in_xmu = su2_field32_link_idx(f, x_mu, nu);
                size_t in_s = su2_field32_link_idx(f, s, nu);
                size_t im_xnu = su2_field32_link_idx(f, x_nu, mu);
                float t0, t1, t2, t3, b0, b1, b2, b3;
                q32_mul(um0, um1, um2, um3,
                        f->q0[in_xmu], f->q1[in_xmu], f->q2[in_xmu], f->q3[in_xmu],
                        &t0, &t1, &t2, &t3);
                q32_mul(f->q0[in_s], f->q1[in_s], f->q2[in_s], f->q3[in_s],
                        f->q0[im_xnu], f->q1[im_xnu], f->q2[im_xnu], f->q3[im_xnu],
                        &b0, &b1, &b2, &b3);
                total += (double)t0 * b0 + (double)t1 * b1 + (double)t2 * b2 + (double)t3 * b3;
            }
        }
    }
    return total / ((double)f->lat.n_planes * (double)vol);
}

double su2_field32_spatial_polyakov_mean(const SU2Field32 *f, double dir_means_out[3]) {
    int Lt = f->lat.L[0], Lx = f->lat.L[1], Ly = f->lat.L[2], Lz = f->lat.L[3];
    double dir_avg[3] = {0.0, 0.0, 0.0};

    /* dir = 1 (x), 2 (y), 3 (z): (1/2) Tr P = q0 component of ordered product around loop */
    for (int d = 1; d <= 3; ++d) {
        int Ld = f->lat.L[d];
        int a1 = (d == 1) ? Ly : Lx;
        int a2 = (d == 3) ? Ly : Lz;
        double sum_p = 0.0;
        #pragma omp parallel for reduction(+:sum_p) schedule(static)
        for (int t = 0; t < Lt; ++t) {
            for (int u = 0; u < a1; ++u) {
                for (int v = 0; v < a2; ++v) {
                    int x = (d == 1) ? 0 : u;
                    int y = (d == 1) ? u : ((d == 2) ? 0 : v);
                    int z = (d == 3) ? 0 : v;
                    int c_sp[4] = {t, x, y, z};
                    size_t s = lattice_nd_site_idx(&f->lat, c_sp);
                    float p0 = 1.0f, p1 = 0.0f, p2 = 0.0f, p3 = 0.0f;
                    for (int step = 0; step < Ld; ++step) {
                        size_t lidx = su2_field32_link_idx(f, s, d);
                        float np0, np1, np2, np3;
                        q32_mul(p0, p1, p2, p3,
                                f->q0[lidx], f->q1[lidx], f->q2[lidx], f->q3[lidx],
                                &np0, &np1, &np2, &np3);
                        p0 = np0; p1 = np1; p2 = np2; p3 = np3;
                        s = f->nbr[s * (size_t)(2 * f->lat.D) + d];
                    }
                    sum_p += (double)p0;
                }
            }
        }
        double n_lines = (double)Lt * (double)a1 * (double)a2;
        dir_avg[d - 1] = sum_p / n_lines;
        if (dir_means_out) dir_means_out[d - 1] = dir_avg[d - 1];
    }
    return (dir_avg[0] + dir_avg[1] + dir_avg[2]) / 3.0;
}

double su2_field32_max_norm_err(const SU2Field32 *f) {
    size_t n = 4 * f->lat.vol;
    double max_e = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double nrm = sqrt((double)f->q0[i] * f->q0[i] + (double)f->q1[i] * f->q1[i] +
                          (double)f->q2[i] * f->q2[i] + (double)f->q3[i] * f->q3[i]);
        double e = fabs(nrm - 1.0);
        if (e > max_e) max_e = e;
    }
    return max_e;
}
