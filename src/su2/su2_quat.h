#ifndef SU2_QUAT_H
#define SU2_QUAT_H

#include "../lattice/geom.h"
#include "../lattice/rng.h"
#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>
#include <math.h>

/* Unit quaternion q = (q0, q1, q2, q3) <-> U = q0*I + i*(q1*sigma1 + q2*sigma2 + q3*sigma3),
 * with det(U) = q0^2 + q1^2 + q2^2 + q3^2 = 1 and (1/2) Re Tr(A * B^dag) = a.b (4D dot product). */
typedef struct {
    double c[4];
} Quat64;

typedef struct {
    float c[4];
} Quat32;

typedef struct {
    LatticeND lat;
    Quat64 *links;   /* D * lat.vol unit quaternions */
    uint32_t *nbr;   /* 2*D * lat.vol precomputed (+0..+(D-1), -0..-(D-1)) neighbors */
    uint8_t *parity; /* lat.vol site parities */
} SU2Field64;

typedef struct {
    LatticeND lat;
    /* Parity-segregated SoA link components for contiguous SIMD / OpenMP checkerboard access:
     * index = (par * D + mu) * lat.half_vol + cb_idx (length D * lat.vol per component) */
    float *q0;
    float *q1;
    float *q2;
    float *q3;
    uint32_t *nbr;         /* 2*D * lat.vol precomputed full-site neighbors */
    uint32_t *site_to_cb;  /* lat.vol -> (par << 31) | cb_idx, or direct cb_idx with parity */
    uint8_t *site_par;     /* lat.vol -> 0 or 1 */
    uint32_t *cb_sites[2]; /* half_vol full-site indices for parity 0 and parity 1 */
    /* Precomputed staple gather tables over checkerboard cb_idx = 0..half_vol-1:
     * For each (par in {0,1}, mu in {0..D-1}, plane in {0..D-2}), 6 uint32_t indices into q0..q3 */
    uint32_t *cb_staple_idx[2][LGB_MAX_D][LGB_MAX_D - 1][6];
} SU2Field32;

static inline size_t su2_field32_link_idx(const SU2Field32 *f, size_t site, int mu) {
    return ((size_t)f->site_par[site] * (size_t)f->lat.D + (size_t)mu) * f->lat.half_vol + (size_t)f->site_to_cb[site];
}

static inline Quat64 quat64_unit(void) {
    Quat64 q = {{1.0, 0.0, 0.0, 0.0}};
    return q;
}

static inline Quat64 quat64_conj(Quat64 a) {
    Quat64 r = {{a.c[0], -a.c[1], -a.c[2], -a.c[3]}};
    return r;
}

/* Quaternion multiplication corresponding to SU(2) matrix product U(a)*U(b):
 * (a0*I + i a.sigma)(b0*I + i b.sigma) = (a0*b0 - a.b)*I + i*(a0*b + b0*a - a x b).sigma
 * Note the minus sign on (a x b) from sigma_j * sigma_k = delta_jk + i eps_jkl sigma_l => (i a).(i b) = -a.b - i(a x b).sigma!
 * Let's check associativity & inverse: conj(a*b) = conj(b)*conj(a), norm(a*b) = norm(a)*norm(b), standard Hamilton product uses + or - consistently! */
static inline Quat64 quat64_mul(Quat64 a, Quat64 b) {
    Quat64 r = {{
        a.c[0] * b.c[0] - a.c[1] * b.c[1] - a.c[2] * b.c[2] - a.c[3] * b.c[3],
        a.c[0] * b.c[1] + a.c[1] * b.c[0] + a.c[2] * b.c[3] - a.c[3] * b.c[2],
        a.c[0] * b.c[2] - a.c[1] * b.c[3] + a.c[2] * b.c[0] + a.c[3] * b.c[1],
        a.c[0] * b.c[3] + a.c[1] * b.c[2] - a.c[2] * b.c[1] + a.c[3] * b.c[0]
    }};
    return r;
}

static inline double quat64_dot(Quat64 a, Quat64 b) {
    return a.c[0] * b.c[0] + a.c[1] * b.c[1] + a.c[2] * b.c[2] + a.c[3] * b.c[3];
}

static inline double quat64_norm(Quat64 a) {
    return sqrt(quat64_dot(a, a));
}

static inline Quat64 quat64_normalize(Quat64 a) {
    double n = quat64_norm(a);
    if (n <= 0.0) return quat64_unit();
    double inv = 1.0 / n;
    Quat64 r = {{a.c[0] * inv, a.c[1] * inv, a.c[2] * inv, a.c[3] * inv}};
    return r;
}

bool su2_field64_init(SU2Field64 *f, int Lt, int Lx, int Ly, int Lz, bool hot_start, uint64_t seed);
void su2_field64_free(SU2Field64 *f);

bool su2_field32_init(SU2Field32 *f, int Lt, int Lx, int Ly, int Lz, bool hot_start, uint64_t seed);
bool su2_field32_init_nd(SU2Field32 *f, const int *L, int D, bool hot_start, uint64_t seed);
void su2_field32_free(SU2Field32 *f);
void su2_field32_from_field64(SU2Field32 *dst, const SU2Field64 *src);

Quat64 su2_field64_staple(const SU2Field64 *f, size_t site, int mu);
Quat32 su2_field32_staple(const SU2Field32 *f, size_t site, int mu);

/* Sample scalar radial variable x0 in [-1, 1] from density proportional to sqrt(1 - x0^2) * exp(alpha * x0),
 * using Creutz (alpha < 1.5) and Kennedy-Pendleton (alpha >= 1.5) exact rejection algorithms. */
double su2_sample_x0(double alpha, uint64_t *rng_state);
Quat64 su2_heatbath_link64(Quat64 staple, double beta, uint64_t *rng_state);
Quat64 su2_overrelax_link64(Quat64 u, Quat64 staple);

/* Full 1 HB + n_or OR sweep schedules */
void su2_field64_sweep(SU2Field64 *f, double beta, int n_or, uint64_t seed, uint64_t sweep_idx);
void su2_field32_sweep(SU2Field32 *f, double beta, int n_or, uint64_t seed, uint64_t sweep_idx);

/* Observables */
double su2_field64_mean_plaquette(const SU2Field64 *f);
double su2_field32_mean_plaquette(const SU2Field32 *f);
/* Mean spatial Polyakov loop (averaged over x, y, z winding directions and transverse coordinates):
 * (1/2) Tr P_i in [-1, 1] */
double su2_field32_spatial_polyakov_mean(const SU2Field32 *f, double dir_means_out[3]);
double su2_field32_max_norm_err(const SU2Field32 *f);

#endif /* SU2_QUAT_H */
