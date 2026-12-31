/*
 * Full 4D SU(2) CUDA Runner, ANISOTROPIC BOX (RTX 5060 Ti / Blackwell):
 *   - Per-axis extents <Lt> <Lx> <Ly> <Lz> instead of <Lt> <L>^3. Action, couplings, HB/OR
 *     sweep, smearing/blocking ladder and measurement set are the ones in su2_cuda_run.cu and
 *     src/su2/su2_measure.c, unchanged; only the geometry is generalised.
 *   - Identical SU2MV002 binary output (analysis/su2_spectroscopy.py already reads the four
 *     extents out of the header as D, L0, L1, L2, L3).
 *   - Identical atomic, 30s-throttled + fsync <out>.meta provenance sidecar.
 *
 * Purpose: fixed-transverse scan at beta = 2.700. Box 64 x 56 x 56 x L_w, L_w in {20, 28, 36, 40}:
 * the transverse extent (56) is held fixed while the wrapped (torelon) length L_w varies, so the
 * Luscher 1/L_w term is not degenerate with a transverse-squeezing correction.
 *
 * Axis convention (matches src/su2/su2_measure.c and the SU2MV002 header):
 *   axis 0 = t  (temporal, Lt), axis 1 = x (Lx), axis 2 = y (Ly), axis 3 = z (Lz).
 *   The three spatial axes are d = 0,1,2 <-> x,y,z. Site index s = ((t*Lx + x)*Ly + y)*Lz + z.
 *   The torelon (wrapped) axis is a spatial axis and is selected explicitly with --torelon-axis;
 *   it defaults to z and is never assumed silently.
 *
 * Build:
 *   nvcc -O3 -arch=sm_120 -D_POSIX_C_SOURCE=200809L \
 *     -DSU2_GIT_HEAD='"..."' -DSU2_GIT_DIRTY='"..."' -DSU2_BACKEND='"cuda"' \
 *     -o build/su2_cuda_run_aniso src/su2/su2_cuda_run_aniso.cu
 */
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <chrono>
#include "su2_provenance.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define CUDA_CHECK(call) do {                                      \
    cudaError_t err = (call);                                      \
    if (err != cudaSuccess) {                                      \
        fprintf(stderr, "CUDA error %s:%d: %s\n",                  \
                __FILE__, __LINE__, cudaGetErrorString(err));      \
        exit(1);                                                   \
    }                                                              \
} while (0)

#define MAX_SMEAR_LEVELS 4
#define N_A1_PER_LEVEL 5
#define N_E_PER_LEVEL 3

struct Q32 { float c[4]; };

static inline double now_sec() {
    using clk = std::chrono::steady_clock;
    return std::chrono::duration<double>(clk::now().time_since_epoch()).count();
}

__device__ __forceinline__ uint64_t splitmix64_d(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

__device__ __forceinline__ uint64_t lattice_rng_word_d(
    uint64_t seed, uint64_t sweep, uint32_t color, uint64_t site) {
    uint64_t h = splitmix64_d(seed ^ (sweep * 0x9e3779b97f4a7c15ULL));
    h = splitmix64_d(h ^ ((uint64_t)color * 0xbf58476d1ce4e5b9ULL));
    return splitmix64_d(h ^ site);
}

__device__ __forceinline__ double rng_u01_d(uint64_t *st) {
    *st += 0x9e3779b97f4a7c15ULL;
    uint64_t w = *st;
    w = (w ^ (w >> 30)) * 0xbf58476d1ce4e5b9ULL;
    w = (w ^ (w >> 27)) * 0x94d049bb133111ebULL;
    w = w ^ (w >> 31);
    return ((double)(w >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

__device__ __forceinline__ void q32_mul_f(
    float a0, float a1, float a2, float a3,
    float b0, float b1, float b2, float b3,
    float *r0, float *r1, float *r2, float *r3) {
    *r0 = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3;
    *r1 = a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2;
    *r2 = a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1;
    *r3 = a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0;
}

__device__ __forceinline__ Q32 q32_prod(Q32 a, Q32 b) {
    Q32 r;
    q32_mul_f(a.c[0], a.c[1], a.c[2], a.c[3], b.c[0], b.c[1], b.c[2], b.c[3],
              &r.c[0], &r.c[1], &r.c[2], &r.c[3]);
    return r;
}

__device__ __forceinline__ Q32 q32_conj(Q32 a) {
    Q32 r = {{a.c[0], -a.c[1], -a.c[2], -a.c[3]}};
    return r;
}

__device__ __forceinline__ Q32 q32_unit() {
    Q32 r = {{1.0f, 0.0f, 0.0f, 0.0f}};
    return r;
}

__device__ __forceinline__ double q32_dot(Q32 a, Q32 b) {
    return (double)a.c[0] * b.c[0] + (double)a.c[1] * b.c[1] +
           (double)a.c[2] * b.c[2] + (double)a.c[3] * b.c[3];
}

__device__ __forceinline__ Q32 q32_proj_su2(Q32 cand, Q32 fallback) {
    double n2 = q32_dot(cand, cand);
    if (n2 <= 1e-24) return fallback;
    float inv = (float)(1.0 / sqrt(n2));
    Q32 r = {{cand.c[0] * inv, cand.c[1] * inv, cand.c[2] * inv, cand.c[3] * inv}};
    return r;
}

/* Full 4D site index, per-axis extents: s = ((t*Lx + x)*Ly + y)*Lz + z.
 * Identical to the cubic site4_idx(t,x,y,z,L) of su2_cuda_run.cu when Lx == Ly == Lz == L. */
__device__ __forceinline__ size_t site4_idx(int t, int x, int y, int z, int Lx, int Ly, int Lz) {
    return (size_t)(((t * Lx + x) * Ly + y) * Lz + z);
}

/* Inverse of site4_idx: s -> (t, x, y, z). */
__device__ __forceinline__ void site4_decode(size_t s, int Lx, int Ly, int Lz,
                                             int *t, int *x, int *y, int *z) {
    *z = (int)(s % (size_t)Lz); size_t tmp = s / (size_t)Lz;
    *y = (int)(tmp % (size_t)Ly); tmp /= (size_t)Ly;
    *x = (int)(tmp % (size_t)Lx);
    *t = (int)(tmp / (size_t)Lx);
}

/* 3D spatial site index, per-axis extents: s3 = (x*Ly + y)*Lz + z. */
__device__ __forceinline__ size_t idx3_aniso(int Lx, int Ly, int Lz, int x, int y, int z) {
    x %= Lx; if (x < 0) x += Lx;
    y %= Ly; if (y < 0) y += Ly;
    z %= Lz; if (z < 0) z += Lz;
    return (size_t)((x * Ly + y) * Lz + z);
}

__device__ __forceinline__ size_t step3_aniso(int Lx, int Ly, int Lz, int x, int y, int z, int d, int delta) {
    if (d == 0) x += delta;
    else if (d == 1) y += delta;
    else z += delta;
    return idx3_aniso(Lx, Ly, Lz, x, y, z);
}

/* ==================== HB + OR Sweep Kernels ==================== */

__device__ __forceinline__ void load_staple_reg(
    const float * __restrict__ q0, const float * __restrict__ q1,
    const float * __restrict__ q2, const float * __restrict__ q3,
    int Lt, int Lx, int Ly, int Lz, size_t vol, int t, int x, int y, int z, int mu,
    float *s0, float *s1, float *s2, float *s3) {
    int c[4] = {t, x, y, z};
    int dim[4] = {Lt, Lx, Ly, Lz};
    float a0 = 0.0f, a1 = 0.0f, a2 = 0.0f, a3 = 0.0f;
    int cm[4] = {t, x, y, z};
    cm[mu] = (c[mu] + 1 == dim[mu]) ? 0 : c[mu] + 1;
    size_t xpm = site4_idx(cm[0], cm[1], cm[2], cm[3], Lx, Ly, Lz);
    size_t s = site4_idx(t, x, y, z, Lx, Ly, Lz);

    #pragma unroll
    for (int nu = 0; nu < 4; ++nu) {
        if (nu == mu) continue;
        int cp[4] = {t, x, y, z};
        cp[nu] = (c[nu] + 1 == dim[nu]) ? 0 : c[nu] + 1;
        size_t xpn = site4_idx(cp[0], cp[1], cp[2], cp[3], Lx, Ly, Lz);
        size_t i0 = (size_t)nu * vol + s;
        size_t i1 = (size_t)mu * vol + xpn;
        size_t i2 = (size_t)nu * vol + xpm;
        float t0, t1, t2, t3, f0, f1, f2, f3;
        q32_mul_f(q0[i0], q1[i0], q2[i0], q3[i0], q0[i1], q1[i1], q2[i1], q3[i1], &t0, &t1, &t2, &t3);
        q32_mul_f(t0, t1, t2, t3, q0[i2], -q1[i2], -q2[i2], -q3[i2], &f0, &f1, &f2, &f3);

        int cn[4] = {t, x, y, z};
        cn[nu] = (c[nu] == 0) ? dim[nu] - 1 : c[nu] - 1;
        size_t xmn = site4_idx(cn[0], cn[1], cn[2], cn[3], Lx, Ly, Lz);
        int cnm[4] = {cn[0], cn[1], cn[2], cn[3]};
        cnm[mu] = (cn[mu] + 1 == dim[mu]) ? 0 : cn[mu] + 1;
        size_t xmnpm = site4_idx(cnm[0], cnm[1], cnm[2], cnm[3], Lx, Ly, Lz);
        size_t i3 = (size_t)nu * vol + xmn;
        size_t i4 = (size_t)mu * vol + xmn;
        size_t i5 = (size_t)nu * vol + xmnpm;
        float k0, k1, k2, k3;
        q32_mul_f(q0[i3], -q1[i3], -q2[i3], -q3[i3], q0[i4], q1[i4], q2[i4], q3[i4], &t0, &t1, &t2, &t3);
        q32_mul_f(t0, t1, t2, t3, q0[i5], q1[i5], q2[i5], q3[i5], &k0, &k1, &k2, &k3);
        a0 += f0 + k0; a1 += f1 + k1; a2 += f2 + k2; a3 += f3 + k3;
    }
    *s0 = a0; *s1 = a1; *s2 = a2; *s3 = a3;
}

__device__ __forceinline__ double sample_x0_d(double alpha, uint64_t *st) {
    if (alpha < 1.5) {
        double e_neg2 = exp(-2.0 * alpha);
        for (;;) {
            double r1 = rng_u01_d(st);
            double x0 = 1.0 + log(e_neg2 + r1 * (1.0 - e_neg2)) / alpha;
            if (x0 < -1.0) x0 = -1.0; if (x0 > 1.0) x0 = 1.0;
            double r2 = rng_u01_d(st);
            if (r2 * r2 <= 1.0 - x0 * x0) return x0;
        }
    } else {
        for (;;) {
            double r1 = rng_u01_d(st), r2 = rng_u01_d(st);
            double r3 = rng_u01_d(st), r4 = rng_u01_d(st);
            double c = cos(2.0 * M_PI * r3);
            double d2 = -(log(r1) + log(r2) * c * c) / (2.0 * alpha);
            if (d2 <= 1.0 && r4 * r4 <= 1.0 - d2) {
                double x0 = 1.0 - 2.0 * d2;
                return (x0 < -1.0) ? -1.0 : (x0 > 1.0 ? 1.0 : x0);
            }
        }
    }
}

__global__ void su2_hb_kernel(
    float * __restrict__ q0, float * __restrict__ q1,
    float * __restrict__ q2, float * __restrict__ q3,
    int Lt, int Lx, int Ly, int Lz, size_t vol, int mu, int par,
    double beta, uint64_t seed, uint64_t sweep_idx) {
    size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= vol) return;
    int t, x, y, z;
    site4_decode(s, Lx, Ly, Lz, &t, &x, &y, &z);
    if (((t + x + y + z) & 1) != par) return;

    float s0, s1, s2, s3;
    load_staple_reg(q0, q1, q2, q3, Lt, Lx, Ly, Lz, vol, t, x, y, z, mu, &s0, &s1, &s2, &s3);
    double k = sqrt((double)s0 * s0 + (double)s1 * s1 + (double)s2 * s2 + (double)s3 * s3);
    uint64_t rng = lattice_rng_word_d(seed, sweep_idx, (uint32_t)(mu * 2 + par), (uint64_t)s);
    double alpha = beta * k;
    if (alpha <= 1e-12 || k <= 1e-15) return;

    double x0 = sample_x0_d(alpha, &rng);
    double r_perp = sqrt(fmax(0.0, 1.0 - x0 * x0));
    double v1, v2, ss;
    do {
        v1 = 2.0 * rng_u01_d(&rng) - 1.0;
        v2 = 2.0 * rng_u01_d(&rng) - 1.0;
        ss = v1 * v1 + v2 * v2;
    } while (ss >= 1.0 || ss <= 0.0);
    double ff = 2.0 * sqrt(1.0 - ss);
    float a0 = (float)x0, a1 = (float)(r_perp * v1 * ff);
    float a2 = (float)(r_perp * v2 * ff), a3 = (float)(r_perp * (1.0 - 2.0 * ss));

    float inv_k = (float)(1.0 / k);
    float r0, r1, r2, r3;
    q32_mul_f(a0, a1, a2, a3, s0 * inv_k, s1 * inv_k, s2 * inv_k, s3 * inv_k, &r0, &r1, &r2, &r3);
    float inv_r = rsqrtf(r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3);
    size_t l = (size_t)mu * vol + s;
    q0[l] = r0 * inv_r; q1[l] = r1 * inv_r; q2[l] = r2 * inv_r; q3[l] = r3 * inv_r;
}

__global__ void su2_or_kernel(
    float * __restrict__ q0, float * __restrict__ q1,
    float * __restrict__ q2, float * __restrict__ q3,
    int Lt, int Lx, int Ly, int Lz, size_t vol, int mu, int par) {
    size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= vol) return;
    int t, x, y, z;
    site4_decode(s, Lx, Ly, Lz, &t, &x, &y, &z);
    if (((t + x + y + z) & 1) != par) return;

    float s0, s1, s2, s3;
    load_staple_reg(q0, q1, q2, q3, Lt, Lx, Ly, Lz, vol, t, x, y, z, mu, &s0, &s1, &s2, &s3);
    float k2 = s0 * s0 + s1 * s1 + s2 * s2 + s3 * s3;
    if (k2 <= 1e-20f) return;
    size_t l = (size_t)mu * vol + s;
    float u0 = q0[l], u1 = q1[l], u2 = q2[l], u3 = q3[l];
    float coeff = 2.0f * (u0 * s0 + u1 * s1 + u2 * s2 + u3 * s3) / k2;
    float r0 = coeff * s0 - u0, r1 = coeff * s1 - u1;
    float r2 = coeff * s2 - u2, r3 = coeff * s3 - u3;
    float inv_r = rsqrtf(r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3);
    q0[l] = r0 * inv_r; q1[l] = r1 * inv_r; q2[l] = r2 * inv_r; q3[l] = r3 * inv_r;
}

/* One synchronous Wilson gradient-flow step (dt = eps) projected onto S^3.
 * Uses src -> dst so all sites update simultaneously (gauge-covariant Euler flow). */
__global__ void su2_flow_step_kernel(
    const float * __restrict__ sq0, const float * __restrict__ sq1,
    const float * __restrict__ sq2, const float * __restrict__ sq3,
    float * __restrict__ dq0, float * __restrict__ dq1,
    float * __restrict__ dq2, float * __restrict__ dq3,
    int Lt, int Lx, int Ly, int Lz, size_t vol, int mu, float eps) {
    size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= vol) return;
    int t, x, y, z;
    site4_decode(s, Lx, Ly, Lz, &t, &x, &y, &z);

    float s0, s1, s2, s3;
    load_staple_reg(sq0, sq1, sq2, sq3, Lt, Lx, Ly, Lz, vol, t, x, y, z, mu, &s0, &s1, &s2, &s3);
    size_t l = (size_t)mu * vol + s;
    float u0 = sq0[l], u1 = sq1[l], u2 = sq2[l], u3 = sq3[l];
    /* Tangent component of the staple sum: s - (u.s) u */
    float dot = u0 * s0 + u1 * s1 + u2 * s2 + u3 * s3;
    float r0 = u0 + eps * (s0 - dot * u0);
    float r1 = u1 + eps * (s1 - dot * u1);
    float r2 = u2 + eps * (s2 - dot * u2);
    float r3 = u3 + eps * (s3 - dot * u3);
    float inv_r = rsqrtf(r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3);
    dq0[l] = r0 * inv_r; dq1[l] = r1 * inv_r; dq2[l] = r2 * inv_r; dq3[l] = r3 * inv_r;
}

__global__ void su2_plaq_kernel(
    const float * __restrict__ q0, const float * __restrict__ q1,
    const float * __restrict__ q2, const float * __restrict__ q3,
    int Lt, int Lx, int Ly, int Lz, size_t vol, double *out_sum) {
    size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= vol) return;
    int t, x, y, z;
    site4_decode(s, Lx, Ly, Lz, &t, &x, &y, &z);
    int c[4] = {t, x, y, z};
    int dim[4] = {Lt, Lx, Ly, Lz};
    double acc = 0.0;
    for (int mu = 0; mu < 4; ++mu) {
        int cm[4] = {t, x, y, z};
        cm[mu] = (c[mu] + 1 == dim[mu]) ? 0 : c[mu] + 1;
        size_t xpm = site4_idx(cm[0], cm[1], cm[2], cm[3], Lx, Ly, Lz);
        size_t im = (size_t)mu * vol + s;
        for (int nu = mu + 1; nu < 4; ++nu) {
            int cn[4] = {t, x, y, z};
            cn[nu] = (c[nu] + 1 == dim[nu]) ? 0 : c[nu] + 1;
            size_t xpn = site4_idx(cn[0], cn[1], cn[2], cn[3], Lx, Ly, Lz);
            size_t in_xpm = (size_t)nu * vol + xpm;
            size_t in_s = (size_t)nu * vol + s;
            size_t im_xpn = (size_t)mu * vol + xpn;
            float t0, t1, t2, t3, b0, b1, b2, b3;
            q32_mul_f(q0[im], q1[im], q2[im], q3[im], q0[in_xpm], q1[in_xpm], q2[in_xpm], q3[in_xpm], &t0, &t1, &t2, &t3);
            q32_mul_f(q0[in_s], q1[in_s], q2[in_s], q3[in_s], q0[im_xpn], q1[im_xpn], q2[im_xpn], q3[im_xpn], &b0, &b1, &b2, &b3);
            acc += (double)t0 * b0 + (double)t1 * b1 + (double)t2 * b2 + (double)t3 * b3;
        }
    }
    atomicAdd(out_sum, acc);
}

/* ==================== Clover-free Plaquette Topological Charge Q ==================== */
/* Q = -(1 / 2 pi^2) * sum_x [ (q_01 . q_23) - (q_02 . q_13) + (q_03 . q_12) ] */
__device__ __forceinline__ void plaq_vec(
    const float * __restrict__ q0, const float * __restrict__ q1,
    const float * __restrict__ q2, const float * __restrict__ q3,
    int Lt, int Lx, int Ly, int Lz, size_t vol, int t, int x, int y, int z, int mu, int nu,
    float *vx, float *vy, float *vz) {
    int c[4] = {t, x, y, z};
    int dim[4] = {Lt, Lx, Ly, Lz};
    size_t s = site4_idx(t, x, y, z, Lx, Ly, Lz);
    int cm[4] = {t, x, y, z}; cm[mu] = (c[mu] + 1 == dim[mu]) ? 0 : c[mu] + 1;
    int cn[4] = {t, x, y, z}; cn[nu] = (c[nu] + 1 == dim[nu]) ? 0 : c[nu] + 1;
    size_t xpm = site4_idx(cm[0], cm[1], cm[2], cm[3], Lx, Ly, Lz);
    size_t xpn = site4_idx(cn[0], cn[1], cn[2], cn[3], Lx, Ly, Lz);
    size_t im = (size_t)mu * vol + s;
    size_t in_xpm = (size_t)nu * vol + xpm;
    size_t in_s = (size_t)nu * vol + s;
    size_t im_xpn = (size_t)mu * vol + xpn;
    float t0, t1, t2, t3, b0, b1, b2, b3, p0, p1, p2, p3;
    q32_mul_f(q0[im], q1[im], q2[im], q3[im], q0[in_xpm], q1[in_xpm], q2[in_xpm], q3[in_xpm], &t0, &t1, &t2, &t3);
    q32_mul_f(q0[in_s], q1[in_s], q2[in_s], q3[in_s], q0[im_xpn], q1[im_xpn], q2[im_xpn], q3[im_xpn], &b0, &b1, &b2, &b3);
    q32_mul_f(t0, t1, t2, t3, b0, -b1, -b2, -b3, &p0, &p1, &p2, &p3);
    *vx = p1; *vy = p2; *vz = p3;
}

__global__ void su2_topo_q_kernel(
    const float * __restrict__ q0, const float * __restrict__ q1,
    const float * __restrict__ q2, const float * __restrict__ q3,
    int Lt, int Lx, int Ly, int Lz, size_t vol, double * __restrict__ out_q) {
    size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= vol) return;
    int t, x, y, z;
    site4_decode(s, Lx, Ly, Lz, &t, &x, &y, &z);
    float a[3], b[3];
    double acc = 0.0;
    plaq_vec(q0, q1, q2, q3, Lt, Lx, Ly, Lz, vol, t, x, y, z, 0, 1, &a[0], &a[1], &a[2]);
    plaq_vec(q0, q1, q2, q3, Lt, Lx, Ly, Lz, vol, t, x, y, z, 2, 3, &b[0], &b[1], &b[2]);
    acc += (double)a[0] * b[0] + (double)a[1] * b[1] + (double)a[2] * b[2];
    plaq_vec(q0, q1, q2, q3, Lt, Lx, Ly, Lz, vol, t, x, y, z, 0, 2, &a[0], &a[1], &a[2]);
    plaq_vec(q0, q1, q2, q3, Lt, Lx, Ly, Lz, vol, t, x, y, z, 1, 3, &b[0], &b[1], &b[2]);
    acc -= (double)a[0] * b[0] + (double)a[1] * b[1] + (double)a[2] * b[2];
    plaq_vec(q0, q1, q2, q3, Lt, Lx, Ly, Lz, vol, t, x, y, z, 0, 3, &a[0], &a[1], &a[2]);
    plaq_vec(q0, q1, q2, q3, Lt, Lx, Ly, Lz, vol, t, x, y, z, 1, 2, &b[0], &b[1], &b[2]);
    acc += (double)a[0] * b[0] + (double)a[1] * b[1] + (double)a[2] * b[2];
    atomicAdd(out_q, -acc / (2.0 * 3.14159265358979323846 * 3.14159265358979323846));
}

/* ==================== 3D Spatial Extract / APE / Teper / Operators ==================== */

__global__ void extract_spatial_kernel(
    const float * __restrict__ q0, const float * __restrict__ q1,
    const float * __restrict__ q2, const float * __restrict__ q3,
    size_t vol, size_t vol3, Q32 * __restrict__ out) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = 3 * vol;
    if (idx >= total) return;
    size_t t = idx / (3 * vol3);
    size_t rem = idx % (3 * vol3);
    size_t d = rem / vol3;
    size_t s3 = rem % vol3;
    size_t s = t * vol3 + s3;
    size_t l = (d + 1) * vol + s;
    Q32 q = {{q0[l], q1[l], q2[l], q3[l]}};
    out[idx] = q;
}

__global__ void ape_smear_kernel(
    const Q32 * __restrict__ src, Q32 * __restrict__ dst,
    int Lt, int Lx, int Ly, int Lz, size_t vol3, int span, float w_self, float w_stap) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)Lt * 3 * vol3;
    if (idx >= total) return;
    size_t t = idx / (3 * vol3);
    size_t rem = idx % (3 * vol3);
    int d = (int)(rem / vol3);
    size_t s = rem % vol3;
    int z = (int)(s % (size_t)Lz); size_t tmp = s / (size_t)Lz;
    int y = (int)(tmp % (size_t)Ly);
    int x = (int)(tmp / (size_t)Ly);

    const Q32 *slice_in = src + t * 3 * vol3;
    const Q32 *ud = slice_in + (size_t)d * vol3;
    size_t s_pd = step3_aniso(Lx, Ly, Lz, x, y, z, d, span);
    Q32 stap = {{0.0f, 0.0f, 0.0f, 0.0f}};
    for (int e = 0; e < 3; ++e) {
        if (e == d) continue;
        const Q32 *ue = slice_in + (size_t)e * vol3;
        size_t s_pe = step3_aniso(Lx, Ly, Lz, x, y, z, e, span);
        Q32 fwd = q32_prod(q32_prod(ue[s], ud[s_pe]), q32_conj(ue[s_pd]));
        size_t s_me = step3_aniso(Lx, Ly, Lz, x, y, z, e, -span);
        int mx = x - (e == 0 ? span : 0), my = y - (e == 1 ? span : 0), mz = z - (e == 2 ? span : 0);
        size_t s_me_pd = step3_aniso(Lx, Ly, Lz, mx, my, mz, d, span);
        Q32 bwd = q32_prod(q32_prod(q32_conj(ue[s_me]), ud[s_me]), ue[s_me_pd]);
        for (int c = 0; c < 4; ++c) stap.c[c] += fwd.c[c] + bwd.c[c];
    }
    Q32 u0 = ud[s];
    Q32 cand = {{w_self * u0.c[0] + w_stap * stap.c[0], w_self * u0.c[1] + w_stap * stap.c[1],
                 w_self * u0.c[2] + w_stap * stap.c[2], w_self * u0.c[3] + w_stap * stap.c[3]}};
    dst[idx] = q32_proj_su2(cand, u0);
}

__global__ void teper_block_kernel(
    const Q32 * __restrict__ src, Q32 * __restrict__ dst,
    int Lt, int Lx, int Ly, int Lz, size_t vol3, int span, float w_self, float w_stap) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)Lt * 3 * vol3;
    if (idx >= total) return;
    size_t t = idx / (3 * vol3);
    size_t rem = idx % (3 * vol3);
    int d = (int)(rem / vol3);
    size_t s = rem % vol3;
    int z = (int)(s % (size_t)Lz); size_t tmp = s / (size_t)Lz;
    int y = (int)(tmp % (size_t)Ly);
    int x = (int)(tmp / (size_t)Ly);

    const Q32 *slice_in = src + t * 3 * vol3;
    const Q32 *ud = slice_in + (size_t)d * vol3;
    size_t s_d1 = step3_aniso(Lx, Ly, Lz, x, y, z, d, span);
    size_t s_d2 = step3_aniso(Lx, Ly, Lz, x, y, z, d, 2 * span);
    Q32 straight = q32_prod(ud[s], ud[s_d1]);
    Q32 stap = {{0.0f, 0.0f, 0.0f, 0.0f}};
    for (int e = 0; e < 3; ++e) {
        if (e == d) continue;
        const Q32 *ue = slice_in + (size_t)e * vol3;
        int px = x + (e == 0 ? span : 0), py = y + (e == 1 ? span : 0), pz = z + (e == 2 ? span : 0);
        size_t s_pe = idx3_aniso(Lx, Ly, Lz, px, py, pz);
        size_t s_pe_d1 = step3_aniso(Lx, Ly, Lz, px, py, pz, d, span);
        Q32 fwd = q32_prod(q32_prod(ue[s], q32_prod(ud[s_pe], ud[s_pe_d1])), q32_conj(ue[s_d2]));
        int mx = x - (e == 0 ? span : 0), my = y - (e == 1 ? span : 0), mz = z - (e == 2 ? span : 0);
        size_t s_me = idx3_aniso(Lx, Ly, Lz, mx, my, mz);
        size_t s_me_d1 = step3_aniso(Lx, Ly, Lz, mx, my, mz, d, span);
        size_t s_me_d2 = step3_aniso(Lx, Ly, Lz, mx, my, mz, d, 2 * span);
        Q32 bwd = q32_prod(q32_prod(q32_conj(ue[s_me]), q32_prod(ud[s_me], ud[s_me_d1])), ue[s_me_d2]);
        for (int c = 0; c < 4; ++c) stap.c[c] += fwd.c[c] + bwd.c[c];
    }
    Q32 cand = {{w_self * straight.c[0] + w_stap * stap.c[0], w_self * straight.c[1] + w_stap * stap.c[1],
                 w_self * straight.c[2] + w_stap * stap.c[2], w_self * straight.c[3] + w_stap * stap.c[3]}};
    dst[idx] = q32_proj_su2(cand, straight);
}

__device__ __forceinline__ double loop_planar_d(
    const Q32 *slice, int Lx, int Ly, int Lz, size_t vol3,
    int x, int y, int z, int span, int d1, int r1, int d2, int r2) {
    const Q32 *u1 = slice + (size_t)d1 * vol3;
    const Q32 *u2 = slice + (size_t)d2 * vol3;
    Q32 p_top = q32_unit(); int cx = x, cy = y, cz = z;
    for (int i = 0; i < r1; ++i) { p_top = q32_prod(p_top, u1[idx3_aniso(Lx, Ly, Lz, cx, cy, cz)]); if (d1 == 0) cx += span; else if (d1 == 1) cy += span; else cz += span; }
    for (int j = 0; j < r2; ++j) { p_top = q32_prod(p_top, u2[idx3_aniso(Lx, Ly, Lz, cx, cy, cz)]); if (d2 == 0) cx += span; else if (d2 == 1) cy += span; else cz += span; }
    Q32 p_bot = q32_unit(); cx = x; cy = y; cz = z;
    for (int j = 0; j < r2; ++j) { p_bot = q32_prod(p_bot, u2[idx3_aniso(Lx, Ly, Lz, cx, cy, cz)]); if (d2 == 0) cx += span; else if (d2 == 1) cy += span; else cz += span; }
    for (int i = 0; i < r1; ++i) { p_bot = q32_prod(p_bot, u1[idx3_aniso(Lx, Ly, Lz, cx, cy, cz)]); if (d1 == 0) cx += span; else if (d1 == 1) cy += span; else cz += span; }
    return q32_dot(p_top, p_bot);
}

__device__ __forceinline__ double loop_hex_d(
    const Q32 *slice, int Lx, int Ly, int Lz, size_t vol3,
    int x, int y, int z, int span, int d1, int d2, int d3) {
    const Q32 *u1 = slice + (size_t)d1 * vol3;
    const Q32 *u2 = slice + (size_t)d2 * vol3;
    const Q32 *u3 = slice + (size_t)d3 * vol3;
    size_t s0 = idx3_aniso(Lx, Ly, Lz, x, y, z);
    int ax1 = x + (d1 == 0 ? span : 0), ay1 = y + (d1 == 1 ? span : 0), az1 = z + (d1 == 2 ? span : 0);
    int ax2 = ax1 + (d2 == 0 ? span : 0), ay2 = ay1 + (d2 == 1 ? span : 0), az2 = az1 + (d2 == 2 ? span : 0);
    Q32 pa = q32_prod(q32_prod(u1[s0], u2[idx3_aniso(Lx, Ly, Lz, ax1, ay1, az1)]), u3[idx3_aniso(Lx, Ly, Lz, ax2, ay2, az2)]);
    int bx1 = x + (d3 == 0 ? span : 0), by1 = y + (d3 == 1 ? span : 0), bz1 = z + (d3 == 2 ? span : 0);
    int bx2 = bx1 + (d2 == 0 ? span : 0), by2 = by1 + (d2 == 1 ? span : 0), bz2 = bz1 + (d2 == 2 ? span : 0);
    Q32 pb = q32_prod(q32_prod(u3[s0], u2[idx3_aniso(Lx, Ly, Lz, bx1, by1, bz1)]), u1[idx3_aniso(Lx, Ly, Lz, bx2, by2, bz2)]);
    return q32_dot(pa, pb);
}

/* One block per time slice t: simple, exact reduction into a1_ops/e1_ops/e2_ops. */
__global__ void measure_contractible_kernel(
    const Q32 * __restrict__ src, int Lt, int Lx, int Ly, int Lz, size_t vol3, int span, int level,
    double * __restrict__ a1_ops, double * __restrict__ e1_ops, double * __restrict__ e2_ops) {
    int t = blockIdx.x;
    if (t >= Lt) return;
    const Q32 *slice = src + (size_t)t * 3 * vol3;
    double loc[10] = {0};
    for (size_t s = threadIdx.x; s < vol3; s += blockDim.x) {
        int z = (int)(s % (size_t)Lz); size_t tmp = s / (size_t)Lz;
        int y = (int)(tmp % (size_t)Ly);
        int x = (int)(tmp / (size_t)Ly);
        loc[0] += loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 1, 1);
        loc[1] += loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 2, 1);
        loc[2] += loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 1, 2, 1);
        loc[3] += 0.5 * (loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 1, 2) +
                         loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 2, 1, 1));
        loc[4] += 0.5 * (loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 2, 2) +
                         loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 2, 2, 1));
        loc[5] += 0.5 * (loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 1, 2, 2) +
                         loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 2, 2, 1));
        loc[6] += loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 2, 1, 2);
        loc[7] += loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 2, 2, 2);
        loc[8] += loop_planar_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 2, 2, 2);
        loc[9] += (loop_hex_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 2) +
                   loop_hex_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 2, 0) +
                   loop_hex_d(slice, Lx, Ly, Lz, vol3, x, y, z, span, 2, 0, 1)) / 3.0;
    }
    __shared__ double sh[10][256];
    for (int i = 0; i < 10; ++i) sh[i][threadIdx.x] = loc[i];
    __syncthreads();
    for (int off = blockDim.x / 2; off > 0; off >>= 1) {
        if (threadIdx.x < off)
            for (int i = 0; i < 10; ++i) sh[i][threadIdx.x] += sh[i][threadIdx.x + off];
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        double iv = 1.0 / (double)vol3;
        double w11xy = sh[0][0]*iv, w11xz = sh[1][0]*iv, w11yz = sh[2][0]*iv;
        double w12xy = sh[3][0]*iv, w12xz = sh[4][0]*iv, w12yz = sh[5][0]*iv;
        double w22xy = sh[6][0]*iv, w22xz = sh[7][0]*iv, w22yz = sh[8][0]*iv;
        double ch = sh[9][0]*iv;
        const double is2 = 0.70710678118654752440;
        const double is6 = 0.40824829046386301637;
        int ba = level * N_A1_PER_LEVEL;
        a1_ops[(ba + 0) * Lt + t] = (w11xy + w11xz + w11yz) / 3.0;
        a1_ops[(ba + 1) * Lt + t] = (w12xy + w12xz + w12yz) / 3.0;
        a1_ops[(ba + 2) * Lt + t] = (w22xy + w22xz + w22yz) / 3.0;
        a1_ops[(ba + 3) * Lt + t] = ch;
        int be = level * N_E_PER_LEVEL;
        e1_ops[(be + 0) * Lt + t] = (w11xy - w11xz) * is2;
        e1_ops[(be + 1) * Lt + t] = (w12xy - w12xz) * is2;
        e1_ops[(be + 2) * Lt + t] = (w22xy - w22xz) * is2;
        e2_ops[(be + 0) * Lt + t] = (2.0 * w11yz - w11xy - w11xz) * is6;
        e2_ops[(be + 1) * Lt + t] = (2.0 * w12yz - w12xy - w12xz) * is6;
        e2_ops[(be + 2) * Lt + t] = (2.0 * w22yz - w22xy - w22xz) * is6;
    }
}

/* Winding Polyakov loops along each spatial axis d = 0,1,2 at super-link span `span`.
 * The number of steps along axis d is L_d / span, so the loop winds the torus exactly once and
 * closes only when span divides L_d. The host enforces that for every span it launches (see
 * schedule_span_ok()); a span that does not divide an extent would silently produce an open
 * path, not a Polyakov loop, so it is refused before the run rather than measured. */
__global__ void measure_polyakov_kernel(
    const Q32 * __restrict__ src, int Lt, int Lx, int Ly, int Lz, size_t vol3, int span, int level,
    double * __restrict__ a1_ops, double * __restrict__ poly_odd) {
    int t = blockIdx.x;
    if (t >= Lt) return;
    const Q32 *slice = src + (size_t)t * 3 * vol3;
    double loc[3] = {0.0, 0.0, 0.0};
    for (int d = 0; d < 3; ++d) {
        int Ld = (d == 0) ? Lx : ((d == 1) ? Ly : Lz);
        int a = (d == 0) ? Ly : Lx;               /* first transverse extent  */
        int b = (d == 0) ? Lz : ((d == 1) ? Lz : Ly); /* second transverse extent */
        int n_steps = Ld / span;
        size_t n_lines = (size_t)span * (size_t)a * (size_t)b;
        const Q32 *ud = slice + (size_t)d * vol3;
        for (size_t li = threadIdx.x; li < n_lines; li += blockDim.x) {
            int c2 = (int)(li % (size_t)b); size_t tmp = li / (size_t)b;
            int c1 = (int)(tmp % (size_t)a);
            int rem = (int)(tmp / (size_t)a);
            Q32 p = q32_unit();
            for (int k = 0; k < n_steps; ++k) {
                int pos = rem + k * span;
                int x = (d == 0) ? pos : c1;
                int y = (d == 0) ? c1 : ((d == 1) ? pos : c2);
                int z = (d == 2) ? pos : c2;
                p = q32_prod(p, ud[idx3_aniso(Lx, Ly, Lz, x, y, z)]);
            }
            loc[d] += (double)p.c[0];
        }
    }
    __shared__ double sh[3][256];
    for (int d = 0; d < 3; ++d) sh[d][threadIdx.x] = loc[d];
    __syncthreads();
    for (int off = blockDim.x / 2; off > 0; off >>= 1) {
        if (threadIdx.x < off)
            for (int d = 0; d < 3; ++d) sh[d][threadIdx.x] += sh[d][threadIdx.x + off];
        __syncthreads();
    }
    if (threadIdx.x == 0) {
        int n_lines0 = (int)((size_t)span * (size_t)Ly * (size_t)Lz);
        int n_lines1 = (int)((size_t)Lx * (size_t)span * (size_t)Lz);
        int n_lines2 = (int)((size_t)Lx * (size_t)Ly * (size_t)span);
        double px = sh[0][0] / (double)n_lines0;
        double py = sh[1][0] / (double)n_lines1;
        double pz = sh[2][0] / (double)n_lines2;
        int ba = level * N_A1_PER_LEVEL;
        a1_ops[(ba + 4) * Lt + t] = (px * px + py * py + pz * pz) / 3.0;
        poly_odd[(level * 3 + 0) * Lt + t] = px;
        poly_odd[(level * 3 + 1) * Lt + t] = py;
        poly_odd[(level * 3 + 2) * Lt + t] = pz;
    }
}

static void launch_ape(Q32 *cur, Q32 *nxt, int Lt, int Lx, int Ly, int Lz, size_t vol3, int span, double alpha) {
    size_t total = (size_t)Lt * 3 * vol3;
    int threads = 256;
    int blocks = (int)((total + threads - 1) / threads);
    float w_self = (float)(1.0 - alpha);
    float w_stap = (float)(alpha / 4.0);
    ape_smear_kernel<<<blocks, threads>>>(cur, nxt, Lt, Lx, Ly, Lz, vol3, span, w_self, w_stap);
}

static void launch_teper(Q32 *cur, Q32 *nxt, int Lt, int Lx, int Ly, int Lz, size_t vol3, int span, double alpha) {
    size_t total = (size_t)Lt * 3 * vol3;
    int threads = 256;
    int blocks = (int)((total + threads - 1) / threads);
    float w_self = (float)(1.0 - alpha);
    float w_stap = (float)(alpha / 4.0);
    teper_block_kernel<<<blocks, threads>>>(cur, nxt, Lt, Lx, Ly, Lz, vol3, span, w_self, w_stap);
}

/* Smearing/blocking ladder. Mirrors su2_measure_smeared_ops() in src/su2/su2_measure.c, with the
 * regime flags taken from that file's own rule:
 *   fine = (Lx >= 22)                                    scaling-window regime
 *   div4 = (Lx % 4 == 0 && Ly % 4 == 0 && Lz % 4 == 0)   span-4 Polyakov levels available
 *   div8 = (Lx % 8 == 0 && Ly % 8 == 0 && Lz % 8 == 0)   span-8 Polyakov levels available
 * i.e. a span is only used for a winding loop when it divides EVERY spatial extent, which is what
 * keeps every Polyakov loop a closed single-winding loop. `div8_mode` lets the caller force the
 * span-8 branch off (or on) so a scan can hold the operator ladder fixed across volumes. */
static void measure_smeared_gpu(
    const float *dq0, const float *dq1, const float *dq2, const float *dq3,
    Q32 *buf_a, Q32 *buf_b, Q32 *buf_c,
    double *da1, double *de1, double *de2, double *dpodd,
    int Lt, int Lx, int Ly, int Lz, size_t vol, size_t vol3, double alpha,
    int fine, int div4, int div8, int basis_8a) {
    size_t n_links = (size_t)Lt * 3 * vol3;
    int blocks_l = (int)((n_links + 255) / 256);
    extract_spatial_kernel<<<blocks_l, 256>>>(dq0, dq1, dq2, dq3, vol, vol3, buf_a);
    Q32 *cur = buf_a, *nxt = buf_b;

    CUDA_CHECK(cudaMemset(da1, 0, MAX_SMEAR_LEVELS * N_A1_PER_LEVEL * Lt * sizeof(double)));
    CUDA_CHECK(cudaMemset(de1, 0, MAX_SMEAR_LEVELS * N_E_PER_LEVEL * Lt * sizeof(double)));
    CUDA_CHECK(cudaMemset(de2, 0, MAX_SMEAR_LEVELS * N_E_PER_LEVEL * Lt * sizeof(double)));
    CUDA_CHECK(cudaMemset(dpodd, 0, MAX_SMEAR_LEVELS * 3 * Lt * sizeof(double)));

    if (!fine) {
        for (int i = 0; i < 3; ++i) { launch_ape(cur, nxt, Lt, Lx, Ly, Lz, vol3, 1, alpha); std::swap(cur, nxt); }
        measure_contractible_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 1, 0, da1, de1, de2);
        measure_polyakov_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 1, 0, da1, dpodd);
        launch_teper(cur, nxt, Lt, Lx, Ly, Lz, vol3, 1, alpha); std::swap(cur, nxt);
        for (int i = 0; i < 2; ++i) { launch_ape(cur, nxt, Lt, Lx, Ly, Lz, vol3, 2, alpha); std::swap(cur, nxt); }
        measure_contractible_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 2, 1, da1, de1, de2);
        measure_polyakov_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 2, 1, da1, dpodd);
        if (!div4) {
            for (int i = 0; i < 3; ++i) { launch_ape(cur, nxt, Lt, Lx, Ly, Lz, vol3, 2, alpha); std::swap(cur, nxt); }
            measure_polyakov_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 2, 2, da1, dpodd);
        }
        launch_teper(cur, nxt, Lt, Lx, Ly, Lz, vol3, 2, alpha); std::swap(cur, nxt);
        for (int i = 0; i < 2; ++i) { launch_ape(cur, nxt, Lt, Lx, Ly, Lz, vol3, 4, alpha); std::swap(cur, nxt); }
        measure_contractible_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 4, 2, da1, de1, de2);
        if (div4) measure_polyakov_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 4, 2, da1, dpodd);
        return;
    }

    /* Fine scaling-window regime (Lx >= 22): matches src/su2/su2_measure.c */
    for (int i = 0; i < 3; ++i) { launch_ape(cur, nxt, Lt, Lx, Ly, Lz, vol3, 1, alpha); std::swap(cur, nxt); }
    measure_contractible_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 1, 0, da1, de1, de2);
    launch_teper(cur, nxt, Lt, Lx, Ly, Lz, vol3, 1, alpha); std::swap(cur, nxt);
    for (int i = 0; i < 3; ++i) { launch_ape(cur, nxt, Lt, Lx, Ly, Lz, vol3, 2, alpha); std::swap(cur, nxt); }
    measure_contractible_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 2, 1, da1, de1, de2);
    measure_polyakov_kernel<<<Lt, 256>>>(cur, Lt, Lx, Ly, Lz, vol3, 2, 0, da1, dpodd);
    CUDA_CHECK(cudaMemcpy(buf_c, cur, n_links * sizeof(Q32), cudaMemcpyDeviceToDevice));

    launch_teper(buf_c, nxt, Lt, Lx, Ly, Lz, vol3, 2, alpha);
    Q32 *p4 = nxt, *s4 = cur;
    for (int i = 0; i < 3; ++i) { launch_ape(p4, s4, Lt, Lx, Ly, Lz, vol3, 4, alpha); std::swap(p4, s4); }
    measure_contractible_kernel<<<Lt, 256>>>(p4, Lt, Lx, Ly, Lz, vol3, 4, 2, da1, de1, de2);
    if (!basis_8a) {
        for (int i = 0; i < 6; ++i) { launch_ape(p4, s4, Lt, Lx, Ly, Lz, vol3, 4, alpha); std::swap(p4, s4); }
        measure_contractible_kernel<<<Lt, 256>>>(p4, Lt, Lx, Ly, Lz, vol3, 4, 3, da1, de1, de2);
    }
    if (div4) {
        measure_polyakov_kernel<<<Lt, 256>>>(p4, Lt, Lx, Ly, Lz, vol3, 4, 1, da1, dpodd);
        if (div8) {
            launch_teper(p4, s4, Lt, Lx, Ly, Lz, vol3, 4, alpha); std::swap(p4, s4);
            for (int i = 0; i < 3; ++i) { launch_ape(p4, s4, Lt, Lx, Ly, Lz, vol3, 8, alpha); std::swap(p4, s4); }
            if (basis_8a) measure_contractible_kernel<<<Lt, 256>>>(p4, Lt, Lx, Ly, Lz, vol3, 8, 3, da1, de1, de2);
            measure_polyakov_kernel<<<Lt, 256>>>(p4, Lt, Lx, Ly, Lz, vol3, 8, 2, da1, dpodd);
            for (int i = 0; i < 6; ++i) { launch_ape(p4, s4, Lt, Lx, Ly, Lz, vol3, 8, alpha); std::swap(p4, s4); }
            measure_polyakov_kernel<<<Lt, 256>>>(p4, Lt, Lx, Ly, Lz, vol3, 8, 3, da1, dpodd);
        } else {
            for (int i = 0; i < 6; ++i) { launch_ape(p4, s4, Lt, Lx, Ly, Lz, vol3, 4, alpha); std::swap(p4, s4); }
            measure_polyakov_kernel<<<Lt, 256>>>(p4, Lt, Lx, Ly, Lz, vol3, 4, 2, da1, dpodd);
            for (int i = 0; i < 6; ++i) { launch_ape(p4, s4, Lt, Lx, Ly, Lz, vol3, 4, alpha); std::swap(p4, s4); }
            measure_polyakov_kernel<<<Lt, 256>>>(p4, Lt, Lx, Ly, Lz, vol3, 4, 3, da1, dpodd);
        }
    } else {
        Q32 *p2 = buf_c, *s2 = nxt;
        for (int i = 0; i < 5; ++i) { launch_ape(p2, s2, Lt, Lx, Ly, Lz, vol3, 2, alpha); std::swap(p2, s2); }
        measure_polyakov_kernel<<<Lt, 256>>>(p2, Lt, Lx, Ly, Lz, vol3, 2, 1, da1, dpodd);
        for (int i = 0; i < 7; ++i) { launch_ape(p2, s2, Lt, Lx, Ly, Lz, vol3, 2, alpha); std::swap(p2, s2); }
        measure_polyakov_kernel<<<Lt, 256>>>(p2, Lt, Lx, Ly, Lz, vol3, 2, 2, da1, dpodd);
        for (int i = 0; i < 8; ++i) { launch_ape(p2, s2, Lt, Lx, Ly, Lz, vol3, 2, alpha); std::swap(p2, s2); }
        measure_polyakov_kernel<<<Lt, 256>>>(p2, Lt, Lx, Ly, Lz, vol3, 2, 3, da1, dpodd);
    }
}

static void usage(const char *prog) {
    fprintf(stderr,
        "Usage: %s <Lt> <Lx> <Ly> <Lz> <beta> <n_or> <burn_in> <n_meas> <stride> "
        "<s0> <s1> <s2> <alpha_ape> <seed> <out.bin> [options]\n"
        "  Per-axis extents: axis 0 = t (Lt), axes 1,2,3 = x,y,z.\n"
        "  s0,s1,s2 are recorded in the header only; the APE/Teper ladder is the fixed one in\n"
        "  src/su2/su2_measure.c, exactly as in su2_cuda_run.cu.\n"
        "Options:\n"
        "  --torelon-axis x|y|z   spatial axis that wraps the L_w direction (default z)\n"
        "  --div8 auto|on|off     span-8 Polyakov levels (default auto = all extents %% 8 == 0)\n"
        "  --fine auto|on|off     scaling-window smearing regime (default auto = Lx >= 22)\n",
        prog);
}

int main(int argc, char **argv) {
    if (argc < 16) { usage(argv[0]); return 1; }
    int Lt = atoi(argv[1]), Lx = atoi(argv[2]), Ly = atoi(argv[3]), Lz = atoi(argv[4]);
    double beta = atof(argv[5]);
    int n_or = atoi(argv[6]), burn_in = atoi(argv[7]), n_meas = atoi(argv[8]), stride = atoi(argv[9]);
    int smear_steps[3] = {atoi(argv[10]), atoi(argv[11]), atoi(argv[12])};
    double alpha_ape = atof(argv[13]);
    uint64_t seed = strtoull(argv[14], NULL, 0);
    const char *out_path = argv[15];

    /* ---- optional flags ---- */
    int torelon_axis = 2;             /* spatial d: 0 = x, 1 = y, 2 = z */
    int div8_mode = -1, fine_mode = -1, basis_8a = 0; /* -1 = auto */
    int no_flow = 0;
    for (int i = 16; i < argc; ++i) {
        if (strcmp(argv[i], "--torelon-axis") == 0 && i + 1 < argc) {
            const char *a = argv[++i];
            if (strcmp(a, "x") == 0 || strcmp(a, "0") == 0) torelon_axis = 0;
            else if (strcmp(a, "y") == 0 || strcmp(a, "1") == 0) torelon_axis = 1;
            else if (strcmp(a, "z") == 0 || strcmp(a, "2") == 0) torelon_axis = 2;
            else { fprintf(stderr, "bad --torelon-axis '%s' (want x, y or z)\n", a); return 1; }
        } else if (strcmp(argv[i], "--div8") == 0 && i + 1 < argc) {
            const char *a = argv[++i];
            if (strcmp(a, "auto") == 0) div8_mode = -1;
            else if (strcmp(a, "on") == 0) div8_mode = 1;
            else if (strcmp(a, "off") == 0) div8_mode = 0;
            else { fprintf(stderr, "bad --div8 '%s' (want auto, on or off)\n", a); return 1; }
        } else if (strcmp(argv[i], "--fine") == 0 && i + 1 < argc) {
            const char *a = argv[++i];
            if (strcmp(a, "auto") == 0) fine_mode = -1;
            else if (strcmp(a, "on") == 0) fine_mode = 1;
            else if (strcmp(a, "off") == 0) fine_mode = 0;
            else { fprintf(stderr, "bad --fine '%s' (want auto, on or off)\n", a); return 1; }
        } else if (strcmp(argv[i], "--basis-8a") == 0) {
            basis_8a = 1;
        } else if (strcmp(argv[i], "--no-flow") == 0) {
            no_flow = 1;
        } else {
            fprintf(stderr, "unrecognised argument '%s'\n", argv[i]);
            usage(argv[0]);
            return 1;
        }
    }

    /* ---- geometry validation ---- */
    if (Lt < 2 || Lx < 4 || Ly < 4 || Lz < 4) {
        fprintf(stderr, "geometry %dx%dx%dx%d is too small\n", Lt, Lx, Ly, Lz);
        return 1;
    }
    size_t vol3 = (size_t)Lx * (size_t)Ly * (size_t)Lz;
    size_t vol = (size_t)Lt * vol3;
    if (vol > 1000000000ULL) { fprintf(stderr, "volume %zu too large\n", vol); return 1; }

    /* Regime flags, exactly su2_measure.c's rule unless overridden. */
    int fine = (fine_mode >= 0) ? fine_mode : (Lx >= 22);
    int div4 = (Lx % 4 == 0 && Ly % 4 == 0 && Lz % 4 == 0);
    int div8_auto = (Lx % 8 == 0 && Ly % 8 == 0 && Lz % 8 == 0);
    int div8 = (div8_mode >= 0) ? div8_mode : div8_auto;

    /* Every Polyakov span this schedule will use must divide every spatial extent, otherwise the
     * "loop" would not close and the torelon operator would be a path average instead. Refuse
     * before running rather than write a silently wrong observable. */
    int poly_spans[4] = {0, 0, 0, 0};
    int n_poly_levels = 0;
    if (!fine) {
        /* coarse regime: poly levels 0,1 at spans 1,2 and level 2 at span 4 (div4) or span 2 */
        poly_spans[n_poly_levels++] = 1;
        poly_spans[n_poly_levels++] = 2;
        poly_spans[n_poly_levels++] = div4 ? 4 : 2;
    } else {
        poly_spans[n_poly_levels++] = 2;
        if (div4) {
            poly_spans[n_poly_levels++] = 4;
            poly_spans[n_poly_levels++] = div8 ? 8 : 4;
            poly_spans[n_poly_levels++] = div8 ? 8 : 4;
        }
    }
    int span_bad = 0;
    for (int i = 0; i < n_poly_levels; ++i) {
        int s = poly_spans[i];
        if (s <= 0) continue;
        int dup = 0;
        for (int j = 0; j < i; ++j) if (poly_spans[j] == s) dup = 1;
        if (dup) continue;
        if (Lx % s != 0 || Ly % s != 0 || Lz % s != 0) {
            fprintf(stderr, "refusing: Polyakov span %d does not divide geometry %dx%dx%d\n",
                    s, Lx, Ly, Lz);
            span_bad = 1;
        }
    }
    if (span_bad) return 1;
    int L_wrap = (torelon_axis == 0) ? Lx : ((torelon_axis == 1) ? Ly : Lz);
    int L_trans[2];
    { int k = 0; for (int d = 0; d < 3; ++d) if (d != torelon_axis) L_trans[k++] = (d == 0) ? Lx : ((d == 1) ? Ly : Lz); }
    const char *axis_name = (torelon_axis == 0) ? "x" : ((torelon_axis == 1) ? "y" : "z");
    fprintf(stderr,
            "[su2_cuda_run_aniso] GEOMETRY Lt=%d Lx=%d Ly=%d Lz=%d | torelon(wrap) axis=%s extent L_w=%d "
            "| transverse=%dx%d | regime fine=%d div4=%d div8=%d | vol3=%zu vol=%zu\n",
            Lt, Lx, Ly, Lz, axis_name, L_wrap, L_trans[0], L_trans[1], fine, div4, div8, vol3, vol);
    if (L_wrap > L_trans[0] || L_wrap > L_trans[1]) {
        fprintf(stderr,
                "[su2_cuda_run_aniso] WARNING: wrap extent L_w=%d is not the smallest spatial extent "
                "(%d,%d,%d); the torelon direction is the long one.\n",
                L_wrap, Lx, Ly, Lz);
    }
    if (Lt <= L_wrap) {
        fprintf(stderr,
                "[su2_cuda_run_aniso] WARNING: Lt=%d <= L_w=%d; the temporal direction is not longer "
                "than the wrapped one, so the t -> Lt-t mirror may contaminate the torelon correlator.\n",
                Lt, L_wrap);
    }

    size_t nlinks = 4 * vol;
    size_t n_sp = (size_t)Lt * 3 * vol3;

    float *h0 = (float *)malloc(nlinks * sizeof(float));
    float *hz = (float *)calloc(nlinks, sizeof(float));
    for (size_t i = 0; i < nlinks; ++i) h0[i] = 1.0f;

    float *dq0, *dq1, *dq2, *dq3;
    double *dsum, *da1, *de1, *de2, *dpodd;
    Q32 *buf_a, *buf_b, *buf_c;
    CUDA_CHECK(cudaMalloc(&dq0, nlinks * sizeof(float)));
    CUDA_CHECK(cudaMalloc(&dq1, nlinks * sizeof(float)));
    CUDA_CHECK(cudaMalloc(&dq2, nlinks * sizeof(float)));
    CUDA_CHECK(cudaMalloc(&dq3, nlinks * sizeof(float)));
    CUDA_CHECK(cudaMalloc(&dsum, sizeof(double)));
    CUDA_CHECK(cudaMalloc(&buf_a, n_sp * sizeof(Q32)));
    CUDA_CHECK(cudaMalloc(&buf_b, n_sp * sizeof(Q32)));
    CUDA_CHECK(cudaMalloc(&buf_c, n_sp * sizeof(Q32)));
    size_t sz_a1 = MAX_SMEAR_LEVELS * N_A1_PER_LEVEL * Lt;
    size_t sz_e = MAX_SMEAR_LEVELS * N_E_PER_LEVEL * Lt;
    size_t sz_p = MAX_SMEAR_LEVELS * 3 * Lt;
    CUDA_CHECK(cudaMalloc(&da1, sz_a1 * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&de1, sz_e * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&de2, sz_e * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&dpodd, sz_p * sizeof(double)));
    double *ha1 = (double *)malloc(sz_a1 * sizeof(double));
    double *he1 = (double *)malloc(sz_e * sizeof(double));
    double *he2 = (double *)malloc(sz_e * sizeof(double));
    double *hpodd = (double *)malloc(sz_p * sizeof(double));

    CUDA_CHECK(cudaMemcpy(dq0, h0, nlinks * sizeof(float), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(dq1, hz, nlinks * sizeof(float), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(dq2, hz, nlinks * sizeof(float), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(dq3, hz, nlinks * sizeof(float), cudaMemcpyHostToDevice));

    FILE *fp = fopen(out_path, "wb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", out_path); return 1; }
    /* SU2MV002 header, unchanged layout: D, L0, L1, L2, L3 carry the four extents. */
    const char magic[8] = {'S', 'U', '2', 'M', 'V', '0', '0', '2'};
    int32_t hdr_i[14] = {4, Lt, Lx, Ly, Lz, n_meas, stride, burn_in, n_or,
                         smear_steps[0], smear_steps[1], smear_steps[2],
                         MAX_SMEAR_LEVELS * N_A1_PER_LEVEL, MAX_SMEAR_LEVELS * N_E_PER_LEVEL};
    double hdr_d[2] = {beta, alpha_ape};
    if (fwrite(magic, 1, 8, fp) != 8 || fwrite(hdr_i, sizeof(int32_t), 14, fp) != 14 ||
        fwrite(hdr_d, sizeof(double), 2, fp) != 2) { fprintf(stderr, "Header write failed\n"); return 1; }

    SU2Provenance prov;
    su2_init_provenance(&prov);
    double t_run0 = now_sec(), t_last_meta = t_run0;
    /* The sidecar's fixed "L" field carries Lx; the full geometry is in argv and in the header. */
    su2_write_chunk_meta_atomic(&prov, "SU2MV002", out_path, "running", 0, n_meas, 0.0,
                                argc, argv, Lt, Lx, beta, stride, burn_in, n_or, seed);

    int blocks = (int)((vol + 255) / 256);
    uint64_t sw = 0;
    double tb0 = now_sec();
    for (int b = 0; b < burn_in; ++b) {
        for (int mu = 0; mu < 4; ++mu)
            for (int par = 0; par < 2; ++par)
                su2_hb_kernel<<<blocks, 256>>>(dq0, dq1, dq2, dq3, Lt, Lx, Ly, Lz, vol, mu, par, beta, seed, sw);
        for (int o = 0; o < n_or; ++o)
            for (int mu = 0; mu < 4; ++mu)
                for (int par = 0; par < 2; ++par)
                    su2_or_kernel<<<blocks, 256>>>(dq0, dq1, dq2, dq3, Lt, Lx, Ly, Lz, vol, mu, par);
        ++sw;
    }
    CUDA_CHECK(cudaDeviceSynchronize());
    printf("[su2_cuda_run_aniso] %dx%dx%dx%d beta=%.4f: burn-in %d sweeps done in %.2fs\n",
           Lt, Lx, Ly, Lz, beta, burn_in, now_sec() - tb0);
    fflush(stdout);

    for (int m = 0; m < n_meas; ++m) {
        double ts0 = now_sec();
        for (int k = 0; k < stride; ++k) {
            for (int mu = 0; mu < 4; ++mu)
                for (int par = 0; par < 2; ++par)
                    su2_hb_kernel<<<blocks, 256>>>(dq0, dq1, dq2, dq3, Lt, Lx, Ly, Lz, vol, mu, par, beta, seed, sw);
            for (int o = 0; o < n_or; ++o)
                for (int mu = 0; mu < 4; ++mu)
                    for (int par = 0; par < 2; ++par)
                        su2_or_kernel<<<blocks, 256>>>(dq0, dq1, dq2, dq3, Lt, Lx, Ly, Lz, vol, mu, par);
            ++sw;
        }
        CUDA_CHECK(cudaDeviceSynchronize());
        double ts1 = now_sec();

        CUDA_CHECK(cudaMemset(dsum, 0, sizeof(double)));
        su2_plaq_kernel<<<blocks, 256>>>(dq0, dq1, dq2, dq3, Lt, Lx, Ly, Lz, vol, dsum);
        measure_smeared_gpu(dq0, dq1, dq2, dq3, buf_a, buf_b, buf_c, da1, de1, de2, dpodd,
                            Lt, Lx, Ly, Lz, vol, vol3, alpha_ape, fine, div4, div8, basis_8a);
        double hsum = 0.0;
        CUDA_CHECK(cudaMemcpy(&hsum, dsum, sizeof(double), cudaMemcpyDeviceToHost));
        double hq_t[4] = {0.0, 0.0, 0.0, 0.0};
        if (!no_flow) {
            /* Synchronous Wilson flow (eps = 0.025) to t = 4, 12, 16, 20 (160, 480, 640, 800 steps). */
            float *aq0, *aq1, *aq2, *aq3, *bq0, *bq1, *bq2, *bq3;
            size_t nb4 = 4 * vol * sizeof(float);
            CUDA_CHECK(cudaMalloc(&aq0, nb4)); CUDA_CHECK(cudaMalloc(&aq1, nb4));
            CUDA_CHECK(cudaMalloc(&aq2, nb4)); CUDA_CHECK(cudaMalloc(&aq3, nb4));
            CUDA_CHECK(cudaMalloc(&bq0, nb4)); CUDA_CHECK(cudaMalloc(&bq1, nb4));
            CUDA_CHECK(cudaMalloc(&bq2, nb4)); CUDA_CHECK(cudaMalloc(&bq3, nb4));
            CUDA_CHECK(cudaMemcpy(aq0, dq0, nb4, cudaMemcpyDeviceToDevice));
            CUDA_CHECK(cudaMemcpy(aq1, dq1, nb4, cudaMemcpyDeviceToDevice));
            CUDA_CHECK(cudaMemcpy(aq2, dq2, nb4, cudaMemcpyDeviceToDevice));
            CUDA_CHECK(cudaMemcpy(aq3, dq3, nb4, cudaMemcpyDeviceToDevice));
            float *sq0 = aq0, *sq1 = aq1, *sq2 = aq2, *sq3 = aq3;
            float *tq0 = bq0, *tq1 = bq1, *tq2 = bq2, *tq3 = bq3;
            for (int fs = 1; fs <= 800; ++fs) {
                for (int mu = 0; mu < 4; ++mu)
                    su2_flow_step_kernel<<<blocks, 256>>>(sq0, sq1, sq2, sq3, tq0, tq1, tq2, tq3,
                                                          Lt, Lx, Ly, Lz, vol, mu, 0.025f);
                std::swap(sq0, tq0); std::swap(sq1, tq1); std::swap(sq2, tq2); std::swap(sq3, tq3);
                if (fs == 160 || fs == 480 || fs == 640 || fs == 800) {
                    int slot = (fs == 160) ? 0 : ((fs == 480) ? 1 : ((fs == 640) ? 2 : 3));
                    CUDA_CHECK(cudaMemset(dsum, 0, sizeof(double)));
                    su2_topo_q_kernel<<<blocks, 256>>>(sq0, sq1, sq2, sq3, Lt, Lx, Ly, Lz, vol, dsum);
                    CUDA_CHECK(cudaMemcpy(&hq_t[slot], dsum, sizeof(double), cudaMemcpyDeviceToHost));
                }
            }
            cudaFree(aq0); cudaFree(aq1); cudaFree(aq2); cudaFree(aq3);
            cudaFree(bq0); cudaFree(bq1); cudaFree(bq2); cudaFree(bq3);
        }
        CUDA_CHECK(cudaMemcpy(ha1, da1, sz_a1 * sizeof(double), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(he1, de1, sz_e * sizeof(double), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(he2, de2, sz_e * sizeof(double), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(hpodd, dpodd, sz_p * sizeof(double), cudaMemcpyDeviceToHost));
        double ts2 = now_sec();

        double plaq = hsum / (6.0 * (double)vol);
        double poly_mean = 0.0;
        for (int t = 0; t < Lt; ++t) poly_mean += hpodd[0 * Lt + t] + hpodd[1 * Lt + t] + hpodd[2 * Lt + t];
        poly_mean /= (3.0 * (double)Lt);

        double meta[4] = {plaq, poly_mean, (ts1 - ts0) * 1000.0 / stride, (ts2 - ts1) * 1000.0};
        if (fwrite(meta, sizeof(double), 4, fp) != 4 ||
            fwrite(ha1, sizeof(double), sz_a1, fp) != sz_a1 ||
            fwrite(he1, sizeof(double), sz_e, fp) != sz_e ||
            fwrite(he2, sizeof(double), sz_e, fp) != sz_e ||
            fwrite(hpodd, sizeof(double), sz_p, fp) != sz_p) {
            fprintf(stderr, "Write failed at record %d\n", m);
            return 1;
        }
        fflush(fp);
        if (!no_flow) {
            char qpath[4096];
            snprintf(qpath, sizeof(qpath), "%s.q", out_path);
            FILE *fq = fopen(qpath, m == 0 ? "wb" : "ab");
            if (fq) {
                double qrec[4] = {hq_t[0], hq_t[1], hq_t[2], hq_t[3]};
                fwrite(qrec, sizeof(double), 4, fq);
                fclose(fq);
            }
        }
        double t_now = now_sec();
        if ((t_now - t_last_meta) >= 30.0 || (m + 1) % 500 == 0 || m == n_meas - 1) {
            su2_write_chunk_meta_atomic(&prov, "SU2MV002", out_path, "running", m + 1, n_meas,
                                        t_now - t_run0, argc, argv, Lt, Lx, beta, stride, burn_in, n_or, seed);
            t_last_meta = t_now;
        }
        if ((m + 1) % 500 == 0 || m == n_meas - 1) {
            double p_axis = 0.0;
            for (int t = 0; t < Lt; ++t) p_axis += hpodd[(0 * 3 + torelon_axis) * Lt + t];
            p_axis /= (double)Lt;
            if (no_flow) {
                printf("[su2_cuda_run_aniso] %dx%dx%dx%d meas %d/%d: plaq=%.7f P_wrap(%s,lvl0)=%.5f "
                       "flow=disabled sw=%.2fms meas=%.2fms\n",
                       Lt, Lx, Ly, Lz, m + 1, n_meas, plaq, axis_name, p_axis,
                       meta[2], meta[3]);
            } else {
                printf("[su2_cuda_run_aniso] %dx%dx%dx%d meas %d/%d: plaq=%.7f P_wrap(%s,lvl0)=%.5f "
                       "Qf=[%.3f,%.3f,%.3f,%.3f] sw=%.2fms meas=%.2fms\n",
                       Lt, Lx, Ly, Lz, m + 1, n_meas, plaq, axis_name, p_axis,
                       hq_t[0], hq_t[1], hq_t[2], hq_t[3], meta[2], meta[3]);
            }
            fflush(stdout);
        }
    }
    fclose(fp);
    su2_write_chunk_meta_atomic(&prov, "SU2MV002", out_path, "completed", n_meas, n_meas,
                                now_sec() - t_run0, argc, argv, Lt, Lx, beta, stride, burn_in, n_or, seed);
    printf("[su2_cuda_run_aniso] done: %dx%dx%dx%d beta=%.4f torelon axis=%s L_w=%d -> %s\n",
           Lt, Lx, Ly, Lz, beta, axis_name, L_wrap, out_path);
    cudaFree(dq0); cudaFree(dq1); cudaFree(dq2); cudaFree(dq3); cudaFree(dsum);
    cudaFree(buf_a); cudaFree(buf_b); cudaFree(buf_c);
    cudaFree(da1); cudaFree(de1); cudaFree(de2); cudaFree(dpodd);
    free(h0); free(hz); free(ha1); free(he1); free(he2); free(hpodd);
    return 0;
}
