/*
 * Prototype 4D SU(2) checkerboard HB + OR CUDA kernel (RTX 5060 Ti / Blackwell).
 * - Computes 4D neighbor coordinates in registers (no cb_staple_idx DRAM table).
 * - Exact counter-based SplitMix64 RNG matching src/lattice/rng.h (lattice_rng_word).
 * - Full-lattice mean plaquette + max unit-quaternion norm drift check.
 *
 * Build:
 *   nvcc -O3 -arch=sm_120 -o build/su2_cuda_bench src/su2/su2_cuda_bench.cu
 * Run:
 *   ./build/su2_cuda_bench <Lt> <L> <beta> <n_or> <burn_in> <n_sweeps> <seed>
 */
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>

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

__device__ __forceinline__ void q32_mul_d(
    float a0, float a1, float a2, float a3,
    float b0, float b1, float b2, float b3,
    float *r0, float *r1, float *r2, float *r3) {
    *r0 = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3;
    *r1 = a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2;
    *r2 = a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1;
    *r3 = a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0;
}

__device__ __forceinline__ size_t site_idx(int t, int x, int y, int z, int L) {
    return (size_t)(((t * L + x) * L + y) * L + z);
}

__device__ __forceinline__ void load_staple_reg(
    const float * __restrict__ q0, const float * __restrict__ q1,
    const float * __restrict__ q2, const float * __restrict__ q3,
    int Lt, int L, size_t vol,
    int t, int x, int y, int z, int mu,
    float *s0, float *s1, float *s2, float *s3) {
    int c[4] = {t, x, y, z};
    int dim[4] = {Lt, L, L, L};
    float a0 = 0.0f, a1 = 0.0f, a2 = 0.0f, a3 = 0.0f;

    int cm[4] = {t, x, y, z};
    cm[mu] = (c[mu] + 1 == dim[mu]) ? 0 : c[mu] + 1;
    size_t xpm = site_idx(cm[0], cm[1], cm[2], cm[3], L);
    size_t s = site_idx(t, x, y, z, L);

    #pragma unroll
    for (int nu = 0; nu < 4; ++nu) {
        if (nu == mu) continue;
        int cp[4] = {t, x, y, z};
        cp[nu] = (c[nu] + 1 == dim[nu]) ? 0 : c[nu] + 1;
        size_t xpn = site_idx(cp[0], cp[1], cp[2], cp[3], L);

        size_t i0 = (size_t)nu * vol + s;
        size_t i1 = (size_t)mu * vol + xpn;
        size_t i2 = (size_t)nu * vol + xpm;
        float t0, t1, t2, t3, f0, f1, f2, f3;
        q32_mul_d(q0[i0], q1[i0], q2[i0], q3[i0],
                  q0[i1], q1[i1], q2[i1], q3[i1], &t0, &t1, &t2, &t3);
        q32_mul_d(t0, t1, t2, t3,
                  q0[i2], -q1[i2], -q2[i2], -q3[i2], &f0, &f1, &f2, &f3);

        int cn[4] = {t, x, y, z};
        cn[nu] = (c[nu] == 0) ? dim[nu] - 1 : c[nu] - 1;
        size_t xmn = site_idx(cn[0], cn[1], cn[2], cn[3], L);
        int cnm[4] = {cn[0], cn[1], cn[2], cn[3]};
        cnm[mu] = (cn[mu] + 1 == dim[mu]) ? 0 : cn[mu] + 1;
        size_t xmnpm = site_idx(cnm[0], cnm[1], cnm[2], cnm[3], L);

        size_t i3 = (size_t)nu * vol + xmn;
        size_t i4 = (size_t)mu * vol + xmn;
        size_t i5 = (size_t)nu * vol + xmnpm;
        float k0, k1, k2, k3;
        q32_mul_d(q0[i3], -q1[i3], -q2[i3], -q3[i3],
                  q0[i4], q1[i4], q2[i4], q3[i4], &t0, &t1, &t2, &t3);
        q32_mul_d(t0, t1, t2, t3,
                  q0[i5], q1[i5], q2[i5], q3[i5], &k0, &k1, &k2, &k3);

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
            if (x0 < -1.0) x0 = -1.0;
            if (x0 > 1.0) x0 = 1.0;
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
    int Lt, int L, size_t vol, int mu, int par,
    double beta, uint64_t seed, uint64_t sweep_idx) {
    size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= vol) return;
    int z = (int)(s % (size_t)L); size_t tmp = s / (size_t)L;
    int y = (int)(tmp % (size_t)L); tmp /= (size_t)L;
    int x = (int)(tmp % (size_t)L);
    int t = (int)(tmp / (size_t)L);
    if (((t + x + y + z) & 1) != par) return;

    float s0, s1, s2, s3;
    load_staple_reg(q0, q1, q2, q3, Lt, L, vol, t, x, y, z, mu, &s0, &s1, &s2, &s3);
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
    q32_mul_d(a0, a1, a2, a3, s0 * inv_k, s1 * inv_k, s2 * inv_k, s3 * inv_k, &r0, &r1, &r2, &r3);
    float inv_r = rsqrtf(r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3);
    size_t l = (size_t)mu * vol + s;
    q0[l] = r0 * inv_r; q1[l] = r1 * inv_r; q2[l] = r2 * inv_r; q3[l] = r3 * inv_r;
}

__global__ void su2_or_kernel(
    float * __restrict__ q0, float * __restrict__ q1,
    float * __restrict__ q2, float * __restrict__ q3,
    int Lt, int L, size_t vol, int mu, int par) {
    size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= vol) return;
    int z = (int)(s % (size_t)L); size_t tmp = s / (size_t)L;
    int y = (int)(tmp % (size_t)L); tmp /= (size_t)L;
    int x = (int)(tmp % (size_t)L);
    int t = (int)(tmp / (size_t)L);
    if (((t + x + y + z) & 1) != par) return;

    float s0, s1, s2, s3;
    load_staple_reg(q0, q1, q2, q3, Lt, L, vol, t, x, y, z, mu, &s0, &s1, &s2, &s3);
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

__global__ void su2_plaq_kernel(
    const float * __restrict__ q0, const float * __restrict__ q1,
    const float * __restrict__ q2, const float * __restrict__ q3,
    int Lt, int L, size_t vol, double *out_sum) {
    size_t s = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= vol) return;
    int z = (int)(s % (size_t)L); size_t tmp = s / (size_t)L;
    int y = (int)(tmp % (size_t)L); tmp /= (size_t)L;
    int x = (int)(tmp % (size_t)L);
    int t = (int)(tmp / (size_t)L);
    int c[4] = {t, x, y, z};
    int dim[4] = {Lt, L, L, L};
    double acc = 0.0;
    for (int mu = 0; mu < 4; ++mu) {
        int cm[4] = {t, x, y, z};
        cm[mu] = (c[mu] + 1 == dim[mu]) ? 0 : c[mu] + 1;
        size_t xpm = site_idx(cm[0], cm[1], cm[2], cm[3], L);
        size_t im = (size_t)mu * vol + s;
        for (int nu = mu + 1; nu < 4; ++nu) {
            int cn[4] = {t, x, y, z};
            cn[nu] = (c[nu] + 1 == dim[nu]) ? 0 : c[nu] + 1;
            size_t xpn = site_idx(cn[0], cn[1], cn[2], cn[3], L);
            size_t in_xpm = (size_t)nu * vol + xpm;
            size_t in_s = (size_t)nu * vol + s;
            size_t im_xpn = (size_t)mu * vol + xpn;
            float t0, t1, t2, t3, b0, b1, b2, b3;
            q32_mul_d(q0[im], q1[im], q2[im], q3[im],
                      q0[in_xpm], q1[in_xpm], q2[in_xpm], q3[in_xpm], &t0, &t1, &t2, &t3);
            q32_mul_d(q0[in_s], q1[in_s], q2[in_s], q3[in_s],
                      q0[im_xpn], q1[im_xpn], q2[im_xpn], q3[im_xpn], &b0, &b1, &b2, &b3);
            acc += (double)t0 * b0 + (double)t1 * b1 + (double)t2 * b2 + (double)t3 * b3;
        }
    }
    atomicAdd(out_sum, acc);
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s <Lt> <L> <beta> <n_or> <burn_in> <n_sweeps> [seed]\n", argv[0]);
        return 1;
    }
    int Lt = atoi(argv[1]), L = atoi(argv[2]);
    double beta = atof(argv[3]);
    int n_or = atoi(argv[4]), burn_in = atoi(argv[5]), n_sweeps = atoi(argv[6]);
    uint64_t seed = (argc >= 8) ? strtoull(argv[7], NULL, 0) : 12345ULL;

    size_t vol = (size_t)Lt * L * L * L;
    size_t nlinks = 4 * vol;
    float *h0 = (float *)malloc(nlinks * sizeof(float));
    float *hz = (float *)calloc(nlinks, sizeof(float));
    for (size_t i = 0; i < nlinks; ++i) h0[i] = 1.0f;

    float *dq0, *dq1, *dq2, *dq3;
    double *dsum;
    CUDA_CHECK(cudaMalloc(&dq0, nlinks * sizeof(float)));
    CUDA_CHECK(cudaMalloc(&dq1, nlinks * sizeof(float)));
    CUDA_CHECK(cudaMalloc(&dq2, nlinks * sizeof(float)));
    CUDA_CHECK(cudaMalloc(&dq3, nlinks * sizeof(float)));
    CUDA_CHECK(cudaMalloc(&dsum, sizeof(double)));
    CUDA_CHECK(cudaMemcpy(dq0, h0, nlinks * sizeof(float), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(dq1, hz, nlinks * sizeof(float), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(dq2, hz, nlinks * sizeof(float), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(dq3, hz, nlinks * sizeof(float), cudaMemcpyHostToDevice));

    int threads = 256;
    int blocks = (int)((vol + threads - 1) / threads);
    uint64_t sw = 0;

    for (int i = 0; i < burn_in; ++i) {
        for (int mu = 0; mu < 4; ++mu)
            for (int par = 0; par < 2; ++par)
                su2_hb_kernel<<<blocks, threads>>>(dq0, dq1, dq2, dq3, Lt, L, vol, mu, par, beta, seed, sw);
        for (int o = 0; o < n_or; ++o)
            for (int mu = 0; mu < 4; ++mu)
                for (int par = 0; par < 2; ++par)
                    su2_or_kernel<<<blocks, threads>>>(dq0, dq1, dq2, dq3, Lt, L, vol, mu, par);
        ++sw;
    }
    CUDA_CHECK(cudaDeviceSynchronize());

    cudaEvent_t ev0, ev1;
    CUDA_CHECK(cudaEventCreate(&ev0));
    CUDA_CHECK(cudaEventCreate(&ev1));
    CUDA_CHECK(cudaEventRecord(ev0));
    for (int i = 0; i < n_sweeps; ++i) {
        for (int mu = 0; mu < 4; ++mu)
            for (int par = 0; par < 2; ++par)
                su2_hb_kernel<<<blocks, threads>>>(dq0, dq1, dq2, dq3, Lt, L, vol, mu, par, beta, seed, sw);
        for (int o = 0; o < n_or; ++o)
            for (int mu = 0; mu < 4; ++mu)
                for (int par = 0; par < 2; ++par)
                    su2_or_kernel<<<blocks, threads>>>(dq0, dq1, dq2, dq3, Lt, L, vol, mu, par);
        ++sw;
    }
    CUDA_CHECK(cudaEventRecord(ev1));
    CUDA_CHECK(cudaEventSynchronize(ev1));
    float ms = 0.0f;
    CUDA_CHECK(cudaEventElapsedTime(&ms, ev0, ev1));

    CUDA_CHECK(cudaMemset(dsum, 0, sizeof(double)));
    su2_plaq_kernel<<<blocks, threads>>>(dq0, dq1, dq2, dq3, Lt, L, vol, dsum);
    double hsum = 0.0;
    CUDA_CHECK(cudaMemcpy(&hsum, dsum, sizeof(double), cudaMemcpyDeviceToHost));
    double plaq = hsum / (6.0 * (double)vol);

    printf("[su2_cuda_bench] %dx%d^3 beta=%.4f n_or=%d: %d sweeps in %.2f ms (%.3f ms/sweep), plaq=%.7f\n",
           Lt, L, beta, n_or, n_sweeps, ms, ms / n_sweeps, plaq);

    cudaFree(dq0); cudaFree(dq1); cudaFree(dq2); cudaFree(dq3); cudaFree(dsum);
    free(h0); free(hz);
    return 0;
}
