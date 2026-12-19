#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "../src/su2/su2_chi4.h"

/* Test 1: q(s,1) must equal the space-time plaquette average over spatial directions
 *         (independent recomputation from links), and q(s,0) = 0.
 * Test 2: q must be invariant under a random gauge transformation U_mu(x) -> g(x) U_mu(x) g(x+mu)^dag. */

static uint64_t rng_state = 88172645463325252ULL;
static double rnd(void) {
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17;
    return (double)(rng_state >> 11) / 9007199254740992.0;
}
static Quat64 rand_su2(void) {
    Quat64 q = {{rnd() - 0.5, rnd() - 0.5, rnd() - 0.5, rnd() - 0.5}};
    return quat64_normalize(q);
}
static Quat64 get_link(const SU2Field32 *f, size_t s, int mu) {
    size_t i = su2_field32_link_idx(f, s, mu);
    Quat64 q = {{f->q0[i], f->q1[i], f->q2[i], f->q3[i]}};
    return q;
}
static void set_link(SU2Field32 *f, size_t s, int mu, Quat64 q) {
    size_t i = su2_field32_link_idx(f, s, mu);
    f->q0[i] = (float)q.c[0]; f->q1[i] = (float)q.c[1]; f->q2[i] = (float)q.c[2]; f->q3[i] = (float)q.c[3];
}

int main(void) {
    const int Lt = 8, L = 8, Lsub = 4;
    const int nsub = (L / Lsub) * (L / Lsub) * (L / Lsub);
    SU2Field32 f;
    if (!su2_field32_init(&f, Lt, L, L, L, false, 1)) return 1;
    for (int sw = 0; sw < 30; ++sw) su2_field32_sweep(&f, 2.3, 2, 77, (uint64_t)sw);

    float *q1 = (float *)malloc((size_t)nsub * Lt * sizeof(float));
    float *q2 = (float *)malloc((size_t)nsub * Lt * sizeof(float));
    if (!su2_chi4_measure(&f, Lsub, 1, q1)) return 1;

    int ok = 1;
    /* Test 1: t=0 and t=1 */
    double max0 = 0.0;
    for (int s = 0; s < nsub; ++s) max0 = fmax(max0, fabs(q1[s * Lt]));
    /* independent plaquette recomputation for t=1, averaged over start times, dirs, sites */
    double *ref = (double *)calloc((size_t)nsub, sizeof(double));
    int ns = L / Lsub;
    for (int t0 = 0; t0 < Lt; ++t0)
        for (int x = 0; x < L; ++x) for (int y = 0; y < L; ++y) for (int z = 0; z < L; ++z) {
            int c0[4] = {t0, x, y, z};
            size_t s0 = lattice_nd_site_idx(&f.lat, c0);
            int sidx = ((x / Lsub) * ns + (y / Lsub)) * ns + (z / Lsub);
            for (int d = 0; d < 3; ++d) {
                size_t sd = f.nbr[s0 * 8 + 1 + d], st = f.nbr[s0 * 8 + 0];
                Quat64 w = quat64_mul(get_link(&f, s0, 1 + d), get_link(&f, sd, 0));
                w = quat64_mul(w, quat64_conj(get_link(&f, st, 1 + d)));
                w = quat64_mul(w, quat64_conj(get_link(&f, s0, 0)));
                ref[sidx] += 1.0 - w.c[0];
            }
        }
    double max1 = 0.0;
    for (int s = 0; s < nsub; ++s) {
        double r = ref[s] / ((double)Lsub * Lsub * Lsub * 3.0 * Lt);
        max1 = fmax(max1, fabs(r - q1[s * Lt + 1]));
    }
    printf("q(s,0) max |q| = %.3e; q(s,1) vs plaquette max diff = %.3e\n", max0, max1);
    if (max0 > 1e-12 || max1 > 1e-6) ok = 0;

    /* Test 1b: independent brute-force recomputation of q(s,t) for t = 1..7, walking the
     * loop one link at a time (separate code path from the incremental product in the writer). */
    for (int tt = 2; tt <= 7 && tt < Lt; ++tt) {
        for (int s = 0; s < nsub; ++s) ref[s] = 0.0;
        for (int t0 = 0; t0 < Lt; ++t0)
            for (int x = 0; x < L; ++x) for (int y = 0; y < L; ++y) for (int z = 0; z < L; ++z) {
                int c0[4] = {t0, x, y, z};
                size_t s0 = lattice_nd_site_idx(&f.lat, c0);
                int sidx = ((x / Lsub) * ns + (y / Lsub)) * ns + (z / Lsub);
                for (int d = 0; d < 3; ++d) {
                    /* up the x+d side */
                    size_t sd = f.nbr[s0 * 8 + 1 + d];
                    Quat64 w = get_link(&f, s0, 1 + d);
                    size_t cur = sd;
                    for (int k = 0; k < tt; ++k) {
                        w = quat64_mul(w, get_link(&f, cur, 0));
                        cur = f.nbr[cur * 8 + 0];
                    }
                    /* cur is (x+d, t0+tt); across the top, back along -d */
                    size_t top = s0;
                    for (int k = 0; k < tt; ++k) top = f.nbr[top * 8 + 0];
                    w = quat64_mul(w, quat64_conj(get_link(&f, top, 1 + d)));
                    /* down the x side: product of U_t(x, t0+k) for k=0..tt-1, daggered, reversed order */
                    Quat64 tx = quat64_unit();
                    size_t cx = s0;
                    for (int k = 0; k < tt; ++k) {
                        tx = quat64_mul(tx, get_link(&f, cx, 0));
                        cx = f.nbr[cx * 8 + 0];
                    }
                    w = quat64_mul(w, quat64_conj(tx));
                    ref[sidx] += 1.0 - w.c[0];
                }
            }
        double maxt = 0.0;
        for (int s = 0; s < nsub; ++s) {
            double r = ref[s] / ((double)Lsub * Lsub * Lsub * 3.0 * Lt);
            maxt = fmax(maxt, fabs(r - q1[s * Lt + tt]));
        }
        printf("q(s,%d) vs independent loop: max diff = %.3e\n", tt, maxt);
        if (maxt > 1e-6) ok = 0;
    }

    /* Test 2: gauge invariance */
    size_t vol = f.lat.vol;
    Quat64 *g = (Quat64 *)malloc(vol * sizeof(Quat64));
    for (size_t s = 0; s < vol; ++s) g[s] = rand_su2();
    for (size_t s = 0; s < vol; ++s)
        for (int mu = 0; mu < 4; ++mu) {
            size_t sn = f.nbr[s * 8 + mu];
            Quat64 u = quat64_mul(quat64_mul(g[s], get_link(&f, s, mu)), quat64_conj(g[sn]));
            set_link(&f, s, mu, u);
        }
    if (!su2_chi4_measure(&f, Lsub, 1, q2)) return 1;
    double maxg = 0.0;
    for (int i = 0; i < nsub * Lt; ++i) maxg = fmax(maxg, fabs((double)q1[i] - (double)q2[i]));
    printf("gauge transformation: max |q_before - q_after| = %.3e\n", maxg);
    if (maxg > 1e-5) ok = 0;

    /* Test 2b: open-path negative control (must FAIL gauge invariance) */
    {
        int c0[4] = {0, 0, 0, 0};
        size_t s0 = lattice_nd_site_idx(&f.lat, c0);
        size_t s_top = f.nbr[s0 * 8 + 0];
        /* Deliberately omit the closing temporal link on the x side: open path */
        Quat64 w_open = quat64_mul(get_link(&f, s0, 1), get_link(&f, f.nbr[s0 * 8 + 1], 0));
        w_open = quat64_mul(w_open, quat64_conj(get_link(&f, s_top, 1)));
        /* Apply true gauge transform g[s0] * w_open * g[s_top]^dag (open path endpoints A=s0, B=s_top) */
        Quat64 w_open_g = quat64_mul(quat64_mul(g[s0], w_open), quat64_conj(g[s_top]));
        double open_diff = fabs(w_open.c[0] - w_open_g.c[0]);
        printf("open-path negative control: |dq| = %.3e (must be > 1e-3)\n", open_diff);
        if (open_diff <= 1e-3) ok = 0;
    }

    printf("chi4 gauge/plaquette test: %s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}
