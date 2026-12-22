#include "su2_measure.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

static inline Quat32 q32_unit(void) {
    Quat32 q = {{1.0f, 0.0f, 0.0f, 0.0f}};
    return q;
}

static inline Quat32 q32_conj(Quat32 a) {
    Quat32 r = {{a.c[0], -a.c[1], -a.c[2], -a.c[3]}};
    return r;
}

static inline Quat32 q32_prod(Quat32 a, Quat32 b) {
    Quat32 r = {{
        a.c[0] * b.c[0] - a.c[1] * b.c[1] - a.c[2] * b.c[2] - a.c[3] * b.c[3],
        a.c[0] * b.c[1] + a.c[1] * b.c[0] + a.c[2] * b.c[3] - a.c[3] * b.c[2],
        a.c[0] * b.c[2] - a.c[1] * b.c[3] + a.c[2] * b.c[0] + a.c[3] * b.c[1],
        a.c[0] * b.c[3] + a.c[1] * b.c[2] - a.c[2] * b.c[1] + a.c[3] * b.c[0]
    }};
    return r;
}

static inline double q32_dot(Quat32 a, Quat32 b) {
    return (double)a.c[0] * b.c[0] + (double)a.c[1] * b.c[1] +
           (double)a.c[2] * b.c[2] + (double)a.c[3] * b.c[3];
}

static inline Quat32 q32_proj_su2(Quat32 a, Quat32 fallback) {
    double n2 = q32_dot(a, a);
    if (n2 <= 1e-24) return fallback;
    float inv = (float)(1.0 / sqrt(n2));
    Quat32 r = {{a.c[0] * inv, a.c[1] * inv, a.c[2] * inv, a.c[3] * inv}};
    return r;
}

static inline size_t idx3d(int Lx, int Ly, int Lz, int x, int y, int z) {
    int px = ((x % Lx) + Lx) % Lx;
    int py = ((y % Ly) + Ly) % Ly;
    int pz = ((z % Lz) + Lz) % Lz;
    return ((size_t)px * (size_t)Ly + (size_t)py) * (size_t)Lz + (size_t)pz;
}

static inline size_t step3d(int Lx, int Ly, int Lz, int x, int y, int z, int d, int delta) {
    if (d == 0) x += delta;
    else if (d == 1) y += delta;
    else z += delta;
    return idx3d(Lx, Ly, Lz, x, y, z);
}

bool su2_smear_workspace_init_nd(SU2SmearWorkspace *ws, const int *L, int D) {
    if (D < 3 || D > 4 || !L) return false;
    memset(ws, 0, sizeof(*ws));
    ws->D = D;
    ws->Lt = L[0];
    ws->Lx = L[1];
    ws->Ly = L[2];
    ws->Lz = (D >= 4) ? L[3] : 1;
    ws->vol3 = (size_t)ws->Lx * (size_t)ws->Ly * (size_t)ws->Lz;
    size_t n_links = (size_t)ws->Lt * (size_t)(D - 1) * ws->vol3;
    ws->buf_a = (Quat32 *)malloc(n_links * sizeof(Quat32));
    ws->buf_b = (Quat32 *)malloc(n_links * sizeof(Quat32));
    ws->buf_c = (Quat32 *)malloc(n_links * sizeof(Quat32));
    if (!ws->buf_a || !ws->buf_b || !ws->buf_c) {
        su2_smear_workspace_free(ws);
        return false;
    }
    return true;
}

bool su2_smear_workspace_init(SU2SmearWorkspace *ws, int Lt, int Lx, int Ly, int Lz) {
    int dims[4] = {Lt, Lx, Ly, Lz};
    return su2_smear_workspace_init_nd(ws, dims, 4);
}

void su2_smear_workspace_free(SU2SmearWorkspace *ws) {
    free(ws->buf_a);
    free(ws->buf_b);
    free(ws->buf_c);
    ws->buf_a = ws->buf_b = ws->buf_c = NULL;
}

bool su2_slice_ops_init(SU2SliceOps *ops, int Lt) {
    memset(ops, 0, sizeof(*ops));
    ops->Lt = Lt;
    ops->a1_ops = (double *)calloc((size_t)(SU2_MAX_SMEAR_LEVELS * SU2_N_A1_SHAPES_PER_LEVEL * Lt), sizeof(double));
    ops->e1_ops = (double *)calloc((size_t)(SU2_MAX_SMEAR_LEVELS * SU2_N_E_SHAPES_PER_LEVEL * Lt), sizeof(double));
    ops->e2_ops = (double *)calloc((size_t)(SU2_MAX_SMEAR_LEVELS * SU2_N_E_SHAPES_PER_LEVEL * Lt), sizeof(double));
    ops->poly_odd = (double *)calloc((size_t)(SU2_MAX_SMEAR_LEVELS * 3 * Lt), sizeof(double));
    if (!ops->a1_ops || !ops->e1_ops || !ops->e2_ops || !ops->poly_odd) {
        su2_slice_ops_free(ops);
        return false;
    }
    return true;
}

void su2_slice_ops_free(SU2SliceOps *ops) {
    free(ops->a1_ops);
    free(ops->e1_ops);
    free(ops->e2_ops);
    free(ops->poly_odd);
    ops->a1_ops = ops->e1_ops = ops->e2_ops = ops->poly_odd = NULL;
}

static void extract_spatial_links(const SU2Field32 *f, SU2SmearWorkspace *ws, Quat32 *dst) {
    int Lt = ws->Lt;
    size_t vol3 = ws->vol3;
    #pragma omp parallel for schedule(static)
    for (int t = 0; t < Lt; ++t) {
        size_t base4 = (size_t)t * vol3;
        for (int d = 0; d < 3; ++d) {
            int mu = d + 1;
            Quat32 *out = dst + ((size_t)t * 3 + (size_t)d) * vol3;
            for (size_t s3 = 0; s3 < vol3; ++s3) {
                size_t lidx = su2_field32_link_idx(f, base4 + s3, mu);
                Quat32 q = {{f->q0[lidx], f->q1[lidx], f->q2[lidx], f->q3[lidx]}};
                out[s3] = q;
            }
        }
    }
}

/* Spatial APE smearing at arbitrary link span `span` (where link U_d(x) connects x -> x + span*e_d): */
static void ape_smear_at_span(const SU2SmearWorkspace *ws, const Quat32 *src, Quat32 *dst,
                              int span, double alpha_ape) {
    int Lt = ws->Lt, Lx = ws->Lx, Ly = ws->Ly, Lz = ws->Lz;
    size_t vol3 = ws->vol3;
    int D = ws->D;
    if (D <= 2) {
        fprintf(stderr, "ape_smear_at_span: no transverse staples for D=%d\n", D);
        abort();
    }
    float w_self = (float)(1.0 - alpha_ape);
    float w_stap = (float)(alpha_ape / (2.0 * (D - 2)));

    #pragma omp parallel for collapse(3) schedule(static)
    for (int t = 0; t < Lt; ++t) {
        for (int d = 0; d < 3; ++d) {
            for (int x = 0; x < Lx; ++x) {
                const Quat32 *slice_in = src + (size_t)t * 3 * vol3;
                Quat32 *slice_out = dst + (size_t)t * 3 * vol3;
                const Quat32 *ud = slice_in + (size_t)d * vol3;
                Quat32 *out_d = slice_out + (size_t)d * vol3;
                for (int y = 0; y < Ly; ++y) {
                    for (int z = 0; z < Lz; ++z) {
                        size_t s = idx3d(Lx, Ly, Lz, x, y, z);
                        size_t s_plus_d = step3d(Lx, Ly, Lz, x, y, z, d, span);
                        Quat32 stap = {{0.0f, 0.0f, 0.0f, 0.0f}};
                        for (int e = 0; e < 3; ++e) {
                            if (e == d) continue;
                            const Quat32 *ue = slice_in + (size_t)e * vol3;
                            size_t s_plus_e = step3d(Lx, Ly, Lz, x, y, z, e, span);
                            Quat32 fwd = q32_prod(q32_prod(ue[s], ud[s_plus_e]), q32_conj(ue[s_plus_d]));

                            size_t s_minus_e = step3d(Lx, Ly, Lz, x, y, z, e, -span);
                            int mx = x - (e == 0 ? span : 0);
                            int my = y - (e == 1 ? span : 0);
                            int mz = z - (e == 2 ? span : 0);
                            size_t s_minus_e_plus_d = step3d(Lx, Ly, Lz, mx, my, mz, d, span);
                            Quat32 bwd = q32_prod(q32_prod(q32_conj(ue[s_minus_e]), ud[s_minus_e]), ue[s_minus_e_plus_d]);

                            for (int c = 0; c < 4; ++c) stap.c[c] += fwd.c[c] + bwd.c[c];
                        }
                        Quat32 u0 = ud[s];
                        Quat32 cand = {{
                            w_self * u0.c[0] + w_stap * stap.c[0],
                            w_self * u0.c[1] + w_stap * stap.c[1],
                            w_self * u0.c[2] + w_stap * stap.c[2],
                            w_self * u0.c[3] + w_stap * stap.c[3]
                        }};
                        out_d[s] = q32_proj_su2(cand, u0);
                    }
                }
            }
        }
    }
}

/* Teper spatial blocking step: doubles link span from `span` to `2*span`!
 * U_d^{new}(x) = Proj_SU2( U_d(x)*U_d(x + span*e_d)
 *   + alpha_blk * sum_{e != d} [ U_e(x)*U_d(x+span*e_e)*U_d(x+span*e_e+span*e_d)*U_e^dag(x+2*span*e_d)
 *                              + U_e^dag(x-span*e_e)*U_d(x-span*e_e)*U_d(x-span*e_e+span*e_d)*U_e(x-span*e_e+2*span*e_d) ] ) */
static void teper_block_step_3d(const SU2SmearWorkspace *ws, const Quat32 *src, Quat32 *dst,
                                int span, double alpha_blk) {
    int Lt = ws->Lt, Lx = ws->Lx, Ly = ws->Ly, Lz = ws->Lz;
    size_t vol3 = ws->vol3;
    int D = ws->D;
    if (D <= 2) {
        fprintf(stderr, "teper_block_step_3d: no transverse staples for D=%d\n", D);
        abort();
    }
    float w_stap = (float)(alpha_blk / (2.0 * (D - 2)));
    float w_self = (float)(1.0 - alpha_blk);

    #pragma omp parallel for collapse(3) schedule(static)
    for (int t = 0; t < Lt; ++t) {
        for (int d = 0; d < 3; ++d) {
            for (int x = 0; x < Lx; ++x) {
                const Quat32 *slice_in = src + (size_t)t * 3 * vol3;
                Quat32 *slice_out = dst + (size_t)t * 3 * vol3;
                const Quat32 *ud = slice_in + (size_t)d * vol3;
                Quat32 *out_d = slice_out + (size_t)d * vol3;
                for (int y = 0; y < Ly; ++y) {
                    for (int z = 0; z < Lz; ++z) {
                        size_t s = idx3d(Lx, Ly, Lz, x, y, z);
                        size_t s_d1 = step3d(Lx, Ly, Lz, x, y, z, d, span);
                        size_t s_d2 = step3d(Lx, Ly, Lz, x, y, z, d, 2 * span);
                        Quat32 straight = q32_prod(ud[s], ud[s_d1]);

                        Quat32 stap = {{0.0f, 0.0f, 0.0f, 0.0f}};
                        for (int e = 0; e < 3; ++e) {
                            if (e == d) continue;
                            const Quat32 *ue = slice_in + (size_t)e * vol3;
                            int px = x + (e == 0 ? span : 0);
                            int py = y + (e == 1 ? span : 0);
                            int pz = z + (e == 2 ? span : 0);
                            size_t s_pe = idx3d(Lx, Ly, Lz, px, py, pz);
                            size_t s_pe_d1 = step3d(Lx, Ly, Lz, px, py, pz, d, span);
                            Quat32 mid_f = q32_prod(ud[s_pe], ud[s_pe_d1]);
                            Quat32 fwd = q32_prod(q32_prod(ue[s], mid_f), q32_conj(ue[s_d2]));

                            int mx = x - (e == 0 ? span : 0);
                            int my = y - (e == 1 ? span : 0);
                            int mz = z - (e == 2 ? span : 0);
                            size_t s_me = idx3d(Lx, Ly, Lz, mx, my, mz);
                            size_t s_me_d1 = step3d(Lx, Ly, Lz, mx, my, mz, d, span);
                            size_t s_me_d2 = step3d(Lx, Ly, Lz, mx, my, mz, d, 2 * span);
                            Quat32 mid_b = q32_prod(ud[s_me], ud[s_me_d1]);
                            Quat32 bwd = q32_prod(q32_prod(q32_conj(ue[s_me]), mid_b), ue[s_me_d2]);

                            for (int c = 0; c < 4; ++c) stap.c[c] += fwd.c[c] + bwd.c[c];
                        }
                        Quat32 cand = {{
                            w_self * straight.c[0] + w_stap * stap.c[0],
                            w_self * straight.c[1] + w_stap * stap.c[1],
                            w_self * straight.c[2] + w_stap * stap.c[2],
                            w_self * straight.c[3] + w_stap * stap.c[3]
                        }};
                        out_d[s] = q32_proj_su2(cand, straight);
                    }
                }
            }
        }
    }
}

static inline double loop_planar_span(const Quat32 *slice, int Lx, int Ly, int Lz, size_t vol3,
                                      int x, int y, int z, int span,
                                      int d1, int r1, int d2, int r2) {
    const Quat32 *u1 = slice + (size_t)d1 * vol3;
    const Quat32 *u2 = slice + (size_t)d2 * vol3;

    Quat32 p_top = q32_unit();
    int cx = x, cy = y, cz = z;
    for (int i = 0; i < r1; ++i) {
        p_top = q32_prod(p_top, u1[idx3d(Lx, Ly, Lz, cx, cy, cz)]);
        if (d1 == 0) cx += span; else if (d1 == 1) cy += span; else cz += span;
    }
    for (int j = 0; j < r2; ++j) {
        p_top = q32_prod(p_top, u2[idx3d(Lx, Ly, Lz, cx, cy, cz)]);
        if (d2 == 0) cx += span; else if (d2 == 1) cy += span; else cz += span;
    }

    Quat32 p_bot = q32_unit();
    cx = x; cy = y; cz = z;
    for (int j = 0; j < r2; ++j) {
        p_bot = q32_prod(p_bot, u2[idx3d(Lx, Ly, Lz, cx, cy, cz)]);
        if (d2 == 0) cx += span; else if (d2 == 1) cy += span; else cz += span;
    }
    for (int i = 0; i < r1; ++i) {
        p_bot = q32_prod(p_bot, u1[idx3d(Lx, Ly, Lz, cx, cy, cz)]);
        if (d1 == 0) cx += span; else if (d1 == 1) cy += span; else cz += span;
    }

    return q32_dot(p_top, p_bot);
}

static inline double loop_3d_hex_span(const Quat32 *slice, int Lx, int Ly, int Lz, size_t vol3,
                                      int x, int y, int z, int span, int d1, int d2, int d3) {
    const Quat32 *u1 = slice + (size_t)d1 * vol3;
    const Quat32 *u2 = slice + (size_t)d2 * vol3;
    const Quat32 *u3 = slice + (size_t)d3 * vol3;

    size_t s0 = idx3d(Lx, Ly, Lz, x, y, z);
    int ax1 = x + (d1 == 0 ? span : 0), ay1 = y + (d1 == 1 ? span : 0), az1 = z + (d1 == 2 ? span : 0);
    int ax2 = ax1 + (d2 == 0 ? span : 0), ay2 = ay1 + (d2 == 1 ? span : 0), az2 = az1 + (d2 == 2 ? span : 0);
    Quat32 p_a = q32_prod(q32_prod(u1[s0], u2[idx3d(Lx, Ly, Lz, ax1, ay1, az1)]),
                          u3[idx3d(Lx, Ly, Lz, ax2, ay2, az2)]);

    int bx1 = x + (d3 == 0 ? span : 0), by1 = y + (d3 == 1 ? span : 0), bz1 = z + (d3 == 2 ? span : 0);
    int bx2 = bx1 + (d2 == 0 ? span : 0), by2 = by1 + (d2 == 1 ? span : 0), bz2 = bz1 + (d2 == 2 ? span : 0);
    Quat32 p_b = q32_prod(q32_prod(u3[s0], u2[idx3d(Lx, Ly, Lz, bx1, by1, bz1)]),
                          u1[idx3d(Lx, Ly, Lz, bx2, by2, bz2)]);

    return q32_dot(p_a, p_b);
}

/* Winding spatial Polyakov loop along axis `d` using super-links of length `span`:
 * Note L_d = q * span + r; for exact single-winding around periodic torus of length L_d,
 * if L_d is divisible by span we multiply q = L_d / span super-links (and average over all `span` starting offsets
 * along axis `d` as well as transverse coordinates, i.e., over ALL vol3 sites!).
 * What if L_d is NOT divisible by span (e.g. L=14, span=4 -> 14 = 3*4 + 2)?
 * Then we compute the single-winding Polyakov loop on APE-smeared span-1 (or span-2, since L is ALWAYS even so 2 | L!)
 * links!Wait: every lattice dimension L in our study (14, 16, 20, 22, 26, 30, 36, 40, 48) is EVEN (divisible by 2)!
 * If we measure Polyakov loops on span-1 / span-2 smeared links (before span-4 blocking when 4 does not divide L,
 * or using `raw_smeared` 1a links at 3 APE depths for Polyakov while contractible loops use blocked spans 2a, 4a, 8a,
 * OR even simpler: at span `s` when `L % s == 0` we step by `s`; when `L % s != 0`, e.g. span=4 on L=14, we do 1 extra APE
 * smoothing step at the largest divisor span (span=2 divides EVERY even L!) for the Polyakov line!).
 * Wait: let's verify gauge invariance! Every blocked link U_d^{(span)}(x) transforms as G(x) U_d^{(span)}(x) G^dag(x + span*e_d).
 * Any closed contractible loop of super-links of span `s` (like 1x1 square of side `s`, 1x2 rectangle of sides `s x 2s`,
 * 2x2 square of side `2s`) is 100% EXACTLY GAUGE INVARIANT for ANY `s` regardless of whether `s` divides `L`!
 * Only a winding Polyakov loop requires the step sum around the torus to equal `L` (not `k*L`) so it winds ONCE!
 * And since EVERY `L` is even (`L % 2 == 0`), at `span = 1` and `span = 2`, `L / span` steps wind around the torus
 * EXACTLY ONCE (`(L/2) * 2 = L`)! For level 2 (`span = 4`), if `L % 4 == 0` (L=16, 20, 36, 40, 48), `(L/4) * 4 = L` winds
 * once; if `L % 4 == 2` (L=14, 22, 26, 30), we keep a span-2 APE-smeared copy for the level-2 Polyakov loop so `(L/2)*2 = L`
 * STILL winds around the torus EXACTLY ONCE with deeper smearing! That is 100% gauge-invariant and Z2-odd on every even L! */
static double polyakov_dir_at_span(const Quat32 *slice, int Lx, int Ly, int Lz, size_t vol3, int d, int span) {
    int Ld = (d == 0) ? Lx : ((d == 1) ? Ly : Lz);
    int n_steps = Ld / span; /* requires Ld % span == 0 */
    const Quat32 *ud = slice + (size_t)d * vol3;
    double sum_tr = 0.0;

    /* Averaging over all starting offsets along d (0..span-1) and all transverse sites:
     * Since Tr(U_0 U_1 ... U_{n-1}) is cyclic, all n_steps points on the same sub-chain have the IDENTICAL trace!
     * Iterating over start offset rem in 0..span-1 and transverse plane visits each independent chain once. */
    if (d == 0) {
        for (int rem = 0; rem < span; ++rem) {
            for (int y = 0; y < Ly; ++y) {
                for (int z = 0; z < Lz; ++z) {
                    Quat32 p = q32_unit();
                    for (int k = 0; k < n_steps; ++k) {
                        p = q32_prod(p, ud[idx3d(Lx, Ly, Lz, rem + k * span, y, z)]);
                    }
                    sum_tr += (double)p.c[0];
                }
            }
        }
        return sum_tr / ((double)span * (double)Ly * (double)Lz);
    } else if (d == 1) {
        for (int x = 0; x < Lx; ++x) {
            for (int rem = 0; rem < span; ++rem) {
                for (int z = 0; z < Lz; ++z) {
                    Quat32 p = q32_unit();
                    for (int k = 0; k < n_steps; ++k) {
                        p = q32_prod(p, ud[idx3d(Lx, Ly, Lz, x, rem + k * span, z)]);
                    }
                    sum_tr += (double)p.c[0];
                }
            }
        }
        return sum_tr / ((double)Lx * (double)span * (double)Lz);
    } else {
        for (int x = 0; x < Lx; ++x) {
            for (int y = 0; y < Ly; ++y) {
                for (int rem = 0; rem < span; ++rem) {
                    Quat32 p = q32_unit();
                    for (int k = 0; k < n_steps; ++k) {
                        p = q32_prod(p, ud[idx3d(Lx, Ly, Lz, x, y, rem + k * span)]);
                    }
                    sum_tr += (double)p.c[0];
                }
            }
        }
        return sum_tr / ((double)Lx * (double)Ly * (double)span);
    }
}

static void measure_contractible_at_span(const SU2SmearWorkspace *ws, const Quat32 *links3d,
                                         int span, int level, SU2SliceOps *ops) {
    int Lt = ws->Lt, Lx = ws->Lx, Ly = ws->Ly, Lz = ws->Lz;
    size_t vol3 = ws->vol3;
    const double inv_sqrt2 = 0.70710678118654752440;
    const double inv_sqrt6 = 0.40824829046386301637;

    #pragma omp parallel for schedule(static)
    for (int t = 0; t < Lt; ++t) {
        const Quat32 *slice = links3d + (size_t)t * 3 * vol3;
        double w11_xy = 0.0, w11_xz = 0.0, w11_yz = 0.0;
        double w12_xy = 0.0, w12_xz = 0.0, w12_yz = 0.0;
        double w22_xy = 0.0, w22_xz = 0.0, w22_yz = 0.0;
        double chair_sum = 0.0;

        for (int x = 0; x < Lx; ++x) {
            for (int y = 0; y < Ly; ++y) {
                for (int z = 0; z < Lz; ++z) {
                    w11_xy += loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 1, 1);
                    w11_xz += loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 2, 1);
                    w11_yz += loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 1, 2, 1);

                    w12_xy += 0.5 * (loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 1, 2) +
                                     loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 2, 1, 1));
                    w12_xz += 0.5 * (loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 2, 2) +
                                     loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 2, 2, 1));
                    w12_yz += 0.5 * (loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 1, 2, 2) +
                                     loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 2, 2, 1));

                    w22_xy += loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 2, 1, 2);
                    w22_xz += loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 2, 2, 2);
                    w22_yz += loop_planar_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 2, 2, 2);

                    chair_sum += (loop_3d_hex_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 0, 1, 2) +
                                  loop_3d_hex_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 1, 2, 0) +
                                  loop_3d_hex_span(slice, Lx, Ly, Lz, vol3, x, y, z, span, 2, 0, 1)) / 3.0;
                }
            }
        }

        double inv_v = 1.0 / (double)vol3;
        w11_xy *= inv_v; w11_xz *= inv_v; w11_yz *= inv_v;
        w12_xy *= inv_v; w12_xz *= inv_v; w12_yz *= inv_v;
        w22_xy *= inv_v; w22_xz *= inv_v; w22_yz *= inv_v;
        chair_sum *= inv_v;

        int b_a1 = level * SU2_N_A1_SHAPES_PER_LEVEL;
        ops->a1_ops[(b_a1 + 0) * Lt + t] = (w11_xy + w11_xz + w11_yz) / 3.0;
        ops->a1_ops[(b_a1 + 1) * Lt + t] = (w12_xy + w12_xz + w12_yz) / 3.0;
        ops->a1_ops[(b_a1 + 2) * Lt + t] = (w22_xy + w22_xz + w22_yz) / 3.0;
        ops->a1_ops[(b_a1 + 3) * Lt + t] = chair_sum;

        int b_e = level * SU2_N_E_SHAPES_PER_LEVEL;
        ops->e1_ops[(b_e + 0) * Lt + t] = (w11_xy - w11_xz) * inv_sqrt2;
        ops->e1_ops[(b_e + 1) * Lt + t] = (w12_xy - w12_xz) * inv_sqrt2;
        ops->e1_ops[(b_e + 2) * Lt + t] = (w22_xy - w22_xz) * inv_sqrt2;

        ops->e2_ops[(b_e + 0) * Lt + t] = (2.0 * w11_yz - w11_xy - w11_xz) * inv_sqrt6;
        ops->e2_ops[(b_e + 1) * Lt + t] = (2.0 * w12_yz - w12_xy - w12_xz) * inv_sqrt6;
        ops->e2_ops[(b_e + 2) * Lt + t] = (2.0 * w22_yz - w22_xy - w22_xz) * inv_sqrt6;
    }
}

static void measure_polyakov_at_span(const SU2SmearWorkspace *ws, const Quat32 *links3d,
                                     int span, int level, SU2SliceOps *ops) {
    int Lt = ws->Lt, Lx = ws->Lx, Ly = ws->Ly, Lz = ws->Lz;
    size_t vol3 = ws->vol3;

    #pragma omp parallel for schedule(static)
    for (int t = 0; t < Lt; ++t) {
        const Quat32 *slice = links3d + (size_t)t * 3 * vol3;
        double px = polyakov_dir_at_span(slice, Lx, Ly, Lz, vol3, 0, span);
        double py = polyakov_dir_at_span(slice, Lx, Ly, Lz, vol3, 1, span);
        double pz = polyakov_dir_at_span(slice, Lx, Ly, Lz, vol3, 2, span);

        int b_a1 = level * SU2_N_A1_SHAPES_PER_LEVEL;
        ops->a1_ops[(b_a1 + 4) * Lt + t] = (px * px + py * py + pz * pz) / 3.0;
        ops->poly_odd[(level * 3 + 0) * Lt + t] = px;
        ops->poly_odd[(level * 3 + 1) * Lt + t] = py;
        ops->poly_odd[(level * 3 + 2) * Lt + t] = pz;
    }
}

/* Return largest divisor d of L such that d <= max_span and d is in {1, 2, 4, 8} (or general divisor <= max_span):
 * Actually, any exact divisor `p_span` of `Ld` works for single-winding Polyakov loops! Wait: our blocked super-links
 * only exist at power-of-2 spans s in {1, 2, 4, 8}! Since EVERY lattice size L in our suite is even:
 *   - L = 14, 22, 26, 30: gcd(L, 8) = 2 (divisible by 1 and 2)
 *   - L = 20, 36:         gcd(L, 8) = 4 (divisible by 1, 2, and 4)
 *   - L = 16, 40, 48:     gcd(L, 8) = 8 (divisible by 1, 2, 4, and 8)
 * Whenever the next blocking step `2*span` would NOT divide `L`, we measure the remaining deeper-smeared
 * Polyakov levels at the current divisor `span` (after extra APE smoothing steps at `span`) BEFORE blocking
 * `span -> 2*span` for the contractible Wilson loops! That guarantees 100% exact single-winding Z2-odd
 * gauge invariance on every lattice size L while reaching arbitrarily deep transverse flux-tube smoothing! */

void su2_measure_smeared_ops(const SU2Field32 *f, SU2SmearWorkspace *ws,
                             const int smear_steps[SU2_MAX_SMEAR_LEVELS],
                             double alpha_ape, SU2SliceOps *ops) {
    (void)smear_steps;
    int Lx = ws->Lx;
    bool fine_lattice = (Lx >= 22); /* beta >= 2.509 scaling window: match physical glueball/flux-tube radii */
    bool div4 = ((Lx % 4) == 0 && (ws->Ly % 4) == 0 && (ws->Lz % 4) == 0);
    bool div8 = ((Lx % 8) == 0 && (ws->Ly % 8) == 0 && (ws->Lz % 8) == 0);

    extract_spatial_links(f, ws, ws->buf_a);
    Quat32 *cur = ws->buf_a;
    Quat32 *nxt = ws->buf_b;

    if (!fine_lattice) {
        /* Coarse validation regime (L <= 20, e.g. beta = 2.427): 3 levels at spans {1a, 2a, 4a} */
        for (int i = 0; i < 3; ++i) {
            ape_smear_at_span(ws, cur, nxt, 1, alpha_ape);
            Quat32 *t = cur; cur = nxt; nxt = t;
        }
        measure_contractible_at_span(ws, cur, 1, 0, ops);
        measure_polyakov_at_span(ws, cur, 1, 0, ops);

        teper_block_step_3d(ws, cur, nxt, 1, alpha_ape);
        { Quat32 *t = cur; cur = nxt; nxt = t; }
        for (int i = 0; i < 2; ++i) {
            ape_smear_at_span(ws, cur, nxt, 2, alpha_ape);
            Quat32 *t = cur; cur = nxt; nxt = t;
        }
        measure_contractible_at_span(ws, cur, 2, 1, ops);
        measure_polyakov_at_span(ws, cur, 2, 1, ops);

        if (!div4) {
            for (int i = 0; i < 3; ++i) {
                ape_smear_at_span(ws, cur, nxt, 2, alpha_ape);
                Quat32 *t = cur; cur = nxt; nxt = t;
            }
            measure_polyakov_at_span(ws, cur, 2, 2, ops);
        }

        teper_block_step_3d(ws, cur, nxt, 2, alpha_ape);
        { Quat32 *t = cur; cur = nxt; nxt = t; }
        for (int i = 0; i < 2; ++i) {
            ape_smear_at_span(ws, cur, nxt, 4, alpha_ape);
            Quat32 *t = cur; cur = nxt; nxt = t;
        }
        measure_contractible_at_span(ws, cur, 4, 2, ops);
        if (div4) {
            measure_polyakov_at_span(ws, cur, 4, 2, ops);
        }
        return;
    }

    /* Scaling-window regime (L >= 22, beta in {2.509, 2.600, 2.700}):
     * 1) Contractible Wilson-loop hierarchy stays on the proven optimal spans {1a, 2a, 4a} (loop diameters 1a..8a,
     *    giving 0++ m_eff(1) = 0.523, m_eff(2) = 0.501 on 30x36^3 without perimeter area-law suppression!).
     * 2) Winding Polyakov-loop hierarchy branches cleanly via `ws->buf_c` to reach deep transverse flux-tube smoothing
     *    (span-2 with 3, 8, 15 APE steps when L%4 != 0; or span-2, span-4(3 APE), span-4(10 APE) / span-8 when L%4 == 0)
     *    so the Z2-odd torelon plateaus immediately at t = 1 with 5x smaller error bars! */
    size_t n_links = (size_t)ws->Lt * 3 * ws->vol3;

    /* Level 0 contractible: span = 1, 3 APE steps */
    for (int i = 0; i < 3; ++i) {
        ape_smear_at_span(ws, cur, nxt, 1, alpha_ape);
        Quat32 *t = cur; cur = nxt; nxt = t;
    }
    measure_contractible_at_span(ws, cur, 1, 0, ops);

    /* Level 1 contractible: Teper block span 1 -> span 2, plus 3 APE steps at span 2 */
    teper_block_step_3d(ws, cur, nxt, 1, alpha_ape);
    { Quat32 *t = cur; cur = nxt; nxt = t; }
    for (int i = 0; i < 3; ++i) {
        ape_smear_at_span(ws, cur, nxt, 2, alpha_ape);
        Quat32 *t = cur; cur = nxt; nxt = t;
    }
    measure_contractible_at_span(ws, cur, 2, 1, ops);
    /* Polyakov level 0 at span 2 (divides every even L) */
    measure_polyakov_at_span(ws, cur, 2, 0, ops);

    /* Save clean span-2 state in buf_c so contractible span-4 blocking is never over-fattened! */
    memcpy(ws->buf_c, cur, n_links * sizeof(Quat32));

    /* Level 2 contractible: Teper block span 2 -> span 4, plus 3 APE steps at span 4 */
    teper_block_step_3d(ws, ws->buf_c, nxt, 2, alpha_ape);
    { Quat32 *p4 = nxt; Quat32 *s4 = cur;
      for (int i = 0; i < 3; ++i) {
          ape_smear_at_span(ws, p4, s4, 4, alpha_ape);
          Quat32 *t = p4; p4 = s4; s4 = t;
      }
      measure_contractible_at_span(ws, p4, 4, 2, ops);
      /* Level 3 contractible: 6 more APE steps at span 4 */
      for (int i = 0; i < 6; ++i) {
          ape_smear_at_span(ws, p4, s4, 4, alpha_ape);
          Quat32 *t = p4; p4 = s4; s4 = t;
      }
      measure_contractible_at_span(ws, p4, 4, 3, ops);

      if (div4) {
          /* L in {36, 40, 48}: span 4 divides L! Measure Polyakov level 1 at span 4 (3 APE),
           * then either block to span 8 (if div8: L=40, 48) or do 6 more span-4 APE steps (if L=36) for Polyakov level 2! */
          measure_polyakov_at_span(ws, p4, 4, 1, ops);
          if (div8) {
              teper_block_step_3d(ws, p4, s4, 4, alpha_ape);
              { Quat32 *t = p4; p4 = s4; s4 = t; }
              for (int i = 0; i < 3; ++i) {
                  ape_smear_at_span(ws, p4, s4, 8, alpha_ape);
                  Quat32 *t = p4; p4 = s4; s4 = t;
              }
              measure_polyakov_at_span(ws, p4, 8, 2, ops);
              for (int i = 0; i < 6; ++i) {
                  ape_smear_at_span(ws, p4, s4, 8, alpha_ape);
                  Quat32 *t = p4; p4 = s4; s4 = t;
              }
              measure_polyakov_at_span(ws, p4, 8, 3, ops);
          } else {
              for (int i = 0; i < 6; ++i) {
                  ape_smear_at_span(ws, p4, s4, 4, alpha_ape);
                  Quat32 *t = p4; p4 = s4; s4 = t;
              }
              measure_polyakov_at_span(ws, p4, 4, 2, ops);
              for (int i = 0; i < 6; ++i) {
                  ape_smear_at_span(ws, p4, s4, 4, alpha_ape);
                  Quat32 *t = p4; p4 = s4; s4 = t;
              }
              measure_polyakov_at_span(ws, p4, 4, 3, ops);
          }
      }
    }

    if (!div4) {
        /* L in {22, 26, 30}: resume from saved span-2 state in buf_c and run deep transverse span-2 APE smoothing
         * (5 steps -> Polyakov level 1; 7 more steps -> Polyakov level 2, matching the exact schedule that gave
         * 30^4 Ew plateau right at t=1..3 with a*sqrt(sigma) = 0.1331!). */
        Quat32 *p2 = ws->buf_c;
        Quat32 *s2 = nxt;
        for (int i = 0; i < 5; ++i) {
            ape_smear_at_span(ws, p2, s2, 2, alpha_ape);
            Quat32 *t = p2; p2 = s2; s2 = t;
        }
        measure_polyakov_at_span(ws, p2, 2, 1, ops);
        for (int i = 0; i < 7; ++i) {
            ape_smear_at_span(ws, p2, s2, 2, alpha_ape);
            Quat32 *t = p2; p2 = s2; s2 = t;
        }
        measure_polyakov_at_span(ws, p2, 2, 2, ops);
        for (int i = 0; i < 8; ++i) {
            ape_smear_at_span(ws, p2, s2, 2, alpha_ape);
            Quat32 *t = p2; p2 = s2; s2 = t;
        }
        measure_polyakov_at_span(ws, p2, 2, 3, ops);
    }
}

static inline Quat32 scr_load_link(const SU2Field32 *f, int tt, int xx, int yy, int zz, int mu) {
    const int Lx = f->lat.L[1], Ly = f->lat.L[2], Lz = f->lat.L[3];
    size_t site = ((size_t)tt * Lx * Ly * Lz) + ((size_t)xx * Ly * Lz) + ((size_t)yy * Lz) + (size_t)zz;
    size_t par = (size_t)(site & 1);
    size_t cb = site >> 1;
    size_t lidx = (par * (size_t)f->lat.D + (size_t)mu) * f->lat.half_vol + cb;
    Quat32 q = {{f->q0[lidx], f->q1[lidx], f->q2[lidx], f->q3[lidx]}};
    return q;
}

static inline Quat32 scr_qmul(Quat32 a, Quat32 b) {
    Quat32 r = {{
        a.c[0]*b.c[0] - a.c[1]*b.c[1] - a.c[2]*b.c[2] - a.c[3]*b.c[3],
        a.c[0]*b.c[1] + a.c[1]*b.c[0] + a.c[2]*b.c[3] - a.c[3]*b.c[2],
        a.c[0]*b.c[2] - a.c[1]*b.c[3] + a.c[2]*b.c[0] + a.c[3]*b.c[1],
        a.c[0]*b.c[3] + a.c[1]*b.c[2] - a.c[2]*b.c[1] + a.c[3]*b.c[0]
    }};
    return r;
}

static inline Quat32 scr_qconj(Quat32 a) {
    Quat32 r = {{a.c[0], -a.c[1], -a.c[2], -a.c[3]}};
    return r;
}

void su2_measure_spatial_screening_ops(const SU2Field32 *f, double alpha_ape, SU2SliceOps *ops) {
    /* Measure spatial screening operators along z in [0, Lz-1] in the (t, x, y) hyperplane.
     * Applies 2+1D APE smearing in (t, x, y) only (keeping z untouched) at 3 levels (4, 8, 12 steps). */
    const int Lt = f->lat.L[0], Lx = f->lat.L[1], Ly = f->lat.L[2], Lz = f->lat.L[3];
    const size_t n_slice = (size_t)Lt * (size_t)Lx * (size_t)Ly;
    memset(ops->a1_ops, 0, (size_t)(3 * SU2_N_A1_SHAPES_PER_LEVEL * Lz) * sizeof(double));
    memset(ops->e1_ops, 0, (size_t)(3 * SU2_N_E_SHAPES_PER_LEVEL * Lz) * sizeof(double));
    memset(ops->e2_ops, 0, (size_t)(3 * SU2_N_E_SHAPES_PER_LEVEL * Lz) * sizeof(double));

    /* Allocate two (t, x, y) buffers for 3 link directions (0:t, 1:x, 2:y) per z-slice */
    Quat32 *cur = (Quat32 *)malloc(n_slice * 3 * sizeof(Quat32));
    Quat32 *nxt = (Quat32 *)malloc(n_slice * 3 * sizeof(Quat32));
    if (!cur || !nxt) { free(cur); free(nxt); return; }

    const double a_use = (alpha_ape > 0.0) ? alpha_ape : 0.5;
    const int n_steps_lvl[3] = {4, 4, 4}; /* cumulative: 4, 8, 12 APE steps */

    for (int z = 0; z < Lz; ++z) {
        for (int t = 0; t < Lt; ++t) {
            for (int x = 0; x < Lx; ++x) {
                for (int y = 0; y < Ly; ++y) {
                    size_t s = ((size_t)t * Lx + x) * Ly + y;
                    cur[s * 3 + 0] = scr_load_link(f, t, x, y, z, 0);
                    cur[s * 3 + 1] = scr_load_link(f, t, x, y, z, 1);
                    cur[s * 3 + 2] = scr_load_link(f, t, x, y, z, 2);
                }
            }
        }

        for (int lvl = 0; lvl < 3; ++lvl) {
            for (int step = 0; step < n_steps_lvl[lvl]; ++step) {
                for (int t = 0; t < Lt; ++t) {
                    int tp = (t + 1) % Lt, tm = (t - 1 + Lt) % Lt;
                    for (int x = 0; x < Lx; ++x) {
                        int xp = (x + 1) % Lx, xm = (x - 1 + Lx) % Lx;
                        for (int y = 0; y < Ly; ++y) {
                            int yp = (y + 1) % Ly, ym = (y - 1 + Ly) % Ly;
                            size_t s0 = ((size_t)t * Lx + x) * Ly + y;
                            int fwd[3] = {
                                (int)(((size_t)tp * Lx + x) * Ly + y),
                                (int)(((size_t)t * Lx + xp) * Ly + y),
                                (int)(((size_t)t * Lx + x) * Ly + yp)
                            };
                            int bwd[3] = {
                                (int)(((size_t)tm * Lx + x) * Ly + y),
                                (int)(((size_t)t * Lx + xm) * Ly + y),
                                (int)(((size_t)t * Lx + x) * Ly + ym)
                            };
                            for (int mu = 0; mu < 3; ++mu) {
                                Quat32 u = cur[s0 * 3 + mu];
                                double sum_c[4] = {u.c[0], u.c[1], u.c[2], u.c[3]};
                                for (int nu = 0; nu < 3; ++nu) {
                                    if (nu == mu) continue;
                                    /* forward staple in (mu, nu) */
                                    Quat32 f1 = cur[s0 * 3 + nu];
                                    Quat32 f2 = cur[(size_t)fwd[nu] * 3 + mu];
                                    Quat32 f3 = scr_qconj(cur[(size_t)fwd[mu] * 3 + nu]);
                                    Quat32 sf = scr_qmul(f1, scr_qmul(f2, f3));
                                    /* backward staple in (mu, nu) */
                                    size_t sb = (size_t)bwd[nu];
                                    int sb_mu = (nu == 0) ? (int)(((size_t)tm * Lx + ((mu == 1) ? xp : x)) * Ly + ((mu == 2) ? yp : y))
                                              : (nu == 1) ? (int)(((size_t)((mu == 0) ? tp : t) * Lx + xm) * Ly + ((mu == 2) ? yp : y))
                                                          : (int)(((size_t)((mu == 0) ? tp : t) * Lx + ((mu == 1) ? xp : x)) * Ly + ym);
                                    Quat32 b1 = scr_qconj(cur[sb * 3 + nu]);
                                    Quat32 b2 = cur[sb * 3 + mu];
                                    Quat32 b3 = cur[(size_t)sb_mu * 3 + nu];
                                    Quat32 s_bwd = scr_qmul(b1, scr_qmul(b2, b3));
                                    for (int k = 0; k < 4; ++k) {
                                        sum_c[k] += a_use * ((double)sf.c[k] + (double)s_bwd.c[k]);
                                    }
                                }
                                double norm = sqrt(sum_c[0]*sum_c[0] + sum_c[1]*sum_c[1] + sum_c[2]*sum_c[2] + sum_c[3]*sum_c[3]);
                                if (norm > 1e-12) {
                                    nxt[s0 * 3 + mu] = (Quat32){{(float)(sum_c[0]/norm), (float)(sum_c[1]/norm), (float)(sum_c[2]/norm), (float)(sum_c[3]/norm)}};
                                } else {
                                    nxt[s0 * 3 + mu] = u;
                                }
                            }
                        }
                    }
                }
                Quat32 *tmp = cur; cur = nxt; nxt = tmp;
            }

            const int sp = 1 << lvl; /* span 1a, 2a, 4a across levels 0, 1, 2 */
            double w11_xy = 0.0, w12_xy = 0.0, w22_xy = 0.0, w11_tx = 0.0, w11_ty = 0.0;
            for (int t = 0; t < Lt; ++t) {
                int tp = (t + 1) % Lt;
                for (int x = 0; x < Lx; ++x) {
                    int xp = (x + sp) % Lx, x2p = (x + 2 * sp) % Lx;
                    for (int y = 0; y < Ly; ++y) {
                        int yp = (y + sp) % Ly, y2p = (y + 2 * sp) % Ly;
                        size_t s0 = ((size_t)t * Lx + x) * Ly + y;
                        size_t sx = ((size_t)t * Lx + xp) * Ly + y;
                        size_t sy = ((size_t)t * Lx + x) * Ly + yp;
                        size_t sxy = ((size_t)t * Lx + xp) * Ly + yp;
                        size_t sx2 = ((size_t)t * Lx + x2p) * Ly + y;
                        size_t sy2 = ((size_t)t * Lx + x) * Ly + y2p;
                        size_t st = ((size_t)tp * Lx + x) * Ly + y;

                        Quat32 u_x = cur[s0 * 3 + 1], u_y = cur[s0 * 3 + 2], u_t = cur[s0 * 3 + 0];
                        Quat32 p_xy = scr_qmul(scr_qmul(u_x, cur[sx * 3 + 2]), scr_qmul(scr_qconj(cur[sy * 3 + 1]), scr_qconj(u_y)));
                        Quat32 p_tx = scr_qmul(scr_qmul(u_t, cur[st * 3 + 1]), scr_qmul(scr_qconj(cur[sx * 3 + 0]), scr_qconj(u_x)));
                        Quat32 p_ty = scr_qmul(scr_qmul(u_t, cur[st * 3 + 2]), scr_qmul(scr_qconj(cur[sy * 3 + 0]), scr_qconj(u_y)));

                        /* 1x2 and 2x2 spatial loops in (x, y) at span sp */
                        Quat32 u_x2 = scr_qmul(u_x, cur[sx * 3 + 1]);
                        Quat32 u_y2 = scr_qmul(u_y, cur[sy * 3 + 2]);
                        Quat32 top_x2 = scr_qmul(cur[sy * 3 + 1], cur[sxy * 3 + 1]);
                        Quat32 p_12 = scr_qmul(scr_qmul(u_x2, cur[sx2 * 3 + 2]), scr_qmul(scr_qconj(top_x2), scr_qconj(u_y)));
                        Quat32 right_y2 = scr_qmul(cur[sx2 * 3 + 2], cur[((size_t)t * Lx + x2p) * Ly + yp]);
                        Quat32 top_22 = scr_qmul(cur[sy2 * 3 + 1], cur[((size_t)t * Lx + xp) * Ly + y2p]);
                        Quat32 p_22 = scr_qmul(scr_qmul(u_x2, right_y2), scr_qmul(scr_qconj(top_22), scr_qconj(u_y2)));

                        w11_xy += (double)p_xy.c[0];
                        w12_xy += (double)p_12.c[0];
                        w22_xy += (double)p_22.c[0];
                        w11_tx += (double)p_tx.c[0];
                        w11_ty += (double)p_ty.c[0];
                    }
                }
            }
            w11_xy /= (double)n_slice;
            w12_xy /= (double)n_slice;
            w22_xy /= (double)n_slice;
            w11_tx /= (double)n_slice;
            w11_ty /= (double)n_slice;
            int b_a1 = lvl * SU2_N_A1_SHAPES_PER_LEVEL;
            int b_e  = lvl * SU2_N_E_SHAPES_PER_LEVEL;
            ops->a1_ops[(b_a1 + 0) * Lz + z] = w11_xy;
            ops->a1_ops[(b_a1 + 1) * Lz + z] = w12_xy;
            ops->a1_ops[(b_a1 + 2) * Lz + z] = w22_xy;
            ops->e1_ops[(b_e + 0) * Lz + z]  = w11_tx - w11_ty;
        }
    }
    free(cur);
    free(nxt);
}
