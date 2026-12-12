#include "z2_scalar.h"
#include "../lattice/rng.h"
#include <stdlib.h>
#include <math.h>

bool z2_scalar_init(Z2ScalarField *f, int Lt, int Lx, int Lz_unused, int Lz, int init_val) {
    if (!lattice4d_init(&f->lat, Lt, Lx, Lz_unused, Lz)) return false;
    f->links = (int8_t *)malloc(4 * f->lat.vol * sizeof(int8_t));
    if (!f->links) return false;
    int8_t v = (init_val >= 0) ? 1 : -1;
    for (size_t i = 0; i < 4 * f->lat.vol; ++i) {
        f->links[i] = v;
    }
    return true;
}

void z2_scalar_free(Z2ScalarField *f) {
    free(f->links);
    f->links = NULL;
}

int z2_scalar_staple_sum(const Z2ScalarField *f, size_t site, int mu) {
    const Lattice4D *lat = &f->lat;
    size_t x_plus_mu = lattice4d_step(lat, site, mu, 1);
    int sum = 0;
    for (int nu = 0; nu < 4; ++nu) {
        if (nu == mu) continue;
        /* Forward staple: U_nu(x+mu) * U_mu(x+nu) * U_nu(x) */
        size_t x_plus_nu = lattice4d_step(lat, site, nu, 1);
        int fwd = f->links[x_plus_mu * 4 + nu] *
                  f->links[x_plus_nu * 4 + mu] *
                  f->links[site * 4 + nu];
        /* Backward staple: U_nu(x+mu-nu) * U_mu(x-nu) * U_nu(x-nu) */
        size_t x_minus_nu = lattice4d_step(lat, site, nu, -1);
        size_t x_plus_mu_minus_nu = lattice4d_step(lat, x_minus_nu, mu, 1);
        int bwd = f->links[x_plus_mu_minus_nu * 4 + nu] *
                  f->links[x_minus_nu * 4 + mu] *
                  f->links[x_minus_nu * 4 + nu];
        sum += fwd + bwd;
    }
    return sum;
}

int64_t z2_scalar_total_plaquette_sum(const Z2ScalarField *f) {
    const Lattice4D *lat = &f->lat;
    int64_t total = 0;
    for (size_t site = 0; site < lat->vol; ++site) {
        for (int mu = 0; mu < 4; ++mu) {
            size_t x_mu = lattice4d_step(lat, site, mu, 1);
            for (int nu = mu + 1; nu < 4; ++nu) {
                size_t x_nu = lattice4d_step(lat, site, nu, 1);
                int p = f->links[site * 4 + mu] *
                        f->links[x_mu * 4 + nu] *
                        f->links[x_nu * 4 + mu] *
                        f->links[site * 4 + nu];
                total += p;
            }
        }
    }
    return total;
}

double z2_scalar_mean_plaquette(const Z2ScalarField *f) {
    double n_plaq = 6.0 * (double)f->lat.vol;
    return (double)z2_scalar_total_plaquette_sum(f) / n_plaq;
}

void z2_precompute_thresholds(double beta, uint64_t thresh[7]) {
    /* dS = 2 * U * staple_sum in {-12, -8, -4, 0, +4, +8, +12} -> k = dS/4 + 3 in 0..6 */
    for (int k = 0; k < 7; ++k) {
        int dS = (k - 3) * 4;
        if (dS <= 0) {
            thresh[k] = UINT64_MAX;
        } else {
            double p = exp(-beta * (double)dS);
            if (p >= 1.0) {
                thresh[k] = UINT64_MAX;
            } else if (p <= 0.0) {
                thresh[k] = 0ULL;
            } else {
                thresh[k] = (uint64_t)(p * 18446744073709551616.0);
            }
        }
    }
}

void z2_scalar_update_color(Z2ScalarField *f, int mu, int parity, uint64_t seed,
                            uint64_t sweep, const uint64_t thresh[7], uint8_t *flip_log) {
    const Lattice4D *lat = &f->lat;
    uint32_t color = (uint32_t)(mu * 2 + parity);
    size_t log_idx = 0;
    for (size_t site = 0; site < lat->vol; ++site) {
        int c[4];
        lattice4d_coords(lat, site, c);
        if (lattice4d_parity(c) != parity) continue;

        int u = f->links[site * 4 + mu];
        int stap = z2_scalar_staple_sum(f, site, mu);
        int dS = 2 * u * stap; /* in {-12, -8, -4, 0, 4, 8, 12} */
        int k = (dS / 4) + 3;
        uint64_t r = lattice_rng_word(seed, sweep, color, (uint64_t)site);
        bool accept = (thresh[k] == UINT64_MAX) || (r < thresh[k]);
        if (accept) {
            f->links[site * 4 + mu] = (int8_t)(-u);
        }
        if (flip_log) {
            flip_log[log_idx++] = accept ? 1 : 0;
        }
    }
}

void z2_scalar_sweep(Z2ScalarField *f, uint64_t seed, uint64_t sweep, const uint64_t thresh[7]) {
    for (int mu = 0; mu < 4; ++mu) {
        for (int parity = 0; parity < 2; ++parity) {
            z2_scalar_update_color(f, mu, parity, seed, sweep, thresh, NULL);
        }
    }
}
