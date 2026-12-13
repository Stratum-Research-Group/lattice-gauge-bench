#include "z2_packed.h"
#include "../lattice/rng.h"
#include <stdlib.h>
#include <string.h>
#include <immintrin.h>

bool z2_packed_has_avx512_vpopcntdq(void) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_cpu_supports("avx512vpopcntdq") != 0;
#else
    return false;
#endif
}

static uint64_t popcnt_words_scalar(const uint64_t *words, size_t n_words) {
    uint64_t sum = 0;
    for (size_t i = 0; i < n_words; ++i) {
        sum += (uint64_t)__builtin_popcountll(words[i]);
    }
    return sum;
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((target("avx512vpopcntdq,avx512f")))
static uint64_t popcnt_words_avx512(const uint64_t *words, size_t n_words) {
    __m512i acc = _mm512_setzero_si512();
    size_t i = 0;
    for (; i + 8 <= n_words; i += 8) {
        __m512i v = _mm512_loadu_si512((const void *)(words + i));
        __m512i c = _mm512_popcnt_epi64(v);
        acc = _mm512_add_epi64(acc, c);
    }
    uint64_t lanes[8];
    _mm512_storeu_si512((void *)lanes, acc);
    uint64_t sum = 0;
    for (int k = 0; k < 8; ++k) sum += lanes[k];
    for (; i < n_words; ++i) {
        sum += (uint64_t)__builtin_popcountll(words[i]);
    }
    return sum;
}
#endif

static uint64_t popcnt_words(const uint64_t *words, size_t n_words, Z2PopcntMode mode) {
#if defined(__GNUC__) || defined(__clang__)
    if (mode == Z2_POPCNT_AVX512) {
        return popcnt_words_avx512(words, n_words);
    }
#else
    (void)mode;
#endif
    return popcnt_words_scalar(words, n_words);
}

bool z2_packed_init(Z2PackedField *f, int Lt, int Lx, int Ly, int Lz, int init_val, bool force_scalar) {
    if (!lattice4d_init(&f->lat, Lt, Lx, Ly, Lz)) return false;
    size_t vol = f->lat.vol;
    size_t n_links = 4 * vol;
    f->n_words = (n_links + 63) / 64;
    f->p_words = (6 * vol + 63) / 64;
    f->bits = (uint64_t *)calloc(f->n_words, sizeof(uint64_t));
    f->flip_mask = (uint64_t *)calloc(f->n_words, sizeof(uint64_t));
    f->p_bits = (uint64_t *)calloc(f->p_words, sizeof(uint64_t));
    f->nbr = (uint32_t *)malloc(8 * vol * sizeof(uint32_t));
    f->parity = (uint8_t *)malloc(vol * sizeof(uint8_t));
    if (!f->bits || !f->flip_mask || !f->p_bits || !f->nbr || !f->parity) {
        free(f->bits);
        free(f->flip_mask);
        free(f->p_bits);
        free(f->nbr);
        free(f->parity);
        return false;
    }
    for (size_t s = 0; s < vol; ++s) {
        int c[4];
        lattice4d_coords(&f->lat, s, c);
        f->parity[s] = (uint8_t)lattice4d_parity(c);
        for (int mu = 0; mu < 4; ++mu) {
            f->nbr[s * 8 + mu] = (uint32_t)lattice4d_step(&f->lat, s, mu, 1);
            f->nbr[s * 8 + 4 + mu] = (uint32_t)lattice4d_step(&f->lat, s, mu, -1);
        }
    }
    if (init_val < 0) {
        for (size_t i = 0; i < n_links; ++i) {
            f->bits[i >> 6] |= (1ULL << (i & 63));
        }
    }
    f->popcnt_mode = (!force_scalar && z2_packed_has_avx512_vpopcntdq()) ? Z2_POPCNT_AVX512 : Z2_POPCNT_SCALAR;
    return true;
}

void z2_packed_free(Z2PackedField *f) {
    free(f->bits);
    free(f->flip_mask);
    free(f->p_bits);
    free(f->nbr);
    free(f->parity);
    f->bits = NULL;
    f->flip_mask = NULL;
    f->p_bits = NULL;
    f->nbr = NULL;
    f->parity = NULL;
}

int64_t z2_packed_total_plaquette_sum(const Z2PackedField *f) {
    size_t vol = f->lat.vol;
    size_t n_plaq = 6 * vol;
    memset(f->p_bits, 0, f->p_words * sizeof(uint64_t));

    size_t pidx = 0;
    for (size_t site = 0; site < vol; ++site) {
        const uint32_t *nb = f->nbr + site * 8;
        for (int mu = 0; mu < 4; ++mu) {
            size_t x_mu = nb[mu];
            uint64_t b0 = z2_packed_get_bit(f, site * 4 + (size_t)mu);
            for (int nu = mu + 1; nu < 4; ++nu) {
                size_t x_nu = nb[nu];
                uint64_t b1 = z2_packed_get_bit(f, x_mu * 4 + (size_t)nu);
                uint64_t b2 = z2_packed_get_bit(f, x_nu * 4 + (size_t)mu);
                uint64_t b3 = z2_packed_get_bit(f, site * 4 + (size_t)nu);
                uint64_t pb = b0 ^ b1 ^ b2 ^ b3;
                f->p_bits[pidx >> 6] |= (pb << (pidx & 63));
                pidx++;
            }
        }
    }

    uint64_t neg_count = popcnt_words(f->p_bits, f->p_words, f->popcnt_mode);
    return (int64_t)n_plaq - 2 * (int64_t)neg_count;
}

double z2_packed_mean_plaquette(const Z2PackedField *f) {
    double n_plaq = 6.0 * (double)f->lat.vol;
    return (double)z2_packed_total_plaquette_sum(f) / n_plaq;
}

static inline int z2_packed_staple_sum(const Z2PackedField *f, size_t site, int mu) {
    const uint32_t *nb = f->nbr + site * 8;
    size_t x_plus_mu = nb[mu];
    int neg_staples = 0;
    for (int nu = 0; nu < 4; ++nu) {
        if (nu == mu) continue;
        size_t x_plus_nu = nb[nu];
        uint64_t fwd_bit = z2_packed_get_bit(f, x_plus_mu * 4 + (size_t)nu) ^
                           z2_packed_get_bit(f, x_plus_nu * 4 + (size_t)mu) ^
                           z2_packed_get_bit(f, site * 4 + (size_t)nu);

        size_t x_minus_nu = nb[4 + nu];
        size_t x_plus_mu_minus_nu = f->nbr[x_minus_nu * 8 + mu];
        uint64_t bwd_bit = z2_packed_get_bit(f, x_plus_mu_minus_nu * 4 + (size_t)nu) ^
                           z2_packed_get_bit(f, x_minus_nu * 4 + (size_t)mu) ^
                           z2_packed_get_bit(f, x_minus_nu * 4 + (size_t)nu);

        neg_staples += (int)(fwd_bit + bwd_bit);
    }
    return 6 - 2 * neg_staples;
}

void z2_packed_update_color(Z2PackedField *f, int mu, int parity, uint64_t seed,
                            uint64_t sweep, const uint64_t thresh[7], uint8_t *flip_log) {
    size_t vol = f->lat.vol;
    uint32_t color = (uint32_t)(mu * 2 + parity);
    memset(f->flip_mask, 0, f->n_words * sizeof(uint64_t));

    size_t log_idx = 0;
    for (size_t site = 0; site < vol; ++site) {
        if ((int)f->parity[site] != parity) continue;

        size_t link_idx = site * 4 + (size_t)mu;
        int u = z2_packed_get_bit(f, link_idx) ? -1 : 1;
        int stap = z2_packed_staple_sum(f, site, mu);
        int dS = 2 * u * stap;
        int k = (dS / 4) + 3;
        uint64_t r = lattice_rng_word(seed, sweep, color, (uint64_t)site);
        bool accept = (thresh[k] == UINT64_MAX) || (r < thresh[k]);
        if (accept) {
            f->flip_mask[link_idx >> 6] |= (1ULL << (link_idx & 63));
        }
        if (flip_log) {
            flip_log[log_idx++] = accept ? 1 : 0;
        }
    }

    for (size_t w = 0; w < f->n_words; ++w) {
        f->bits[w] ^= f->flip_mask[w];
    }
}

void z2_packed_sweep(Z2PackedField *f, uint64_t seed, uint64_t sweep, const uint64_t thresh[7]) {
    for (int mu = 0; mu < 4; ++mu) {
        for (int parity = 0; parity < 2; ++parity) {
            z2_packed_update_color(f, mu, parity, seed, sweep, thresh, NULL);
        }
    }
}

void z2_packed_update_color_biased(Z2PackedField *f, int mu, int parity, uint64_t seed,
                                   uint64_t sweep, const uint64_t *tab, size_t n_bins, int64_t *Q) {
    size_t vol = f->lat.vol;
    uint32_t color = (uint32_t)(mu * 2 + parity);
    memset(f->flip_mask, 0, f->n_words * sizeof(uint64_t));
    int64_t six_V = 6 * (int64_t)vol;

    for (size_t site = 0; site < vol; ++site) {
        if ((int)f->parity[site] != parity) continue;

        size_t link_idx = site * 4 + (size_t)mu;
        int u = z2_packed_get_bit(f, link_idx) ? -1 : 1;
        int stap = z2_packed_staple_sum(f, site, mu);
        int dS = 2 * u * stap;
        int k = (dS / 4) + 3;
        int64_t b = (*Q + six_V) / 2;
        if (b < 0) b = 0;
        if ((size_t)b >= n_bins) b = (int64_t)(n_bins - 1);
        uint64_t th = tab[(size_t)b * 7 + (size_t)k];
        uint64_t r = lattice_rng_word(seed, sweep, color, (uint64_t)site);
        bool accept = (th == UINT64_MAX) || (r < th);
        if (accept) {
            f->flip_mask[link_idx >> 6] |= (1ULL << (link_idx & 63));
            *Q -= (int64_t)dS;
        }
    }

    for (size_t w = 0; w < f->n_words; ++w) {
        f->bits[w] ^= f->flip_mask[w];
    }
}

void z2_packed_sweep_biased(Z2PackedField *f, uint64_t seed, uint64_t sweep,
                            const uint64_t *tab, size_t n_bins, int64_t *Q) {
    for (int mu = 0; mu < 4; ++mu) {
        for (int parity = 0; parity < 2; ++parity) {
            z2_packed_update_color_biased(f, mu, parity, seed, sweep, tab, n_bins, Q);
        }
    }
}
