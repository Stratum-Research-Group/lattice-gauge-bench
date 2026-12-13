#ifndef Z2_PACKED_H
#define Z2_PACKED_H

#include "../lattice/geom.h"
#include <stdint.h>
#include <stdbool.h>

typedef enum {
    Z2_POPCNT_SCALAR = 0,
    Z2_POPCNT_AVX512 = 1
} Z2PopcntMode;

typedef struct {
    Lattice4D lat;
    uint64_t *bits;      /* 1 bit per link: 0 => +1, 1 => -1; length n_words */
    uint64_t *flip_mask; /* scratch flip mask per color update; length n_words */
    uint64_t *p_bits;    /* hoisted scratch for plaquette XORs; length p_words */
    uint32_t *nbr;       /* precomputed 8 neighbors per site (+0..+3, -0..-3) */
    uint8_t  *parity;    /* precomputed site parity (0 or 1) */
    size_t n_words;      /* (4 * lat.vol + 63) / 64 */
    size_t p_words;      /* (6 * lat.vol + 63) / 64 */
    Z2PopcntMode popcnt_mode;
} Z2PackedField;

bool z2_packed_has_avx512_vpopcntdq(void);
bool z2_packed_init(Z2PackedField *f, int Lt, int Lx, int Ly, int Lz, int init_val, bool force_scalar);
void z2_packed_free(Z2PackedField *f);

static inline uint64_t z2_packed_get_bit(const Z2PackedField *f, size_t link_idx) {
    return (f->bits[link_idx >> 6] >> (link_idx & 63)) & 1ULL;
}

int64_t z2_packed_total_plaquette_sum(const Z2PackedField *f);
double z2_packed_mean_plaquette(const Z2PackedField *f);

void z2_packed_update_color(Z2PackedField *f, int mu, int parity, uint64_t seed,
                            uint64_t sweep, const uint64_t thresh[7], uint8_t *flip_log);

void z2_packed_update_color_biased(Z2PackedField *f, int mu, int parity, uint64_t seed,
                                   uint64_t sweep, const uint64_t *tab, size_t n_bins, int64_t *Q);

void z2_packed_sweep(Z2PackedField *f, uint64_t seed, uint64_t sweep, const uint64_t thresh[7]);
void z2_packed_sweep_biased(Z2PackedField *f, uint64_t seed, uint64_t sweep,
                            const uint64_t *tab, size_t n_bins, int64_t *Q);

#endif /* Z2_PACKED_H */
