#ifndef LATTICE_RNG_H
#define LATTICE_RNG_H

#include <stdint.h>

/* Deterministic SplitMix64 keyed by (seed, sweep, color, link_idx)
 * Guarantees bit-identical random words across scalar, packed-scalar, and AVX-512 backends. */
static inline uint64_t splitmix64_hash(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline uint64_t lattice_rng_word(uint64_t seed, uint64_t sweep, uint32_t color, uint64_t link_idx) {
    uint64_t h = splitmix64_hash(seed ^ (sweep * 0x9e3779b97f4a7c15ULL));
    h = splitmix64_hash(h ^ ((uint64_t)color * 0xbf58476d1ce4e5b9ULL));
    return splitmix64_hash(h ^ link_idx);
}

#endif /* LATTICE_RNG_H */
