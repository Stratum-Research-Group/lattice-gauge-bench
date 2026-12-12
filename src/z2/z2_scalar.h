#ifndef Z2_SCALAR_H
#define Z2_SCALAR_H

#include "../lattice/geom.h"
#include <stdint.h>
#include <stdbool.h>

typedef struct {
    Lattice4D lat;
    int8_t *links; /* length 4 * lat.vol, values +1 or -1, indexed as site * 4 + mu */
} Z2ScalarField;

bool z2_scalar_init(Z2ScalarField *f, int Lt, int Lx, int Ly, int Lz, int init_val);
void z2_scalar_free(Z2ScalarField *f);

int z2_scalar_staple_sum(const Z2ScalarField *f, size_t site, int mu);
int64_t z2_scalar_total_plaquette_sum(const Z2ScalarField *f);
double z2_scalar_mean_plaquette(const Z2ScalarField *f);

void z2_precompute_thresholds(double beta, uint64_t thresh[7]);

/* Updates all links in color = mu * 2 + parity.
 * If flip_log != NULL, records 0/1 flip decision per site in that color (length lat.half_vol). */
void z2_scalar_update_color(Z2ScalarField *f, int mu, int parity, uint64_t seed,
                            uint64_t sweep, const uint64_t thresh[7], uint8_t *flip_log);

void z2_scalar_sweep(Z2ScalarField *f, uint64_t seed, uint64_t sweep, const uint64_t thresh[7]);

#endif /* Z2_SCALAR_H */
