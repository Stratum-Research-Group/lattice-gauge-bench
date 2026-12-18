#ifndef LATTICE_GEOM_H
#define LATTICE_GEOM_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

typedef struct {
    int L[4];       /* (Lt, Lx, Ly, Lz) - must all be even and >= 2 */
    size_t vol;     /* Lt * Lx * Ly * Lz */
    size_t half_vol;/* vol / 2 (sites per parity) */
} Lattice4D;

static inline bool lattice4d_init(Lattice4D *lat, int Lt, int Lx, int Ly, int Lz) {
    int dims[4] = {Lt, Lx, Ly, Lz};
    for (int d = 0; d < 4; ++d) {
        if (dims[d] < 2 || (dims[d] & 1) != 0) return false;
        lat->L[d] = dims[d];
    }
    lat->vol = (size_t)Lt * (size_t)Lx * (size_t)Ly * (size_t)Lz;
    lat->half_vol = lat->vol / 2;
    lat->n_planes = 0;
    for (int d1 = 0; d1 < D; ++d1) {
        for (int d2 = d1 + 1; d2 < D; ++d2) {
            lat->planes[lat->n_planes][0] = d1;
            lat->planes[lat->n_planes][1] = d2;
            lat->n_planes++;
        }
    }
    return true;
}

static inline size_t lattice4d_site_idx(const Lattice4D *lat, int t, int x, int y, int z) {
    int pt = ((t % lat->L[0]) + lat->L[0]) % lat->L[0];
    int px = ((x % lat->L[1]) + lat->L[1]) % lat->L[1];
    int py = ((y % lat->L[2]) + lat->L[2]) % lat->L[2];
    int pz = ((z % lat->L[3]) + lat->L[3]) % lat->L[3];
    return (((size_t)pt * (size_t)lat->L[1] + (size_t)px) * (size_t)lat->L[2] + (size_t)py) * (size_t)lat->L[3] + (size_t)pz;
}

static inline void lattice4d_coords(const Lattice4D *lat, size_t idx, int c[4]) {
    c[3] = (int)(idx % (size_t)lat->L[3]); idx /= (size_t)lat->L[3];
    c[2] = (int)(idx % (size_t)lat->L[2]); idx /= (size_t)lat->L[2];
    c[1] = (int)(idx % (size_t)lat->L[1]); idx /= (size_t)lat->L[1];
    c[0] = (int)idx;
}

static inline int lattice4d_parity(const int c[4]) {
    return (c[0] + c[1] + c[2] + c[3]) & 1;
}

static inline size_t lattice4d_step(const Lattice4D *lat, size_t idx, int dir, int delta) {
    int c[4];
    lattice4d_coords(lat, idx, c);
    c[dir] = ((c[dir] + delta) % lat->L[dir] + lat->L[dir]) % lat->L[dir];
    return lattice4d_site_idx(lat, c[0], c[1], c[2], c[3]);
}

#define LGB_MAX_D 4
#define LGB_MAX_PLANES 6

typedef struct {
    int D;
    int L[LGB_MAX_D];
    size_t stride[LGB_MAX_D];
    size_t vol;
    size_t half_vol;
    int n_planes;
    int planes[LGB_MAX_PLANES][2];
} LatticeND;

static inline bool lattice_nd_init(LatticeND *lat, const int *L, int D) {
    if (D < 2 || D > LGB_MAX_D || !L) return false;
    lat->D = D;
    lat->vol = 1;
    for (int d = 0; d < D; ++d) {
        if (L[d] < 2 || (L[d] & 1) != 0) return false;
        lat->L[d] = L[d];
        lat->vol *= (size_t)L[d];
    }
    for (int d = D; d < LGB_MAX_D; ++d) {
        lat->L[d] = 1;
        lat->stride[d] = 1;
    }
    size_t s = 1;
    for (int d = D - 1; d >= 0; --d) {
        lat->stride[d] = s;
        s *= (size_t)lat->L[d];
    }
    lat->half_vol = lat->vol / 2;
    lat->n_planes = 0;
    for (int d1 = 0; d1 < D; ++d1) {
        for (int d2 = d1 + 1; d2 < D; ++d2) {
            lat->planes[lat->n_planes][0] = d1;
            lat->planes[lat->n_planes][1] = d2;
            lat->n_planes++;
        }
    }
    return true;
}

static inline size_t lattice_nd_site_idx(const LatticeND *lat, const int *c) {
    size_t idx = 0;
    for (int d = 0; d < lat->D; ++d) {
        int pc = ((c[d] % lat->L[d]) + lat->L[d]) % lat->L[d];
        idx += (size_t)pc * lat->stride[d];
    }
    return idx;
}

static inline void lattice_nd_coords(const LatticeND *lat, size_t idx, int *c) {
    for (int d = lat->D - 1; d >= 0; --d) {
        c[d] = (int)(idx % (size_t)lat->L[d]);
        idx /= (size_t)lat->L[d];
    }
}

static inline int lattice_nd_parity(const LatticeND *lat, const int *c) {
    int sum = 0;
    for (int d = 0; d < lat->D; ++d) sum += c[d];
    return sum & 1;
}

static inline size_t lattice_nd_step(const LatticeND *lat, size_t idx, int dir, int delta) {
    int c[LGB_MAX_D];
    lattice_nd_coords(lat, idx, c);
    c[dir] = ((c[dir] + delta) % lat->L[dir] + lat->L[dir]) % lat->L[dir];
    return lattice_nd_site_idx(lat, c);
}

#endif /* LATTICE_GEOM_H */
