#ifndef SU2_CHI4_H
#define SU2_CHI4_H

#include "su2_quat.h"

/* Subvolume-resolved local Wilson loop observable for chi-4.
 *
 *   q(s, t) = 1 - (1/Nc) Re Tr W(x; R, t),   Nc = 2
 *
 * W(x; R, t) is the closed rectangular loop with spatial width R (direction d in x,y,z)
 * and temporal extent t: R spatial links forward along d at t0, the temporal string up the
 * far side at x + R d, R spatial links back at t0 + t, and the temporal string down the
 * near side at x. R = 1 gives the thin loop used before this parameter existed; at t = 1
 * it is the ordinary space-time plaquette. q(s, 0) = 0.
 *
 * R is the operator's spatial size. A thin loop (R = 1) couples almost entirely to
 * short-distance fluctuations, so its connected correlator dies inside one lattice
 * spacing whatever the temporal extent. Raising R is what lets the operator see
 * anything larger.
 *
 * Averaging is over (a) the sites of subvolume s, (b) the three spatial directions d,
 * (c) all start times t0 (time translation invariance). It is NOT averaged over s.
 *
 * Layout: out[s * Lt + t], s in raster order over the (L/Lsub)^3 subvolume grid
 * (s = (sx * ns + sy) * ns + sz, ns = L / Lsub). Requires D = 4, Lx = Ly = Lz = L,
 * Lsub dividing L, and 1 <= R <= L. Returns false on a geometry error.
 */
bool su2_chi4_measure(const SU2Field32 *f, int Lsub, int R, float *out);
bool su2_poly_chi4_measure(const SU2Field32 *f, int Lsub, float *out);

#endif /* SU2_CHI4_H */
