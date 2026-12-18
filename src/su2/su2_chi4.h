#ifndef SU2_CHI4_H
#define SU2_CHI4_H

#include "su2_quat.h"

/* Subvolume-resolved local Wilson loop observable for chi-4.
 *
 *   q(s, t) = 1 - (1/Nc) Re Tr W(x; 1, t),   Nc = 2
 *
 * W(x; 1, t) is the closed rectangular loop with spatial width one (direction d in x,y,z)
 * and temporal extent t: temporal links up the x+d side, spatial link across the top,
 * temporal links down the x side, spatial link across the bottom. It is gauge invariant,
 * local in x, and at t = 1 equals the ordinary space-time plaquette. q(s, 0) = 0.
 *
 * Averaging is over (a) the sites of subvolume s, (b) the three spatial directions d,
 * (c) all start times t0 (time translation invariance). It is NOT averaged over s.
 *
 * Layout: out[s * Lt + t], s in raster order over the (L/Lsub)^3 subvolume grid
 * (s = (sx * ns + sy) * ns + sz, ns = L / Lsub). Requires D = 4, Lx = Ly = Lz = L,
 * Lsub dividing L. Returns false on a geometry error.
 */
bool su2_chi4_measure(const SU2Field32 *f, int Lsub, float *out);

#endif /* SU2_CHI4_H */
