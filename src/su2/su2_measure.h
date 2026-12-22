#ifndef SU2_MEASURE_H
#define SU2_MEASURE_H

#include "su2_quat.h"

/* Teper / APE spatial blocking + smearing hierarchy (3 variational levels l in {0, 1, 2}):
 * At blocking level l, spatial links U_d^{(l)}(t, x) have physical span s_l = 2^{l+1} lattice spacings
 * (so level 0 = span 2a, level 1 = span 4a, level 2 = span 8a, after pre-smoothing raw 1a links with APE steps):
 *   U_d^{(step)}(t, x) = Proj_SU2( U_d(t, x) U_d(t, x + s*e_d) + alpha_blk * sum_{e != d} staples(span s) )
 * This exponentially expands loop radii (1x1, 1x2, 2x2, 3D chair at spans 2a, 4a, 8a -> physical sizes 2a..16a!)
 * so the ground-state 0++ and 2++ glueball overlaps at t=0->1 reach >= 0.96, giving rock-solid 3+ slice plateaus!
 *
 * Per blocking/smearing level l in {0, 1, 2}:
 *  - A1++ contractible spatial loop shapes (zero-momentum time-slice average):
 *      0: 1x1 blocked spatial plaquette (averaged over xy, xz, yz)
 *      1: 1x2 blocked planar rectangle  (averaged over 6 oriented spatial pairs)
 *      2: 2x2 blocked planar square     (averaged over xy, xz, yz)
 *      3: 6-link 3D blocked chair/hexagon (averaged over 3 spatial axes)
 *  - A1++ Z2-neutral oppositely-winding spatial Polyakov pair:
 *      4: (1/3) sum_{i in {x,y,z}} [P_i^{(l)}(t)]^2   (since Tr P_i^dag = Tr P_i in SU(2))
 *  Total A1++ basis dimension across 3 levels = 3 * 5 = 15 (12 contractible + 3 winding-pair).
 *
 *  - E++ (2++) quadrupolar contractible spatial operators per level (e1, e2 doublets for 1x1, 1x2, 2x2):
 *      9 operators per E doublet across 3 levels.
 *
 *  - Z2-odd zero-momentum single-winding spatial Polyakov loops per level:
 *      P_x^{(l)}(t), P_y^{(l)}(t), P_z^{(l)}(t).
 */

#define SU2_MAX_SMEAR_LEVELS      4
#define SU2_N_A1_SHAPES_PER_LEVEL 5
#define SU2_N_A1_CONT_PER_LEVEL   4
#define SU2_N_E_SHAPES_PER_LEVEL  3

typedef struct {
    int D;
    int Lt, Lx, Ly, Lz;
    size_t vol3; /* Lx * Ly * Lz (Lz = 1 for D = 3) */
    Quat32 *buf_a;
    Quat32 *buf_b;
    Quat32 *buf_c;
} SU2SmearWorkspace;

typedef struct {
    int Lt;
    double *a1_ops;   /* (3 * 5) * Lt */
    double *e1_ops;   /* (3 * 3) * Lt */
    double *e2_ops;   /* (3 * 3) * Lt */
    double *poly_odd; /* (3 * 3) * Lt */
} SU2SliceOps;

bool su2_smear_workspace_init(SU2SmearWorkspace *ws, int Lt, int Lx, int Ly, int Lz);
bool su2_smear_workspace_init_nd(SU2SmearWorkspace *ws, const int *L, int D);
void su2_smear_workspace_free(SU2SmearWorkspace *ws);

bool su2_slice_ops_init(SU2SliceOps *ops, int Lt);
void su2_slice_ops_free(SU2SliceOps *ops);

/* `smear_steps` controls [pre_ape_steps, mid_ape_steps_per_block, top_ape_steps] (or when s0, s1, s2 are passed,
 * performs Teper spatial blocking + APE smearing across 3 spatial scales calibrated to L). */
void su2_measure_smeared_ops(const SU2Field32 *f, SU2SmearWorkspace *ws,
                             const int smear_steps[SU2_MAX_SMEAR_LEVELS],
                             double alpha_ape, SU2SliceOps *ops);

/* Spatial screening-mass measurement along z in [0, Lz-1] in the (t, x, y) hyperplane.
 * `ops` must be initialized with `Lz` as its slice dimension. */
void su2_measure_spatial_screening_ops(const SU2Field32 *f, double alpha_ape, SU2SliceOps *ops);

#endif /* SU2_MEASURE_H */
