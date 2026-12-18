#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "../src/su2/su2_quat.h"

/* 3D SU(2) convention:
 *   S = beta * sum_p (1 - 1/2 Re Tr U_p),  beta = 4 / (a * g3^2)
 *   => sqrt(sigma) / g3^2 = (beta / 4) * (a * sqrt(sigma))
 * Target at beta = 6.0 (Teper 1998, PRD 59, 014512): sqrt(sigma)/g3^2 = 0.3353(18)
 */
int main(void) {
    const int L_box[3] = {16, 16, 16}; /* Lt=16, Lx=16, Ly=16 */
    const double beta = 6.0;
    const int n_burn = 400;
    const int n_meas = 1000;

    SU2Field32 f;
    if (!su2_field32_init_nd(&f, L_box, 3, false, 6001)) {
        fprintf(stderr, "Failed to init D=3 16x16x16\n");
        return 1;
    }

    for (int sw = 0; sw < n_burn; ++sw) {
        su2_field32_sweep(&f, beta, 4, 6002, (uint64_t)sw);
    }

    double sum_p = 0.0, sum_p2 = 0.0;
    for (int m = 0; m < n_meas; ++m) {
        su2_field32_sweep(&f, beta, 4, 6002, (uint64_t)(n_burn + m));
        double p = su2_field32_mean_plaquette(&f);
        sum_p += p;
        sum_p2 += p * p;
    }
    double mean_p = sum_p / (double)n_meas;
    double var_p = (sum_p2 / (double)n_meas) - mean_p * mean_p;
    if (var_p < 0.0) var_p = 0.0;
    double se_p = sqrt(var_p / (double)n_meas);

    printf("D=3 16^3 beta=6.0: plaq=%.6f +/- %.6f (ag3^2=%.4f)\n",
           mean_p, se_p, 4.0 / beta);
    su2_field32_free(&f);
    return 0;
}
