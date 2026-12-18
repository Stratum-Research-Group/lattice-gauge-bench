#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "../src/su2/su2_quat.h"

/* Exact 2D SU(2) plaquette: I_2(beta) / I_1(beta) */
static double bessel_i_ratio_2_1(double x) {
    /* Power series I_n(x) = sum_{k>=0} (x/2)^(2k+n) / (k! (k+n)!) */
    double i1 = 0.0, i2 = 0.0;
    double half_x = 0.5 * x;
    double term1 = half_x;          /* k=0 for I_1 */
    double term2 = half_x * half_x / 2.0; /* k=0 for I_2 */
    for (int k = 0; k < 40; ++k) {
        i1 += term1;
        i2 += term2;
        double hx2 = half_x * half_x;
        term1 *= hx2 / ((double)(k + 1) * (double)(k + 2));
        term2 *= hx2 / ((double)(k + 1) * (double)(k + 3));
        if (term1 < 1e-16 && term2 < 1e-16) break;
    }
    return i2 / i1;
}

int main(void) {
    const double betas[3] = {1.0, 2.0, 4.0};
    const int vols[2][2] = {{16, 16}, {24, 24}};
    const int n_burn = 400;
    const int n_meas = 2000;
    int all_pass = 1;

    for (int bi = 0; bi < 3; ++bi) {
        double beta = betas[bi];
        double exact = bessel_i_ratio_2_1(beta);
        double means[2] = {0.0, 0.0};
        double ses[2] = {0.0, 0.0};

        for (int vi = 0; vi < 2; ++vi) {
            SU2Field32 f;
            if (!su2_field32_init_nd(&f, vols[vi], 2, false, (uint64_t)(2000 + bi * 10 + vi))) {
                fprintf(stderr, "Failed to init D=2 %dx%d\n", vols[vi][0], vols[vi][1]);
                return 1;
            }
            uint64_t seed = (uint64_t)(3000 + bi * 10 + vi);
            for (int sw = 0; sw < n_burn; ++sw) {
                su2_field32_sweep(&f, beta, 4, seed, (uint64_t)sw);
            }
            double sum = 0.0, sum2 = 0.0;
            for (int m = 0; m < n_meas; ++m) {
                su2_field32_sweep(&f, beta, 4, seed, (uint64_t)(n_burn + m));
                double p = su2_field32_mean_plaquette(&f);
                sum += p;
                sum2 += p * p;
            }
            means[vi] = sum / (double)n_meas;
            double var = (sum2 / (double)n_meas) - means[vi] * means[vi];
            if (var < 0.0) var = 0.0;
            ses[vi] = sqrt(var / (double)n_meas);
            su2_field32_free(&f);

            double z = fabs(means[vi] - exact) / (ses[vi] > 1e-12 ? ses[vi] : 1e-12);
            int ok = (z <= 3.0);
            if (!ok) all_pass = 0;
            printf("D=2 %dx%d beta=%.1f: plaq=%.6f +/- %.6f (exact=%.6f, z=%.2f) %s\n",
                   vols[vi][0], vols[vi][1], beta, means[vi], ses[vi], exact, z, ok ? "PASS" : "FAIL");
        }
        double vdiff = fabs(means[0] - means[1]);
        double vsig = sqrt(ses[0] * ses[0] + ses[1] * ses[1]);
        double vz = vdiff / (vsig > 1e-12 ? vsig : 1e-12);
        int vok = (vz <= 3.0);
        if (!vok) all_pass = 0;
        printf("D=2 beta=%.1f vol_agree: diff=%.6f (z=%.2f) %s\n", beta, vdiff, vz, vok ? "PASS" : "FAIL");
    }
    return all_pass ? 0 : 1;
}
