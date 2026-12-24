#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>
#include "su2_chi4.h"
#include "su2_provenance.h"

/* CH41 Polyakov-loop writer (T=1). Usage:
 *   su2_poly_chi4_run <Lt> <L> <beta> <n_or> <burn_in> <n_config> <stride> <Lsub> <seed> <out.bin>
 */
int main(int argc, char **argv) {
    if (argc != 11) {
        fprintf(stderr, "Usage: %s <Lt> <L> <beta> <n_or> <burn_in> <n_config> <stride> <Lsub> <seed> <out.bin>\n", argv[0]);
        return 1;
    }
    int Lt = atoi(argv[1]), L = atoi(argv[2]);
    double beta = atof(argv[3]);
    int n_or = atoi(argv[4]), burn_in = atoi(argv[5]), n_config = atoi(argv[6]);
    int stride = atoi(argv[7]), Lsub = atoi(argv[8]);
    uint64_t seed = (uint64_t)strtoull(argv[9], NULL, 10);
    const char *out_path = argv[10];

    if (Lsub < 1 || L % Lsub != 0) {
        fprintf(stderr, "Lsub=%d must divide L=%d\n", Lsub, L);
        return 1;
    }
    int ns = L / Lsub;
    int nsub = ns * ns * ns;

    SU2Field32 f;
    if (!su2_field32_init(&f, Lt, L, L, L, false, seed)) return 1;
    float *q = (float *)malloc((size_t)nsub * sizeof(float));
    FILE *fp = fopen(out_path, "wb");
    if (!q || !fp) return 1;

    int32_t hdr_i[8] = {0x43483431, 1, 2, L, 1, Lsub, nsub, n_config};
    if (fwrite(hdr_i, sizeof(int32_t), 8, fp) != 8 || fwrite(&beta, sizeof(double), 1, fp) != 1) return 1;

    SU2Provenance prov;
    su2_init_provenance(&prov);
    double t_run0 = omp_get_wtime();
    double t_last_meta = t_run0;
    if (!su2_write_chunk_meta_atomic(&prov, "CH41v1", out_path, "running", 0, n_config,
                                     0.0, argc, argv, Lt, L, beta, stride, burn_in, n_or, seed)) {
        fprintf(stderr, "Warning: failed writing initial %s.meta sidecar\n", out_path);
    }

    uint64_t sw = 0;
    for (int b = 0; b < burn_in; ++b) su2_field32_sweep(&f, beta, n_or, seed, sw++);
    printf("[su2_poly_chi4_run] %dx%d^3 beta=%.4f Lsub=%d Nsub=%d: burn-in %d done\n", Lt, L, beta, Lsub, nsub, burn_in);
    fflush(stdout);

    for (int m = 0; m < n_config; ++m) {
        for (int k = 0; k < stride; ++k) su2_field32_sweep(&f, beta, n_or, seed, sw++);
        if (!su2_poly_chi4_measure(&f, Lsub, q)) return 1;
        int32_t traj = (int32_t)sw;
        if (fwrite(&traj, sizeof(int32_t), 1, fp) != 1 ||
            fwrite(q, sizeof(float), (size_t)nsub, fp) != (size_t)nsub) return 1;
        fflush(fp);
        double t_now = omp_get_wtime();
        if ((t_now - t_last_meta) >= 30.0 || (m + 1) % 500 == 0 || m == n_config - 1) {
            su2_write_chunk_meta_atomic(&prov, "CH41v1", out_path, "running", m + 1, n_config,
                                        t_now - t_run0, argc, argv, Lt, L, beta, stride, burn_in, n_or, seed);
            t_last_meta = t_now;
        }
    }
    fclose(fp);
    if (!su2_write_chunk_meta_atomic(&prov, "CH41v1", out_path, "completed", n_config, n_config,
                                     omp_get_wtime() - t_run0, argc, argv, Lt, L, beta, stride, burn_in, n_or, seed)) {
        fprintf(stderr, "Warning: failed updating final %s.meta sidecar\n", out_path);
    }
    free(q);
    su2_field32_free(&f);
    return 0;
}
