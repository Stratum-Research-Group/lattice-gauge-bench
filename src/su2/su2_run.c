#include "su2_measure.h"
#include "su2_provenance.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

/* Binary measurement format (SU2M v1):
 * Header:
 *   char magic[8] = "SU2MV002";
 *   int32_t Lt, L, n_meas, meas_stride, burn_in, n_or;
 *   int32_t smear_steps[3];
 *   double beta, alpha_ape;
 * Per measurement k = 0..n_meas-1:
 *   double plaquette;
 *   double poly_unsmeared_mean;
 *   double sweep_ms;
 *   double meas_ms;
 *   double a1_ops[15 * Lt];
 *   double e1_ops[9 * Lt];
 *   double e2_ops[9 * Lt];
 *   double poly_odd[9 * Lt];
 */

int main(int argc, char **argv) {
    if (argc < 13) {
        fprintf(stderr,
                "Usage: %s <Lt> <L> <beta> <n_or> <burn_in> <n_meas> <meas_stride> "
                "<s0> <s1> <s2> <alpha_ape> <seed> <out.bin>\n",
                argv[0]);
        return 1;
    }

    int Lt = atoi(argv[1]);
    int L = atoi(argv[2]);
    double beta = atof(argv[3]);
    int n_or = atoi(argv[4]);
    int burn_in = atoi(argv[5]);
    int n_meas = atoi(argv[6]);
    int stride = atoi(argv[7]);
    int smear_steps[SU2_MAX_SMEAR_LEVELS] = {atoi(argv[8]), atoi(argv[9]), atoi(argv[10]), 0};
    double alpha_ape = atof(argv[11]);
    uint64_t seed = strtoull(argv[12], NULL, 0);
    const char *out_path = (argc >= 14) ? argv[13] : "su2_meas.bin";
    bool spatial_screening = (argc >= 15 && strcmp(argv[14], "--spatial-screening") == 0);
    int slice_dim = spatial_screening ? L : Lt;

    if (smear_steps[0] < 1 || smear_steps[1] <= smear_steps[0] || smear_steps[2] <= smear_steps[1]) {
        fprintf(stderr, "smear_steps must satisfy 1 <= s0 < s1 < s2 (4th level step is derived internally)\n");
        return 1;
    }

    SU2Field32 f;
    if (!su2_field32_init(&f, Lt, L, L, L, false, seed)) {
        fprintf(stderr, "Failed to init SU2Field32 %dx%d^3\n", Lt, L);
        return 1;
    }

    SU2SmearWorkspace ws;
    if (!su2_smear_workspace_init(&ws, Lt, L, L, L)) {
        fprintf(stderr, "Failed to init SU2SmearWorkspace\n");
        su2_field32_free(&f);
        return 1;
    }

    SU2SliceOps ops;
    if (!su2_slice_ops_init(&ops, slice_dim)) {
        fprintf(stderr, "Failed to init SU2SliceOps\n");
        su2_smear_workspace_free(&ws);
        su2_field32_free(&f);
        return 1;
    }

    FILE *fp = fopen(out_path, "wb");
    if (!fp) {
        fprintf(stderr, "Cannot open %s\n", out_path);
        su2_slice_ops_free(&ops);
        su2_smear_workspace_free(&ws);
        su2_field32_free(&f);
        return 1;
    }

    const char magic[8] = {'S', 'U', '2', 'M', 'V', '0', '0', '2'};
    int32_t hdr_i[14] = {
        4, Lt, L, L, L,
        n_meas, stride, burn_in, n_or,
        smear_steps[0], smear_steps[1], smear_steps[2],
        SU2_MAX_SMEAR_LEVELS * SU2_N_A1_SHAPES_PER_LEVEL,
        SU2_MAX_SMEAR_LEVELS * SU2_N_E_SHAPES_PER_LEVEL
    };
    double hdr_d[2] = {beta, alpha_ape};
    if (fwrite(magic, 1, 8, fp) != 8 ||
        fwrite(hdr_i, sizeof(int32_t), 14, fp) != 14 ||
        fwrite(hdr_d, sizeof(double), 2, fp) != 2) {
        fprintf(stderr, "Failed writing header\n");
        fclose(fp);
        return 1;
    }

    SU2Provenance prov;
    su2_init_provenance(&prov);
    double t_run0 = omp_get_wtime();
    double t_last_meta = t_run0;
    if (!su2_write_chunk_meta_atomic(&prov, "SU2MV002", out_path, "running", 0, n_meas,
                                     0.0, argc, argv, Lt, L, beta, stride, burn_in, n_or, seed)) {
        fprintf(stderr, "Warning: failed writing initial %s.meta sidecar\n", out_path);
    }

    uint64_t sw_idx = 0;
    double t_burn0 = omp_get_wtime();
    for (int b = 0; b < burn_in; ++b) {
        su2_field32_sweep(&f, beta, n_or, seed, sw_idx++);
    }
    double t_burn1 = omp_get_wtime();
    printf("[su2_run] %dx%d^3 beta=%.4f: burn-in %d sweeps done in %.2fs\n",
           Lt, L, beta, burn_in, t_burn1 - t_burn0);
    fflush(stdout);

    for (int m = 0; m < n_meas; ++m) {
        double ts0 = omp_get_wtime();
        for (int k = 0; k < stride; ++k) {
            su2_field32_sweep(&f, beta, n_or, seed, sw_idx++);
        }
        double ts1 = omp_get_wtime();

        double plaq = su2_field32_mean_plaquette(&f);
        double poly_mean = su2_field32_spatial_polyakov_mean(&f, NULL);
        if (spatial_screening) {
            su2_measure_spatial_screening_ops(&f, alpha_ape, &ops);
        } else {
            su2_measure_smeared_ops(&f, &ws, smear_steps, alpha_ape, &ops);
        }
        double ts2 = omp_get_wtime();

        double meta[4] = {
            plaq,
            poly_mean,
            (ts1 - ts0) * 1000.0 / (double)stride,
            (ts2 - ts1) * 1000.0
        };

        const int n_a1 = SU2_MAX_SMEAR_LEVELS * SU2_N_A1_SHAPES_PER_LEVEL;
        const int n_e = SU2_MAX_SMEAR_LEVELS * SU2_N_E_SHAPES_PER_LEVEL;
        const int n_podd = SU2_MAX_SMEAR_LEVELS * 3;
        if (fwrite(meta, sizeof(double), 4, fp) != 4 ||
            fwrite(ops.a1_ops, sizeof(double), (size_t)(n_a1 * slice_dim), fp) != (size_t)(n_a1 * slice_dim) ||
            fwrite(ops.e1_ops, sizeof(double), (size_t)(n_e * slice_dim), fp) != (size_t)(n_e * slice_dim) ||
            fwrite(ops.e2_ops, sizeof(double), (size_t)(n_e * slice_dim), fp) != (size_t)(n_e * slice_dim) ||
            fwrite(ops.poly_odd, sizeof(double), (size_t)(n_podd * slice_dim), fp) != (size_t)(n_podd * slice_dim)) {
            fprintf(stderr, "Failed writing record %d\n", m);
            fclose(fp);
            return 1;
        }
        fflush(fp);
        double t_now = omp_get_wtime();
        if ((t_now - t_last_meta) >= 30.0 || (m + 1) % 500 == 0 || m == n_meas - 1) {
            su2_write_chunk_meta_atomic(&prov, "SU2MV002", out_path, "running", m + 1, n_meas,
                                        t_now - t_run0, argc, argv, Lt, L, beta, stride, burn_in, n_or, seed);
            t_last_meta = t_now;
        }

        if ((m + 1) % 500 == 0 || m == n_meas - 1) {
            printf("[su2_run] %dx%d^3 meas %d/%d: plaq=%.7f sw=%.2fms meas=%.2fms\n",
                   Lt, L, m + 1, n_meas, plaq, meta[2], meta[3]);
            fflush(stdout);
        }
    }

    fclose(fp);
    if (!su2_write_chunk_meta_atomic(&prov, "SU2MV002", out_path, "completed", n_meas, n_meas,
                                     omp_get_wtime() - t_run0, argc, argv, Lt, L, beta, stride, burn_in, n_or, seed)) {
        fprintf(stderr, "Warning: failed updating final %s.meta sidecar\n", out_path);
    }
    su2_slice_ops_free(&ops);
    su2_smear_workspace_free(&ws);
    su2_field32_free(&f);
    return 0;
}
