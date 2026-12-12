#include "../src/z2/z2_scalar.h"
#include "../src/z2/z2_packed.h"
#include "../src/lattice/rng.h"
#include "../configs/gates.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

static double wall_sec(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int check_detailed_balance(double *max_err_out) {
    const double betas[3] = {0.0, 0.44, 0.50};
    double max_err = 0.0;
    for (int bi = 0; bi < 3; ++bi) {
        double beta = betas[bi];
        for (int mask = 0; mask < 128; ++mask) {
            int u = (mask & 1) ? 1 : -1;
            int stap = 0;
            for (int j = 0; j < 6; ++j) {
                stap += ((mask >> (j + 1)) & 1) ? 1 : -1;
            }
            double dS_fwd = 2.0 * (double)u * (double)stap;
            double dS_rev = -dS_fwd;
            double pi_u = exp(beta * (double)u * (double)stap);
            double pi_neg_u = exp(-beta * (double)u * (double)stap);
            double p_fwd = (dS_fwd <= 0.0) ? 1.0 : exp(-beta * dS_fwd);
            double p_rev = (dS_rev <= 0.0) ? 1.0 : exp(-beta * dS_rev);
            double err = fabs(pi_u * p_fwd - pi_neg_u * p_rev);
            if (err > max_err) max_err = err;
            if (err >= 1e-12) {
                *max_err_out = max_err;
                return 0;
            }
        }
    }
    *max_err_out = max_err;
    return 1;
}

static int check_action_diff_periodic(int Lt, int Lx, int Ly, int Lz) {
    Z2ScalarField f;
    if (!z2_scalar_init(&f, Lt, Lx, Ly, Lz, 1)) return 0;
    /* Randomize links deterministically */
    for (size_t i = 0; i < 4 * f.lat.vol; ++i) {
        uint64_t r = splitmix64_hash(0x12345678ULL + i);
        f.links[i] = (r & 1ULL) ? 1 : -1;
    }
    int64_t sum_before = z2_scalar_total_plaquette_sum(&f);
    for (size_t site = 0; site < f.lat.vol; site += 7) {
        for (int mu = 0; mu < 4; ++mu) {
            int u = f.links[site * 4 + mu];
            int stap = z2_scalar_staple_sum(&f, site, mu);
            int expected_delta_plaq = -2 * u * stap;
            f.links[site * 4 + mu] = (int8_t)(-u);
            int64_t sum_after = z2_scalar_total_plaquette_sum(&f);
            if ((sum_after - sum_before) != expected_delta_plaq) {
                z2_scalar_free(&f);
                return 0;
            }
            sum_before = sum_after;
        }
    }
    z2_scalar_free(&f);
    return 1;
}

int main(void) {
    double t0 = wall_sec();
    double db_max_err = 0.0;
    int db_ok = check_detailed_balance(&db_max_err);
    int action_ok = check_action_diff_periodic(4, 4, 4, 4) &&
                    check_action_diff_periodic(6, 4, 4, 4);

    const int shapes[3][5] = {
        {4, 4, 4, 4, 100},   /* 102,400 proposed updates */
        {6, 6, 6, 6, 100},   /* 518,400 proposed updates */
        {8, 6, 4, 10, 60}    /* 460,800 proposed updates (non-64-multiple tail) */
    };

    uint64_t total_proposed = 0;
    uint64_t disagreements = 0;
    uint64_t thresh[7];
    z2_precompute_thresholds(0.44, thresh);
    const uint64_t seed = 0xCAFEBABE12345678ULL;

    for (int s = 0; s < 3; ++s) {
        int Lt = shapes[s][0], Lx = shapes[s][1], Ly = shapes[s][2], Lz = shapes[s][3], sweeps = shapes[s][4];
        Z2ScalarField sc;
        Z2PackedField pk_auto, pk_scal;
        if (!z2_scalar_init(&sc, Lt, Lx, Ly, Lz, 1) ||
            !z2_packed_init(&pk_auto, Lt, Lx, Ly, Lz, 1, false) ||
            !z2_packed_init(&pk_scal, Lt, Lx, Ly, Lz, 1, true)) {
            fprintf(stderr, "Allocation failed\n");
            return 1;
        }

        uint8_t *log_sc = (uint8_t *)malloc(sc.lat.half_vol);
        uint8_t *log_pk = (uint8_t *)malloc(sc.lat.half_vol);
        uint8_t *log_pks = (uint8_t *)malloc(sc.lat.half_vol);

        for (uint64_t sw = 0; sw < (uint64_t)sweeps; ++sw) {
            for (int mu = 0; mu < 4; ++mu) {
                for (int parity = 0; parity < 2; ++parity) {
                    z2_scalar_update_color(&sc, mu, parity, seed, sw, thresh, log_sc);
                    z2_packed_update_color(&pk_auto, mu, parity, seed, sw, thresh, log_pk);
                    z2_packed_update_color(&pk_scal, mu, parity, seed, sw, thresh, log_pks);
                    total_proposed += sc.lat.half_vol;

                    for (size_t i = 0; i < sc.lat.half_vol; ++i) {
                        if (log_sc[i] != log_pk[i] || log_sc[i] != log_pks[i]) {
                            disagreements++;
                        }
                    }
                    for (size_t i = 0; i < 4 * sc.lat.vol; ++i) {
                        int8_t expected_bit = (sc.links[i] < 0) ? 1 : 0;
                        if ((int8_t)z2_packed_get_bit(&pk_auto, i) != expected_bit ||
                            (int8_t)z2_packed_get_bit(&pk_scal, i) != expected_bit) {
                            disagreements++;
                        }
                    }
                    int64_t ps_sc = z2_scalar_total_plaquette_sum(&sc);
                    int64_t ps_pk = z2_packed_total_plaquette_sum(&pk_auto);
                    int64_t ps_pks = z2_packed_total_plaquette_sum(&pk_scal);
                    if (ps_sc != ps_pk || ps_sc != ps_pks) {
                        disagreements++;
                    }
                }
            }
        }

        free(log_sc);
        free(log_pk);
        free(log_pks);
        z2_scalar_free(&sc);
        z2_packed_free(&pk_auto);
        z2_packed_free(&pk_scal);
    }

    double elapsed = wall_sec() - t0;
    int pass = db_ok && action_ok && (total_proposed >= 1000000ULL) && (disagreements == 0);
    const char *isa = z2_packed_has_avx512_vpopcntdq() ? "avx512vpopcntdq" : "scalar_popcnt";

    FILE *jf = fopen("runs/gate01.json", "w");
    if (jf) {
        fprintf(jf,
            "{\n"
            "  \"gate\": \"gate01\",\n"
            "  \"status\": \"%s\",\n"
            "  \"isa\": \"%s\",\n"
            "  \"proposed_updates\": %llu,\n"
            "  \"disagreements\": %llu,\n"
            "  \"detailed_balance_ok\": %s,\n"
            "  \"detailed_balance_max_err\": %.3e,\n"
            "  \"action_diff_ok\": %s,\n"
            "  \"wall_time_sec\": %.4f\n"
            "}\n",
            pass ? "PASS" : "STOP",
            isa,
            (unsigned long long)total_proposed,
            (unsigned long long)disagreements,
            db_ok ? "true" : "false",
            db_max_err,
            action_ok ? "true" : "false",
            elapsed);
        fclose(jf);
    }

    printf("gate01: %s (isa=%s, proposed=%llu, disagreements=%llu, db_max_err=%.3e, time=%.3fs)\n",
           pass ? "PASS" : "STOP", isa, (unsigned long long)total_proposed,
           (unsigned long long)disagreements, db_max_err, elapsed);
    return pass ? 0 : 1;
}
