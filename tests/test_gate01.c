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

static int check_detailed_balance(double *thresh_max_err_out, double *emp_max_z_out, double emp_probs_out[3][7]) {
    const double betas[3] = {GATE01_DB_BETA0, GATE01_DB_BETA1, GATE01_DB_BETA2};
    double max_err = 0.0;
    double max_z = 0.0;
    int ok = 1;

    for (int bi = 0; bi < 3; ++bi) {
        double beta = betas[bi];
        uint64_t thresh[7];
        z2_precompute_thresholds(beta, thresh);

        /* (a) Threshold-table assertion */
        for (int k = 0; k < 7; ++k) {
            int dS = (k - 3) * 4;
            if (k <= 3) {
                if (thresh[k] != UINT64_MAX) ok = 0;
            } else {
                double target = exp(-beta * (double)dS);
                double actual = (double)thresh[k] / 18446744073709551616.0;
                double err = fabs(actual - target);
                if (err > max_err) max_err = err;
                if (err > GATE01_DB_TOL) ok = 0;
            }
        }

        /* (b) All 128 masks of (u, 6 staples) */
        for (int mask = 0; mask < 128; ++mask) {
            int u = (mask & 1) ? 1 : -1;
            int stap = 0;
            for (int j = 0; j < 6; ++j) stap += ((mask >> (j + 1)) & 1) ? 1 : -1;
            int dS = 2 * u * stap;
            int k = dS / 4 + 3;
            if (k <= 3) {
                if (thresh[k] != UINT64_MAX) ok = 0;
            } else {
                double target = exp(-beta * (double)dS);
                double actual = (double)thresh[k] / 18446744073709551616.0;
                if (fabs(actual - target) > GATE01_DB_TOL) ok = 0;
            }
        }

        /* (c) Empirical leg: 200,000 sweeps on fixed 4^4 configuration */
        Z2ScalarField f;
        if (!z2_scalar_init(&f, 4, 4, 4, 4, 1)) return 0;
        uint64_t trials[7] = {0}, accepts[7] = {0};
        uint8_t *log = (uint8_t *)malloc(f.lat.half_vol);
        for (uint64_t sw = 0; sw < 200000ULL; ++sw) {
            /* F9: vary configuration with sweep index so all 7 k-buckets are populated */
            for (size_t i = 0; i < 4 * f.lat.vol; ++i) {
                f.links[i] = (splitmix64_hash(0x9999ULL + sw * 1024ULL + i) & 1ULL) ? 1 : -1;
            }
            /* Tally expected bucket before update */
            size_t idx = 0;
            int buckets[128];
            for (size_t site = 0; site < f.lat.vol; ++site) {
                int c[4];
                lattice4d_coords(&f.lat, site, c);
                if (lattice4d_parity(c) != 0) continue;
                int u = f.links[site * 4];
                int stap = z2_scalar_staple_sum(&f, site, 0);
                buckets[idx++] = (2 * u * stap) / 4 + 3;
            }
            z2_scalar_update_color(&f, 0, 0, 0xBEEFULL, sw, thresh, log);
            for (size_t i = 0; i < f.lat.half_vol; ++i) {
                int k = buckets[i];
                trials[k]++;
                if (log[i]) accepts[k]++;
            }
        }
        free(log);
        z2_scalar_free(&f);

        for (int k = 0; k < 7; ++k) {
            if (trials[k] == 0) { ok = 0; continue; }
            double p = (k <= 3) ? 1.0 : exp(-beta * (double)((k - 3) * 4));
            double phat = (double)accepts[k] / (double)trials[k];
            emp_probs_out[bi][k] = phat;
            if (p >= 1.0) {
                if (accepts[k] != trials[k]) ok = 0;
            } else if (p <= 0.0) {
                if (accepts[k] != 0) ok = 0;
            } else {
                double z = fabs(phat - p) / sqrt(p * (1.0 - p) / (double)trials[k]);
                if (z > max_z) max_z = z;
                if (z >= GATE01_EMP_MAX_Z) ok = 0;
            }
        }
    }

    *thresh_max_err_out = max_err;
    *emp_max_z_out = max_z;
    return ok;
}

static int check_action_diff_periodic(int Lt, int Lx, int Ly, int Lz) {
    Z2ScalarField f;
    if (!z2_scalar_init(&f, Lt, Lx, Ly, Lz, 1)) return 0;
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

int main(int argc, char **argv) {
    const char *out_json = (argc > 1) ? argv[1] : "build/gate01.json";
    double t0 = wall_sec();
    double db_thresh_err = 0.0, db_emp_z = 0.0;
    double emp_probs[3][7] = {{0}};
    int db_ok = check_detailed_balance(&db_thresh_err, &db_emp_z, emp_probs);
    int action_ok = check_action_diff_periodic(4, 4, 4, 4) &&
                    check_action_diff_periodic(6, 4, 4, 4);

    const int shapes[3][5] = {
        {4, 4, 4, 4, 100},   /* 102,400 proposed updates */
        {6, 6, 6, 6, 100},   /* 518,400 proposed updates; 7776 plaq => 32-bit tail */
        {8, 6, 4, 10, 60}    /* 460,800 proposed updates */
    };

    uint64_t total_proposed = 0;
    uint64_t disagreements = 0;
    int has_plaq_tail = 0;
    int has_link_tail = 0;
    int padding_zero_ok = 1;
    size_t shape_n_words[3] = {0}, shape_links_mod64[3] = {0}, shape_plaq_mod64[3] = {0};
    Z2PopcntMode observed_mode = Z2_POPCNT_SCALAR;

    uint64_t thresh[7];
    z2_precompute_thresholds(0.44, thresh);
    const uint64_t seed = 0xCAFEBABE12345678ULL;

    for (int s = 0; s < 3 && s < GATE01_MIN_SHAPES; ++s) {
        int Lt = shapes[s][0], Lx = shapes[s][1], Ly = shapes[s][2], Lz = shapes[s][3], sweeps = shapes[s][4];
        Z2ScalarField sc;
        Z2PackedField pk_auto, pk_scal;
        if (!z2_scalar_init(&sc, Lt, Lx, Ly, Lz, 1) ||
            !z2_packed_init(&pk_auto, Lt, Lx, Ly, Lz, 1, false) ||
            !z2_packed_init(&pk_scal, Lt, Lx, Ly, Lz, 1, true)) {
            return 1;
        }
        observed_mode = pk_auto.popcnt_mode;
        size_t n_links = 4 * sc.lat.vol;
        size_t n_plaq = 6 * sc.lat.vol;
        shape_n_words[s] = pk_auto.n_words;
        shape_links_mod64[s] = n_links % 64;
        shape_plaq_mod64[s] = n_plaq % 64;
        if ((n_links % 64) != 0) has_link_tail = 1;
        if ((n_plaq % 64) != 0) has_plaq_tail = 1;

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
                        if (log_sc[i] != log_pk[i] || log_sc[i] != log_pks[i]) disagreements++;
                    }
                    for (size_t i = 0; i < n_links; ++i) {
                        int8_t expected_bit = (sc.links[i] < 0) ? 1 : 0;
                        if ((int8_t)z2_packed_get_bit(&pk_auto, i) != expected_bit ||
                            (int8_t)z2_packed_get_bit(&pk_scal, i) != expected_bit) {
                            disagreements++;
                        }
                    }
                    /* F2: assert padding bits above 4*vol are zero */
                    for (size_t b = n_links; b < pk_auto.n_words * 64; ++b) {
                        if (z2_packed_get_bit(&pk_auto, b) != 0) padding_zero_ok = 0;
                    }
                    int64_t ps_sc = z2_scalar_total_plaquette_sum(&sc);
                    int64_t ps_pk = z2_packed_total_plaquette_sum(&pk_auto);
                    int64_t ps_pks = z2_packed_total_plaquette_sum(&pk_scal);
                    if (ps_sc != ps_pk || ps_sc != ps_pks) disagreements++;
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
    int isa_exercised = (observed_mode == Z2_POPCNT_AVX512);
    int isa_ok = GATE01_REQUIRE_AVX512 ? isa_exercised : 1;
    int tail_ok = has_plaq_tail && !has_link_tail && padding_zero_ok;
    int non_isa_pass = db_ok && action_ok && tail_ok &&
                       (total_proposed >= GATE01_MIN_UPDATES) &&
                       (disagreements <= GATE01_MAX_DISAGREEMENTS);
    int pass = non_isa_pass && isa_ok;
    int isa_unavailable = !isa_exercised && GATE01_REQUIRE_AVX512 && non_isa_pass;
    const char *status_str = pass ? "PASS" : (isa_unavailable ? "ISA_UNAVAILABLE" : "STOP");
    const char *isa_str = isa_exercised ? "avx512vpopcntdq" : "scalar_popcnt";

    FILE *jf = fopen(out_json, "w");
    if (jf) {
        fprintf(jf,
            "{\n"
            "  \"gate\": \"gate01\",\n"
            "  \"status\": \"%s\",\n"
            "  \"isa_measurement\": \"%s\",\n"
            "  \"isa_exercised\": %s,\n"
            "  \"proposed_updates\": %llu,\n"
            "  \"disagreements\": %llu,\n"
            "  \"threshold_max_rel_err\": %.3e,\n"
            "  \"empirical_max_z\": %.4f,\n"
            "  \"empirical_accept_probs_b000\": [%.6f, %.6f, %.6f, %.6f, %.6f, %.6f, %.6f],\n"
            "  \"empirical_accept_probs_b044\": [%.6f, %.6f, %.6f, %.6f, %.6f, %.6f, %.6f],\n"
            "  \"empirical_accept_probs_b050\": [%.6f, %.6f, %.6f, %.6f, %.6f, %.6f, %.6f],\n"
            "  \"shape_n_words\": [%zu, %zu, %zu],\n"
            "  \"shape_n_links_mod64\": [%zu, %zu, %zu],\n"
            "  \"shape_n_plaq_mod64\": [%zu, %zu, %zu],\n"
            "  \"tail_check_ok\": %s,\n"
            "  \"action_diff_ok\": %s,\n"
            "  \"wall_time_sec\": %.4f\n"
            "}\n",
            status_str,
            isa_str,
            isa_exercised ? "true" : "false",
            (unsigned long long)total_proposed,
            (unsigned long long)disagreements,
            db_thresh_err,
            db_emp_z,
            emp_probs[0][0], emp_probs[0][1], emp_probs[0][2], emp_probs[0][3], emp_probs[0][4], emp_probs[0][5], emp_probs[0][6],
            emp_probs[1][0], emp_probs[1][1], emp_probs[1][2], emp_probs[1][3], emp_probs[1][4], emp_probs[1][5], emp_probs[1][6],
            emp_probs[2][0], emp_probs[2][1], emp_probs[2][2], emp_probs[2][3], emp_probs[2][4], emp_probs[2][5], emp_probs[2][6],
            shape_n_words[0], shape_n_words[1], shape_n_words[2],
            shape_links_mod64[0], shape_links_mod64[1], shape_links_mod64[2],
            shape_plaq_mod64[0], shape_plaq_mod64[1], shape_plaq_mod64[2],
            tail_ok ? "true" : "false",
            action_ok ? "true" : "false",
            elapsed);
        fclose(jf);
    }

    printf("gate01: %s (isa_measurement=%s, isa_exercised=%s, proposed=%llu, disagreements=%llu, thresh_err=%.3e, emp_z=%.3f, time=%.3fs)\n",
           status_str, isa_str, isa_exercised ? "true" : "false",
           (unsigned long long)total_proposed, (unsigned long long)disagreements,
           db_thresh_err, db_emp_z, elapsed);
    return pass ? 0 : (isa_unavailable ? 3 : 1);
}
