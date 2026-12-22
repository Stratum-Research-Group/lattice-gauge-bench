# Runs Index

| Date | Name | What it produced | Reproducible |
| :--- | :--- | :--- | :--- |
| `2026-12-22` | `nt4_poly_grid15.csv` ([manifest](nt4_poly_grid15.manifest.json)) | 15-point `xi_2nd/L` table (`beta` 2.290..2.300, `L` 16..32) | No (transcription from untracked `.bin` files; binary SHA unrecorded) |
| `2026-12-22` | `poly_fss_analysis.py` ([manifest](nt4_poly_fss_results.manifest.json)) | `nu = 0.572 +- 0.065` (`chi2/dof=1.24`), `beta_c = 2.2996 +- 0.0003` (`nu` fixed) | Yes, from `nt4_poly_grid15.csv` |
| `2026-12-20` | `lgbench-cfd4c342.py` ([record](2026-12-20-lgbench-nu-refit-32.json)) | nu=0.625, nu_err=0.032, chi2_per_dof=3.4 | No (External script SHA-256 and build/night_32.csv SHA-256 not recorded) |
| `2026-12-20` | `su2_poly_chi4_run` ([record](2026-12-20-su2_poly_chi4_run-nt6-245.json)) | chi_sub=4.7613, Sk1=2.6716, xi_2nd=4.511 | No (Binary SHA-256, config_chain, and output .bin SHA-256 not recorded) |
| `2026-12-20` | `su2_poly_chi4_run` ([record](2026-12-20-su2_poly_chi4_run-48-230.json)) | chi_sub=574.7343, Sk1=21.0831, xi_2nd=39.176 | No (Binary SHA-256, config_chain, and output .bin SHA-256 not recorded) |
| `2026-12-20` | `poly_binned_jackknife_reconstructed.py` ([record](2026-12-20-poly_binned_jackknife-32-xile05.json)) | nu_4pt=0.395, nu_4pt_err=0.076, chi2_per_dof=0.14 | No (Original inline script not saved (reconstructed)) |
| `2026-12-20` | `poly_local_slope_reconstructed.py` ([record](2026-12-20-poly_local_slope-32.json)) | nu_eff_250_240=0.211, nu_eff_240_235=0.427, nu_eff_235_232=0.425 | No (Original inline script not saved (reconstructed)) |
| `2026-12-20` | `su2_poly_chi4_run` ([record](2026-12-20-su2_poly_chi4_run-32-2310.json)) | chi_sub=9.2013, xi_2nd=4.312, xi_2nd_err=0.38 | No (Binary SHA-256, config_chain, and output .bin SHA-256 not recorded.) |
| `2026-12-20` | `su2_poly_chi4_run` ([record](2026-12-20-su2_poly_chi4_run-32-2305.json)) | chi_sub=135.0418, xi_2nd=20.473, xi_2nd_err=4.958 | No (Binary SHA-256, config_chain, and output .bin SHA-256 not recorded) |
| `2026-12-21` | `poly_bootstrap_reconstructed.py` ([record](2026-12-21-poly_bootstrap-2296-32.json)) | xi_2nd_over_L_boot=0.46, xi_2nd_over_L_boot_err=0.011 | No (Original inline script not saved (reconstructed)) |
| `2026-12-21` | `poly_binned_jackknife_reconstructed.py` ([record](2026-12-21-poly_rebin_4400-2296-32.json)) | chi_sub=118.9953, xi_2nd_over_L=0.484, xi_2nd_over_L_err=0.011 | No (Original inline script not saved (reconstructed)) |
| `2026-12-20` | `su2_poly_chi4_run` ([record](2026-12-20-su2_poly_chi4_run-pretrunc-scan.json)) | chi_sub_32_250=0.8434, chi_sub_32_240=1.2294, chi_sub_32_235=2.026 | No (Exact CLI invocations, timestamps, binary SHA-256, and .bin SHAs not preserved across context truncation.) |
| `2026-12-20` | `su2_poly_chi4_run` ([record](2026-12-20-su2_poly_chi4_run-231-dropped.json)) | xi_2nd_over_L_16=0.987, xi_2nd_over_L_24=0.212, xi_2nd_over_L_32=0.135 | No (Dropped from crossing fit: L=16 saturated at xi/L=0.987+-0.019 (non-monotonic in L)) |
| `2026-12-20` | `su2_poly_chi4_run` ([record](2026-12-20-su2_poly_chi4_run-229-230-batch1.json)) | xi_2nd_over_L_229_16=0.485, xi_2nd_over_L_230_16=0.699, xi_2nd_over_L_230_24_40k=0.716 | No (Initial 4k 2.30 L=24 (0.753+-0.042, N_indep=22.5) superseded by 40k (0.716+-0.013)) |
