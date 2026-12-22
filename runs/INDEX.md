# Run & Analysis Index

| Date | Name | What it produced | Reproducible from repo? |
| --- | --- | --- | --- |
| 2026-12-21 | `EffectiveMassBound.lean` (`8d75252`, `090ca96`) | Verified Lean 4 proof (`Build completed successfully`, 0 `sorry`s) | Yes (`cd lean && lake build LatticeGauge.EffectiveMassBound`) |
| 2026-12-21 | `blocked_covariance_fit.py` (`2.509 L=22`, 16k) | `runs/blocked_covariance_2.509_Lt20_L22_a1pp.json` | No (`.bin` chunks in gitignored `build/`) |
| 2026-12-21 | `autocorrelation_tau_int.py` (`2.509 L=22`, 16k) | `runs/tau_int_2509_20x22.json` (`tau_int` `2.150..2.156`, `N_eff/N ~ 0.232`) | No (`.bin` chunks in gitignored `build/`) |
| 2026-12-21 | `single_state_test.py` (`2.509 L=22`, 16k) | `runs/single_state_2509.json` | No (`.bin` chunks in gitignored `build/`) |
| 2026-12-21..22 | `meas_v4_2509_20x22` (30 chunks, 15k) | `build/su2_gate06_runs/meas_v4_2509_20x22_c{0..29}_n500_s2.bin` | No (`.bin` files in gitignored `build/`; seed recorded) |
| 2026-12-21 | `single_state_test.py` (`meas_v4` partial, 2.5k) | `runs/single_state_v4_2509_partial.json` | No (`.bin` chunks in gitignored `build/`) |
| 2026-12-22 | Amdahl `30^4` benchmark (`OMP=1` vs `6`) | `build/amdahl_30x30_bench.log` (`3766.00s` vs `1459.84s`) | No (hardware/load-dependent, gitignored `build/`) |
| 2026-12-22 | `trace_2state_gls.py` (reconstructed from inline) | `meas_v2` 4-box `a1pp` & `torelon` 2-state GLS masses | No (`.bin` chunks in gitignored `build/`; script committed) |
| 2026-12-22 | `plaquette_chunk_stability.py` (reconstructed from inline) | `2.600` 26-chunk plaquette medians `0.717171` and `0.717182` | No (`.bin` chunks in gitignored `build/`; script committed) |
