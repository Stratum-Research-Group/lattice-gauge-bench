# Chi-4 Pre-Registration (DRAFT for confirmation)

Written 2026-12-18 ~18:30 SAST, **before** the production file `build/chi4_2.509_20_5.bin` has been analysed
(at the time of writing the run was ~47% complete). `configs/su2.json` is frozen and is not touched by this document.
Thresholds below were proposed by the assistant and need the owner's confirmation before the file is analysed.

## 1. Scope
- Methods ensemble only: beta = 2.509, `Lt=26`, `L=20`, `L_sub=5` (`N_sub=64`), 16,000 configurations, burn-in 400, stride 2, `n_or=4`, seed 25092026.
- This is not the gate06 geometry (`20x26^3`). At `L=20`, `L*sqrt(sigma) ~ 3.6` (small). **No physics claim and no number from this file may be quoted in the paper.** Its purpose is to prove the pipeline.

## 2. Observable
- `q(s,t) = 1 - (1/2) Re Tr W(x;1,t)`, closed rectangular Wilson loop, spatial width 1, temporal extent t, averaged over sites in subvolume s, the 3 spatial directions and all `Lt` start times t0 (periodic time; every t has exactly `Lt` start times). `q(s,0)=0`.
- Verified in `tests/test_chi4_gauge.c`: `q(s,1)` equals the space-time plaquette (diff 1.4e-8), `q(s,t)` for t=2..7 matches an independent link-by-link recomputation (diffs ~3e-8), and `q` is unchanged under a random gauge transformation (6e-8).

## 3. Analysis
- `analysis/chi4_analysis.py` (v5). Range `t = 1..T/2 = 13` only; `t=0` dropped; `t > T/2` is the mirror region and is not analysed.
- Error on chi4(t): jackknife over configurations, inflated by `sqrt(2 * tau_sq)`, with `tau_sq` = Madras-Sokal tau_int (c=6) of the squared deviations `(qbar - mean)^2`.
- The error calibration was reproduced independently on synthetic AR(1) chains with known tau. At n_conf = 16,000 the reported error is within 6% of the true scatter for tau from 1.5 to 100; at n = 300 with tau = 32.8 it falls to 0.62 of the true scatter, which is why the run-length gate in rule 1 exists. Harness: `chi4_errorbar_calibration.py`.

## 4. Decision rules (fixed before looking at the data)
1. **Window stability & run length:** errors are quotable only if:
   - the spread of tau across c = 6, 9, 12 is below 15% of tau at every analysed t, AND
   - `n_conf > 150 * tau_measured` (using `tau_measured` from the full series, with first-half vs second-half `tau` compared as a consistency check).
   Otherwise report "not converged" and quote no chi4 error.
2. **Excess over null:** the peak counts as a correlation-volume signal only if `chi4_max` exceeds the scrambled-subvolume floor (`--scramble`) by more than 3 sigma, where sigma is the spread of `(data - null)` across scramble seeds over 50 scramble seeds fixed in advance; the spread's own uncertainty is then about 10% (not quadrature, since the null is resampled from the same configurations). Otherwise report "no excess over the null".
3. **Peak location:** if the peak lands on the first analysed t (t=1) the maximum is at or below the resolution; report that and make no claim about the peak height as a correlation volume.
4. **xi_4:** quotable only if it comes from at least 3 k shells with positive slope and `xi_4 < L/2 = 10` lattice units. Otherwise report it as box-limited (a lower bound, not a length).
5. **No volume claim from one box.** A volume-independence statement requires both controls from the spec: (a) fixed `L_sub` at several `L` (chi4 flat in `N_sub`), (b) fixed `N_sub` with varying `L_sub`. Neither has been run; until both exist, nothing here is called heterogeneity.

## 5. Not yet done
- Volume controls (a) and (b).
- Independent reproduction of the error calibration.
- Any run at beta = 2.600 or at another geometry.
