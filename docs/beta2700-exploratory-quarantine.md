# Quarantine Note: Exploratory `β = 2.700` (`40^4`) CUDA Run

**Date:** 2026-12-24 (committed **before** the running `40^4` CUDA job `task-1450` completes)
**Run quarantined:** `build/su2_beta2700_cuda/meas_v2_2700_40x40_c0_n13000_s3.bin`
(`Lt = 40`, `L = 40`, `β = 2.700`, `n_or = 4`, `burn_in = 2000`, `n_meas = 13,000`, `stride = 3`,
`seed = 0x002700404001`, `backend = cuda`).

## Gate Ordering & Decision Rule
- `configs/su2.json` and `runs/su2_gate06.json` are **unchanged**; `gate06` remains in
  `status = 'STOP'` on its pre-registered criteria alone (`a_m0_rel_se_2.509_20x26^3` and
  `published_a_sqrt_sigma_match_2.600_30^4`).
- **Pre-registered `gate07` decision rule (independent of this run):** lifting the `gate06`
  `STOP` requires deciding strictly on `gate06`'s own criteria (and the documented finite-volume
  resolution of `2.600_30^4` at `92d7c14` / `0743b36`), **never** on the outcome of any `β = 2.700`
  ensemble.
- **Quarantine:** this exploratory `40^4` CUDA run **predates** any formal `gate07` decision,
  is **not** part of `gate07`, and **will not be cited as evidence for lifting the `gate06` `STOP`**.
  Its sole purpose is measuring runtime and exploratory diagnostics on the RTX 5060 Ti without
  touching the locked gate pipeline.

## Pre-Pinned Fit Definition for `40x48^3` (`task-1487`, before completion)
- **Identical fit definition** across both `β = 2.700` volumes (`40^4` and `40x48^3`):
  `t = 1..8`, 2-state cosh ansatz, full `8×8` jackknife covariance from `40` blocks.
- **Two-point caveat:** two volumes (`40^4`, `40x48^3`) determine `B` in `a√σ(L) = A + B / L²`
  with **`0` degrees of freedom** to test the functional form, so comparing `B(2.700)` against
  `B(2.600) = +2.081 ± 1.349` is **suggestive rather than decisive**.
