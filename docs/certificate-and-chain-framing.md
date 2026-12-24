# Framing Note: Certificate, Audit Package, and Strong-Coupling Chain

This note pairs the three completed, independently verifiable pillars of
`lattice-gauge-bench` without blending their regimes or overstating what any one of them proves.

## 1. Data-to-Bound Effective-Mass Certificate (`torelon`-only at `N = 13k–16k`)
- **What is proved (`lean/LatticeGauge/EffectiveMassBound.lean`):** For a positive-weight finite
  spectral representation $C(t) = \sum_i w_i e^{-m_i t}$, the minimum effective mass is a rigorous
  upper bound on the lightest mass $m_{\min}$, composed with the exact quadratic inversion of the
  Maurer–Pontil empirical-Bernstein tail (`eps = B L / (3N) + sqrt((B L / (3N))^2 + 2 V L / N)`),
  exact pointwise operator width `B` (`27` for `a1pp_15op`, `48` for `e2pp`, `18` for `torelon`),
  and a mixing layer (`mixing_certificate`).
- **What the data actually gives (`docs/effective-mass-bound.md`):** Both the certified upper
  bounds (`0.888`, `1.279`, `0.886`, exact multi-state periodic-time cosh inversion
  `r⁻¹((C(t) + eps_t) / (C(t+1) - eps_{t+1}))` over `union m = 7` distinct slices `C(1)..C(7)`)
  and the jackknife minima printed beside them (`0.606 ± 0.070`, `0.637 ± 0.082`, `0.508 ± 0.013`)
  come from the **same `trace_correlator` estimator** in `analysis/effective_mass_bound.py` — not
  from a GEVP plateau fit. (Attaching these bounds to a GEVP-projected plateau mass is still
  invalid; that distinction is a scope boundary, not a mismatch in the reported table.) At two
  couplings and three volumes (`δ = 0.05`, `t ∈ [1, 6]`, `d = Lt/2 - t ≥ 4`, `40` jackknife blocks):
  - **`torelon` certifies** (conditional on `EmpBernsteinTail` / unproved mixing gap `γ`; clean CUDA
    `SU2MV002` generator at `fce38ba`, `backend=cuda`, `git_dirty=false`, `binary_sha256=a3f507e1ac61`):
    - **`2509_20x22` (`N = 16,000`):** **4-level headline `m_min ≤ 0.841`** (`n_ops=12, B=24, 4/6`) | 3-level replication `0.887` (`n_ops=9, B=18`) | historical Dec `SU2MV001` `0.888` (`-0.21%` vs 3-level) | jk `0.543 ± 0.042` (`t=5`).
    - **`2509_20x26` (`N = 16,000`):** **4-level headline `m_min ≤ 1.183`** (`n_ops=12, B=24, 2/6`) | 3-level replication `1.299` (`n_ops=9, B=18`) | historical Dec `SU2MV001` `1.279` (`+1.59%` vs 3-level, inside error) | jk `0.670 ± 0.050` (`t=4`).
    - **`2600_30x30` (`N = 13,000`):** **4-level headline `m_min ≤ 0.772`** (`n_ops=12, B=24, 4/6`) | 3-level replication `0.881` (`n_ops=9, B=18`) | historical Dec `SU2MV001` `0.886` (`-0.58%` vs 3-level) | jk `0.502 ± 0.011` (`t=4`).
    Adding the 4th smear level (`SU2_MAX_SMEAR_LEVELS: 3 → 4`) lowers the 95% upper bound by `5.1%–12.4%`
    on the same physical torelon mass despite pushing `B` from `18` to `24`; that improvement comes from
    the larger variational basis, not from the backend. Across the two independent 3-level datasets,
    `eps` agrees to five decimals because the bound is range-dominated (`B` is `30×–70×` above the
    sample range), so it behaves like a Hoeffding bound and the empirical variance contributes almost
    nothing.
  - **`a1pp_15op` and `e2pp` are vacuous (`0/9` on `Lt=20`, `0/14` on `Lt=30`)** on all three CUDA
    ensembles (`B_cert = 36` / `64` for `20` / `24` ops; `38.0×–71.7×` loose for `a1pp_15op`,
    `1,496.5×–4,997.1×` loose for `e2pp`). Extra smearing does not change vacuity: a deterministic
    configuration-by-configuration bound must cover the aligned cold configuration (`|O_i| ≤ 1`
    regardless of $L$).
- **What changed on Dec 24:** this started as a certificate with a lost generator and ends with a
  replicated pipeline, a hashed generator (`fce38ba`, `backend=cuda`, `dirty=false`), and a bound that
  is `5%–12%` tighter than the one from eleven this morning.
- **Why the gap stays conditional:** The Markov-chain mixing gap `γ` controls *temporal*
  autocorrelation across sweeps, not *spatial* concentration over $L^3$ sites inside a single
  configuration. Those are two separate conditions on different objects; no `τ_int`-thinned number
  is part of the certificate, and any `τ_int` adjustment is labeled strictly as a diagnostic.

## 2. Audit & Reproducibility Package
- Hash-locked pre-registration with a zero-waiver schema enforced by tests.
- VOID detectors across six fixture families.
- Uniform `3σ` gating with integrated autocorrelation time `τ_int`.
- Counter-based RNG bit-identical across scalar, packed, and AVX-512 backends.
- **Stated provenance boundary on the certificate inputs:** All 90 `build/su2_gate06_runs/*.bin`
  chunks are hashed in `runs/effective_mass_bound_*.json`. The exact Dec 13–14 generator working
  tree for `src/su2/su2_measure.c` is **unestablished** (the saved diff against `6de58c8` was
  captured at `a0bce7c`: `+329/-50` histogram / `+327/-48` myers, and 7 commits modified
  `src/su2/su2_measure.c` between Dec 18 and Dec 22).
- **CUDA backend validation (`fce38ba`, `su2_cuda_run.cu`, `backend=cuda`):**
  1. **Single-sweep arithmetic parity (`4⁴`, `β = 2.509`, `n_or = 0`, `burn_in = 0`, `seed = 12345`):**
     CPU (`OMP_NUM_THREADS=6`) vs RTX 5060 Ti agree to `float32` rounding across every object —
     `plaq`: `0.7255196902` vs `0.7255195919` (`diff = 9.826e-08`), `a1_ops` max diff `7.199e-08`,
     `e1_ops` max diff `3.601e-08`, `e2_ops` max diff `4.022e-08`, `poly_odd` max diff `5.960e-08`.
     Long trajectories diverge chaotically from `1e-7` rounding and rare rejection-boundary flips,
     so bit-identity is tested at one sweep and equilibrium agreement is tested statistically.
  2. **Independent-seed statistical replication (`20×22³`, `β = 2.509`, `burn_in = 50`, `n_meas = 200`,
     `stride = 2`, CPU `seed = 10001` vs CUDA `seed = 20002`):**
     - `plaquette`: CPU `+0.653729 ± 0.000029` vs GPU `+0.653768 ± 0.000028` (`z = -0.97σ`)
     - `a1_ops`: CPU `+0.703874 ± 0.000315` vs GPU `+0.704524 ± 0.000344` (`z = -1.39σ`)
     - `e1_ops`: CPU `-0.000291 ± 0.000272` vs GPU `+0.000439 ± 0.000307` (`z = -1.78σ`)
     - `e2_ops`: CPU `+0.000023 ± 0.000286` vs GPU `-0.000624 ± 0.000254` (`z = +1.69σ`)
     - `poly_odd`: CPU `-0.003189 ± 0.001920` vs GPU `+0.000333 ± 0.002145` (`z = -1.22σ`)
     Four of the five `z`-scores lean negative (~`1.6σ` combined, not significant and not a blocker);
     if asked, the direct check is one more independent seed pair.

## 3. Deep Strong-Coupling Mass Gap Chain (Cited by Reference)
- See [`docs/strong-coupling-mass-gap-chain.md`](docs/strong-coupling-mass-gap-chain.md)
  (commit **`32d34db`**, stages `7856934` through `1b8d594`, zero `sorry`, standard axioms only)
  for the six-stage Lean 4 argument establishing infinite-volume exponential decay of $S_2$ at
  deep strong coupling ($0 < \beta < 1/(20 e^a)$, $a > 0$; $a \to 0^+$ giving
  $\beta_0^{\mathrm{OS}}(0) = 0.05$ and $\Delta_{\mathrm{OS}}(0.025, 0) \ge \log 2 \approx 0.693$).
- **Exact formal status (`9090779`, `lean/LatticeGauge/SU2HaarWilson.lean`):** The chain now starts
  from the **finite-volume `SU(2)` Wilson measure** (`Measure.pi`), derives the exact Mayer
  expansion of $Z_\Lambda$ and the connected-component polymer factorization
  ($Z_\Lambda = \sum_{S \subseteq P} \prod_{C \in \operatorname{componentsOf}(S)} z(C)$), and
  reaches both $\beta_0(0) = \log(81/80) = 0.01242$ (crude Mayer) and $\beta_0^{\mathrm{OS}}(0) = 0.05$
  (Osterwalder–Seiler). The remaining open piece is the crossover to finite $\beta$, not the
  finite-volume construction itself.
- **Not a bridge to Section 1:** Section 3 operates at $\beta < 0.05$ (deep strong coupling), while
  Section 1 operates at $\beta = 2.509$–$2.600$. No claim connects the two, and no claim is made
  for the continuum limit or the scaling window.
