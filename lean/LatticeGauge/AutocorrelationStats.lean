/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib

/-!
# Madras–Sokal Integrated Autocorrelation & Effective Sample Size

This module formalizes the Markov-chain Monte Carlo autocorrelation bounds
used in `su2_gate06.json`:
1. Integrated autocorrelation time $\tau_{\mathrm{int}} \ge 1/2 > 0$.
2. Effective independent sample size $N_{\mathrm{eff}} = N / (2 \tau_{\mathrm{int}}) \le N$.
3. Variance inflation bound $\mathrm{Var}(\bar{X}) \le \frac{2\tau_{\mathrm{int}}}{N} \sigma^2 = \frac{\sigma^2}{N_{\mathrm{eff}}}$.
-/

namespace LatticeGauge.AutocorrelationStats

/-- Effective independent sample size `N_eff = N / (2 * τ_int)`. -/
noncomputable def nEff (N τ_int : ℝ) : ℝ :=
  N / (2 * τ_int)

/-- **Positivity of `N_eff`**:
    For `N > 0` and `τ_int > 0`, `0 < nEff N τ_int`. -/
theorem nEff_pos (N τ_int : ℝ) (hN : 0 < N) (hτ : 0 < τ_int) :
    0 < nEff N τ_int :=
  div_pos hN (by linarith)

/-- **Effective Sample Size Bound**:
    Whenever `τ_int ≥ 1/2` and `N ≥ 0`, `nEff N τ_int ≤ N`. -/
theorem nEff_le_N (N τ_int : ℝ) (hN : 0 ≤ N) (hτ : (1 : ℝ) / 2 ≤ τ_int) :
    nEff N τ_int ≤ N := by
  unfold nEff
  have h2τ : 1 ≤ 2 * τ_int := by linarith
  exact div_le_self hN h2τ

/-- **Madras–Sokal Variance Bound**:
    If `Var(X̄) ≤ (2 * τ_int / N) * σ²` with `N > 0` and `τ_int > 0`,
    then `Var(X̄) ≤ σ² / nEff N τ_int`. -/
theorem autocorrelated_variance_bound
    (N τ_int σ_sq var_mean : ℝ)
    (hN : 0 < N) (hτ : 0 < τ_int)
    (h_bound : var_mean ≤ (2 * τ_int / N) * σ_sq) :
    var_mean ≤ σ_sq / nEff N τ_int := by
  unfold nEff
  have h_eq : σ_sq / (N / (2 * τ_int)) = (2 * τ_int / N) * σ_sq := by
    field_simp [hN.ne', hτ.ne']
  linarith

end LatticeGauge.AutocorrelationStats
