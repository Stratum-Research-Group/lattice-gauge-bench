/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib

/-!
# Lüscher–Weisz Multilevel Exponential Error Reduction

This module formalizes the variance-reduction mechanism of Lüscher–Weisz
multilevel integration:
1. When a correlator factorizes across $K$ independent time-slabs and each
   slab sub-average reduces variance by $1 / N_{\mathrm{sub}}$, the combined
   slab variance factor $(v / N_{\mathrm{sub}})^K$ decays exponentially in $K$
   whenever $v / N_{\mathrm{sub}} < 1$.
-/

namespace LatticeGauge.MultilevelVariance

/-- **Multilevel Slab Variance Reduction**:
    If each of `K` independent time-slabs has sub-averaged variance bounded by
    `r = v / N_sub` with `0 ≤ r ≤ 1`, then `r ^ K ≤ r` for all `K ≥ 1`. -/
theorem multilevel_slab_contraction
    (v N_sub : ℝ) (K : ℕ)
    (hv : 0 ≤ v) (hN : 0 < N_sub) (hr_le : v / N_sub ≤ 1) (hK : 1 ≤ K) :
    (v / N_sub) ^ K ≤ v / N_sub := by
  have hr_nonneg : 0 ≤ v / N_sub := div_nonneg hv hN.le
  exact pow_le_of_le_one hr_nonneg hr_le (Nat.ne_of_gt hK)

/-- **Exponential Suppression in Slab Count `K`**:
    If `0 < r < 1` (`r = v / N_sub`), then `r ^ K = exp (-(-log r) * K)`
    with `-log r > 0`. -/
theorem multilevel_exponential_in_K
    (r : ℝ) (K : ℕ) (hr_pos : 0 < r) (hr_lt : r < 1) :
    r ^ K = Real.exp (-(-Real.log r) * (K : ℝ)) ∧ 0 < -Real.log r := by
  refine ⟨?_, ?_⟩
  · rw [← Real.rpow_natCast r K, Real.rpow_def_of_pos hr_pos]
    ring_nf
  · rw [neg_pos]
    exact Real.log_neg hr_pos hr_lt

end LatticeGauge.MultilevelVariance
