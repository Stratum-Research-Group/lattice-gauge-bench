/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib
import LatticeGauge.KoteckyPreiss
import LatticeGauge.StrongCouplingCluster
import LatticeGauge.SU2MayerBound

/-!
# From `log Z` Cluster Expansion to Connected Correlator `S₂` Exponential Decay

This module closes the link from the convergent Kotecký–Preiss cluster expansion of
`log Z` (`LatticeGauge.KoteckyPreiss`) to exponential decay of the connected
two-point correlator `S₂` with a strictly positive mass gap
(`LatticeGauge.StrongCouplingCluster`).

## Main Results
1. `connected_correlator_cancellation`: for any cluster expansion whose term weight
   depends only on the polymers appearing in the cluster, the inclusion–exclusion
   connected correlator `log Z_{AB} - log Z_A - log Z_B + log Z` cancels every cluster
   that fails to intersect both supports `S_A` and `S_B`.
2. `connecting_clusterTerm_le_exp_neg_mul`: Markov / exponential tilting on
   `clusterTerm P d n y` — if every non-vanishing cluster `(y, f)` connecting `x`
   (i.e. `incompat x y`) to target set `T` has total decay weight
   `d y + ∑ i, d (f i) ≥ m * R`, then its unweighted absolute sum is bounded by
   `exp (-m * R) * exp (d y) * clusterTerm P d n y`.
3. `kp_connected_correlator_decay`: summing over all `n : ℕ` and all `y` incompatible
   with `x` and applying `KoteckyPreiss.kotecky_preiss_decay_bound` yields
   `∑ y with incompat x y, |w y| * ∑' n, connectingClusterTerm P x T n y ≤ P.a x * exp (-m * R)`.
4. `kp_implies_strong_coupling_decay`: directly bridges to
   `StrongCouplingCluster.strong_coupling_exponential_decay` with mass gap
   `Δ(β) = -log (z * (β / β₀)) > 0`.
5. `mayerGap_pos`: explicit positive strong-coupling decay rate
   `mayerGap β a = -log (80 * (exp β - 1) * exp a) > 0` for `0 < β < β₀(a)`.

**Scope note (regime):** `β₀(0) = log (81 / 80) ≈ 0.01242` (or roughly `0.05` after the
Osterwalder–Seiler `I₂ / I₁` character-expansion sharpening) is deep strong coupling and
nowhere near the SU(2) scaling window. Nothing in this module claims a mass gap at
physical coupling or in the continuum limit.
-/

set_option autoImplicit false

namespace LatticeGauge.ClusterCorrelatorDecay

open Finset BigOperators
open LatticeGauge.KoteckyPreiss
open LatticeGauge.StrongCouplingCluster
open LatticeGauge.SU2MayerBound

/-! ### 1. Exact inclusion–exclusion cancellation of disconnected clusters in `log Z` -/

/-- Exact cancellation lemma for a single cluster `C : Finset γ`:
    if the weights `w_AB, w_A, w_B, w_0` satisfy
    - `w_AB = w_A` and `w_B = w_0` on clusters missing `S_B`,
    - `w_AB = w_B` and `w_A = w_0` on clusters missing `S_A`,
    then `w_AB(C) - w_A(C) - w_B(C) + w_0(C) = 0` unless `C` intersects BOTH `S_A` and `S_B`. -/
theorem cluster_inclexcl_eq_zero_of_not_connecting
    {γ : Type*} [DecidableEq γ]
    (S_A S_B : Finset γ)
    (w_AB w_A w_B w_0 : Finset γ → ℝ)
    (hmissA : ∀ C, Disjoint C S_A → w_AB C = w_B C ∧ w_A C = w_0 C)
    (hmissB : ∀ C, Disjoint C S_B → w_AB C = w_A C ∧ w_B C = w_0 C)
    (C : Finset γ)
    (hnot : Disjoint C S_A ∨ Disjoint C S_B) :
    w_AB C - w_A C - w_B C + w_0 C = 0 := by
  rcases hnot with hA | hB
  · obtain ⟨h1, h2⟩ := hmissA C hA; linarith
  · obtain ⟨h1, h2⟩ := hmissB C hB; linarith

/-- **Exact `log Z` → connected correlator `S₂` cancellation identity** for any
    finite family of clusters `ℱ : Finset (Finset γ)`:
    `log Z_{AB} - log Z_A - log Z_B + log Z` equals the sum strictly over clusters
    that intersect BOTH observable supports `S_A` and `S_B`. -/
theorem connected_correlator_cancellation
    {γ : Type*} [DecidableEq γ]
    (ℱ : Finset (Finset γ))
    (S_A S_B : Finset γ)
    (w_AB w_A w_B w_0 : Finset γ → ℝ)
    (hmissA : ∀ C ∈ ℱ, Disjoint C S_A → w_AB C = w_B C ∧ w_A C = w_0 C)
    (hmissB : ∀ C ∈ ℱ, Disjoint C S_B → w_AB C = w_A C ∧ w_B C = w_0 C) :
    (∑ C ∈ ℱ, w_AB C) - (∑ C ∈ ℱ, w_A C) - (∑ C ∈ ℱ, w_B C) + (∑ C ∈ ℱ, w_0 C) =
      ∑ C ∈ ℱ.filter (fun C => ¬Disjoint C S_A ∧ ¬Disjoint C S_B),
        (w_AB C - w_A C - w_B C + w_0 C) := by
  have hcombine :
      (∑ C ∈ ℱ, w_AB C) - (∑ C ∈ ℱ, w_A C) - (∑ C ∈ ℱ, w_B C) + (∑ C ∈ ℱ, w_0 C) =
      ∑ C ∈ ℱ, (w_AB C - w_A C - w_B C + w_0 C) := by
    simp only [← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  rw [hcombine, ← Finset.sum_filter_add_sum_filter_not ℱ (fun C => ¬Disjoint C S_A ∧ ¬Disjoint C S_B)]
  suffices hzero : ∑ C ∈ ℱ.filter (fun C => ¬(¬Disjoint C S_A ∧ ¬Disjoint C S_B)),
      (w_AB C - w_A C - w_B C + w_0 C) = 0 by linarith
  refine Finset.sum_eq_zero fun C hC => ?_
  obtain ⟨hCF, hnot⟩ := Finset.mem_filter.mp hC
  have hor : Disjoint C S_A ∨ Disjoint C S_B := by
    by_contra h
    push Not at h
    exact hnot h
  rcases hor with hA | hB
  · obtain ⟨h1, h2⟩ := hmissA C hCF hA; linarith
  · obtain ⟨h1, h2⟩ := hmissB C hCF hB; linarith

/-! ### 2. Exponential decay of connecting clusters via `KoteckyPreiss` -/

section Decay

variable {γ : Type*} [Fintype γ]

/-- Indicator predicate: a tuple `f : Fin n → γ` contains at least one polymer in `T`. -/
def hitsTarget {n : ℕ} (T : Finset γ) (y : γ) (f : Fin n → γ) : Prop :=
  y ∈ T ∨ ∃ i : Fin n, f i ∈ T

instance {n : ℕ} [DecidableEq γ] (T : Finset γ) (y : γ) (f : Fin n → γ) :
    Decidable (hitsTarget T y f) :=
  inferInstanceAs (Decidable (y ∈ T ∨ ∃ i : Fin n, f i ∈ T))

/-- The `n`-th order **unweighted** absolute Ursell sum pinned at `y` restricted to
    clusters that hit the target set `T` (the connecting terms surviving in `S₂`). -/
noncomputable def connectingClusterTerm [DecidableEq γ]
    (P : PolymerSystem γ) (T : Finset γ) (n : ℕ) (y : γ) : ℝ :=
  ((n.factorial : ℝ)⁻¹) * ∑ f : Fin n → γ,
    if hitsTarget T y f then
      |ursellGraph (incompatGraph P y f)| * ∏ i : Fin n, |P.w (f i)|
    else 0

theorem connectingClusterTerm_nonneg [DecidableEq γ]
    (P : PolymerSystem γ) (T : Finset γ) (n : ℕ) (y : γ) :
    0 ≤ connectingClusterTerm P T n y := by
  unfold connectingClusterTerm
  refine mul_nonneg (inv_nonneg.mpr (Nat.cast_nonneg _)) ?_
  refine Finset.sum_nonneg fun f _ => ?_
  split_ifs
  · exact mul_nonneg (abs_nonneg _) (Finset.prod_nonneg fun _ _ => abs_nonneg _)
  · exact le_rfl

/-- **Exponential tilting bound at order `n`**:
    if every non-vanishing connecting cluster `(y, f)` (i.e. `ursellGraph ≠ 0` and
    `hitsTarget T y f`) carries total decay weight `m * R ≤ d y + ∑ i, d (f i)`, then
    `connectingClusterTerm P T n y ≤ exp (-m * R) * exp (d y) * clusterTerm P d n y`. -/
theorem connectingClusterTerm_le_exp_neg_mul [DecidableEq γ]
    (P : PolymerSystem γ) (d : γ → ℝ) (T : Finset γ) (m R : ℝ) (n : ℕ) (y : γ)
    (hdist : ∀ f : Fin n → γ,
      hitsTarget T y f →
      ursellGraph (incompatGraph P y f) ≠ 0 →
      m * R ≤ d y + ∑ i : Fin n, d (f i)) :
    connectingClusterTerm P T n y ≤
      Real.exp (-m * R) * Real.exp (d y) * clusterTerm P d n y := by
  unfold connectingClusterTerm clusterTerm
  have hfac_nn : 0 ≤ ((n.factorial : ℝ)⁻¹) := inv_nonneg.mpr (Nat.cast_nonneg _)
  have heq :
      Real.exp (-m * R) * Real.exp (d y) *
        (((n.factorial : ℝ)⁻¹) * ∑ f : Fin n → γ,
          |ursellGraph (incompatGraph P y f)| *
            ∏ i : Fin n, (|P.w (f i)| * Real.exp (d (f i)))) =
      ((n.factorial : ℝ)⁻¹) * ∑ f : Fin n → γ,
        Real.exp (-m * R) * Real.exp (d y) *
          (|ursellGraph (incompatGraph P y f)| *
            ∏ i : Fin n, (|P.w (f i)| * Real.exp (d (f i)))) := by
    rw [← mul_assoc, mul_comm (Real.exp (-m * R) * Real.exp (d y)), mul_assoc, Finset.mul_sum]
  rw [heq]
  refine mul_le_mul_of_nonneg_left ?_ hfac_nn
  refine Finset.sum_le_sum fun f _ => ?_
  have hprod_split :
      ∏ i : Fin n, (|P.w (f i)| * Real.exp (d (f i))) =
      (∏ i : Fin n, |P.w (f i)|) * Real.exp (∑ i : Fin n, d (f i)) := by
    rw [Finset.prod_mul_distrib, Real.exp_sum]
  split_ifs with hhit
  · by_cases hu : ursellGraph (incompatGraph P y f) = 0
    · simp [hu]
    · have hge := hdist f hhit hu
      have htilt : 1 ≤ Real.exp (-m * R) * Real.exp (d y) * Real.exp (∑ i : Fin n, d (f i)) := by
        rw [← Real.exp_add, ← Real.exp_add]
        exact Real.one_le_exp (by linarith)
      have hbase_nn : 0 ≤ |ursellGraph (incompatGraph P y f)| * ∏ i : Fin n, |P.w (f i)| :=
        mul_nonneg (abs_nonneg _) (Finset.prod_nonneg fun _ _ => abs_nonneg _)
      calc |ursellGraph (incompatGraph P y f)| * ∏ i : Fin n, |P.w (f i)|
          = 1 * (|ursellGraph (incompatGraph P y f)| * ∏ i : Fin n, |P.w (f i)|) := (one_mul _).symm
        _ ≤ (Real.exp (-m * R) * Real.exp (d y) * Real.exp (∑ i : Fin n, d (f i))) *
              (|ursellGraph (incompatGraph P y f)| * ∏ i : Fin n, |P.w (f i)|) :=
            mul_le_mul_of_nonneg_right htilt hbase_nn
        _ = Real.exp (-m * R) * Real.exp (d y) *
              (|ursellGraph (incompatGraph P y f)| *
                ∏ i : Fin n, (|P.w (f i)| * Real.exp (d (f i)))) := by
            rw [hprod_split]; ring
  · rw [hprod_split]
    positivity

/-- Summability of `connectingClusterTerm` under `KPCriterion P d` and the metric
    lower bound `hdist`. -/
theorem kp_summable_connectingClusterTerm [DecidableEq γ]
    (P : PolymerSystem γ) (d : γ → ℝ) (hKP : KPCriterion P d)
    (T : Finset γ) (m R : ℝ) (y : γ)
    (hdist : ∀ (n : ℕ) (f : Fin n → γ),
      hitsTarget T y f →
      ursellGraph (incompatGraph P y f) ≠ 0 →
      m * R ≤ d y + ∑ i : Fin n, d (f i)) :
    Summable (fun n => connectingClusterTerm P T n y) := by
  have hsum : Summable (fun n => Real.exp (-m * R) * Real.exp (d y) * clusterTerm P d n y) :=
    (kp_summable_clusterTerm P d hKP y).mul_left _
  exact Summable.of_nonneg_of_le
    (fun n => connectingClusterTerm_nonneg P T n y)
    (fun n => connectingClusterTerm_le_exp_neg_mul P d T m R n y (hdist n))
    hsum

/-- **Kotecký–Preiss Connected Two-Point Correlator Exponential Decay**:
    if `P` satisfies `KPCriterion P d` and every non-vanishing cluster connecting
    a polymer incompatible with `x` to target set `T` has total decay weight
    at least `m * R`, then the full infinite connecting cluster sum satisfies
    `∑ y with incompat x y, |w y| * ∑' n, connectingClusterTerm P T n y ≤ P.a x * exp (-m * R)`. -/
theorem kp_connected_correlator_decay [DecidableEq γ]
    (P : PolymerSystem γ) (d : γ → ℝ) (hKP : KPCriterion P d)
    (x : γ) (T : Finset γ) (m R : ℝ)
    (hdist : ∀ y : γ, P.incompat x y →
      ∀ (n : ℕ) (f : Fin n → γ),
        hitsTarget T y f →
        ursellGraph (incompatGraph P y f) ≠ 0 →
        m * R ≤ d y + ∑ i : Fin n, d (f i)) :
    ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
      |P.w y| * (∑' n, connectingClusterTerm P T n y) ≤
    P.a x * Real.exp (-m * R) := by
  calc ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
        |P.w y| * (∑' n, connectingClusterTerm P T n y)
      ≤ ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
          |P.w y| * (∑' n, Real.exp (-m * R) * Real.exp (d y) * clusterTerm P d n y) := by
        refine Finset.sum_le_sum fun y hy => ?_
        have hxy : P.incompat x y := (Finset.mem_filter.mp hy).2
        refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
        exact (kp_summable_connectingClusterTerm P d hKP T m R y (hdist y hxy)).tsum_le_tsum
          (fun n => connectingClusterTerm_le_exp_neg_mul P d T m R n y (hdist y hxy n))
          ((kp_summable_clusterTerm P d hKP y).mul_left _)
    _ = Real.exp (-m * R) * ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
          |P.w y| * Real.exp (d y) * (∑' n, clusterTerm P d n y) := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun y _ => ?_
        rw [tsum_mul_left]
        ring
    _ ≤ Real.exp (-m * R) * P.a x :=
        mul_le_mul_of_nonneg_left (kotecky_preiss_decay_bound P d hKP x) (Real.exp_pos _).le
    _ = P.a x * Real.exp (-m * R) := mul_comm _ _

/-- **Bridge to `StrongCouplingCluster`**:
    if the connected correlator `S₂ R` is dominated by the KP connecting cluster sum
    with decay rate `m = strongCouplingGap p = -log (z * (β / β₀)) > 0`, then
    `|S₂ R| ≤ P.a x * exp (-Δ(β) * R)` for all `R ≥ 0`. -/
theorem kp_implies_strong_coupling_decay [DecidableEq γ]
    (p : StrongCouplingParams) (P : PolymerSystem γ) (d : γ → ℝ)
    (hKP : KPCriterion P d) (x : γ) (hx_pos : 0 < P.a x)
    (T : ℝ → Finset γ) (S₂ : ℝ → ℝ)
    (hS2_le : ∀ R : ℝ, 0 ≤ R →
      |S₂ R| ≤ ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
        |P.w y| * (∑' n, connectingClusterTerm P (T R) n y))
    (hdist : ∀ R : ℝ, 0 ≤ R →
      ∀ y : γ, P.incompat x y →
      ∀ (n : ℕ) (f : Fin n → γ),
        hitsTarget (T R) y f →
        ursellGraph (incompatGraph P y f) ≠ 0 →
        strongCouplingGap p * R ≤ d y + ∑ i : Fin n, d (f i)) :
    ∀ R : ℝ, 0 ≤ R → |S₂ R| ≤ P.a x * Real.exp (-strongCouplingGap p * R) := by
  have hpoly : ∀ R : ℝ, 0 ≤ R → |S₂ R| ≤ P.a x * (contractionFactor p) ^ R := by
    intro R hR
    have h_rpow : (contractionFactor p) ^ R = Real.exp (-strongCouplingGap p * R) := by
      rw [Real.rpow_def_of_pos (contractionFactor_pos p)]
      unfold strongCouplingGap
      ring_nf
    rw [h_rpow]
    exact (hS2_le R hR).trans
      (kp_connected_correlator_decay P d hKP x (T R) (strongCouplingGap p) R (hdist R hR))
  exact strong_coupling_exponential_decay p (P.a x) hx_pos S₂ hpoly

end Decay

/-! ### 3. Explicit SU(2) Mayer decay rate (deep strong coupling) -/

/-- The explicit decay rate from the elementary SU(2) Mayer bound
    `r(β) = exp β - 1` and the 4D plaquette animal bound `80^(n-1)`:
    `mayerGap β a = -log (80 * (exp β - 1) * exp a)`.

    Note: `beta0 0 = log (81 / 80) ≈ 0.01242` (or `≈ 0.05` with the Osterwalder–Seiler
    `I₂ / I₁` sharpening) is deep strong coupling, far from the SU(2) scaling window. -/
noncomputable def mayerGap (β a : ℝ) : ℝ :=
  -Real.log (80 * ((Real.exp β - 1) * Real.exp a))

/-- Whenever `0 < β < beta0 a`, the SU(2) Mayer decay rate `mayerGap β a` is strictly positive. -/
theorem mayerGap_pos {β a : ℝ} (hβ_pos : 0 < β) (hβ_lt : β < beta0 a) :
    0 < mayerGap β a := by
  unfold mayerGap
  rw [neg_pos]
  have hsub : 0 < Real.exp β - 1 := by
    have := Real.one_lt_exp_iff.mpr hβ_pos; linarith
  have hpos : 0 < 80 * ((Real.exp β - 1) * Real.exp a) := by positivity
  exact Real.log_neg hpos (mayer_kp_criterion_of_lt_beta0 hβ_lt)

end LatticeGauge.ClusterCorrelatorDecay
