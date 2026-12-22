/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib
import LatticeGauge.LatticeAnimal
import LatticeGauge.SU2MayerBound

/-!
# Osterwalder–Seiler `I₂ / I₁` Character-Ratio Bound & Consistent Gap

This module sharpens the single-plaquette polymer weight parameter from the
elementary Mayer bound `r(β) = exp β - 1` (`SU2MayerBound`) to the fundamental
SU(2) character ratio:

  `osRatio β = charCoeffRaw 1 β / (2 * c0 β) = I₂(β) / I₁(β)`.

Both the threshold `β₀_OS(a)` and the mass gap `osGap β a` are recomputed
consistently from `osRatio β` (never mixing `β₀_OS` with the unsharpened Mayer gap).

## Main Results
- `osRatio_eq_sin4_integral`: exact integration-by-parts identity
  `osRatio β = (β / 3) * (∫₀^π exp (β * cos θ) * sin⁴ θ) / (∫₀^π exp (β * cos θ) * sin² θ)`.
- `four_mul_sin4_le_three_mul_sin2`: second exact integration-by-parts identity
  showing `4 * ∫₀^π exp (β * cos θ) * sin⁴ θ ≤ 3 * ∫₀^π exp (β * cos θ) * sin² θ`
  for every `β ≥ 0` (via `θ ↦ π - θ` symmetry on `[0, π / 2]`).
- `osRatio_pos`, `osRatio_le_quarter_beta`: for all `β > 0`,
  `0 < osRatio β ≤ β / 4`.
- `beta0OS (a) := 1 / (20 * exp a)` (`beta0OS 0 = 0.05` exactly, `4×` sharper than
  the elementary Mayer `beta0 0 = log (81 / 80) ≈ 0.01242`).
- `osGap (β a) := -log (80 * (osRatio β * exp a))`: the consistent mass gap
  recomputed directly from the **actual ratio** `r = osRatio β = I₂(β) / I₁(β)`
  (not from the `β / 4` upper bound used to derive `beta0OS = 1 / (20 * exp a)`),
  so `osGap β a ≥ -log (20 * β * exp a)` (and strictly larger whenever `osRatio β < β / 4`).
- `osGap_pos`: for every `0 < β < beta0OS a`, `0 < osGap β a`.
- `osGap_ge_neg_log`: `-log (20 * β * exp a) ≤ osGap β a` for all `β > 0`.
- `osGap_at_half_beta0OS_ge_log_two`: limiting midpoint value at `a = 0, β = 1 / 40 = beta0OS 0 / 2`,
  giving `osGap (1 / 40) 0 ≥ log 2` (since `KoteckyPreiss.PolymerSystem` allows `0 ≤ a x`,
  while any non-trivial polymer with `|w x| > 0` forces `a x > 0` strictly in `KPCriterion`,
  the honest statement for non-trivial systems is for every `a > 0` with `a → 0⁺` giving
  `beta0OS 0 = 0.05` and `osGap (1 / 40) 0 ≥ log 2`).
- `su2_os_pinned_sum_le`: pinned plaquette cluster sum from
  `LatticeAnimal.kp_pinned_sum_le_of_plaq_bound` using `r = osRatio β`.

## Scope & Honest Limit
`osGap β a` vanishes as `β → beta0OS a⁻` and diverges as `β → 0⁺`. The theorem
establishes a strictly positive gap for every `0 < β < beta0OS a` and makes no
claim at or above `beta0OS a`. Both `beta0 0 ≈ 0.01242` and `beta0OS 0 = 0.05`
are deep strong coupling, nowhere near the SU(2) scaling window.
-/

set_option autoImplicit false

namespace LatticeGauge.OsterwalderSeilerBound

open Finset BigOperators MeasureTheory
open LatticeGauge.LatticeAnimal
open LatticeGauge.SU2MayerBound

/-! ### 1. Exact SU(2) fundamental character ratio `I₂(β) / I₁(β)` -/

/-- The fundamental SU(2) character ratio `u₁(β) = c₁(β) / (2 * c₀(β)) = I₂(β) / I₁(β)`. -/
noncomputable def osRatio (β : ℝ) : ℝ :=
  charCoeffRaw 1 β / (2 * c0 β)

/-- Helper integral `J_k(β) = ∫₀^π exp (β * cos θ) * sin^k θ dθ`. -/
private noncomputable def sinMoment (k : ℕ) (β : ℝ) : ℝ :=
  ∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * Real.sin θ ^ k

private lemma sinMoment_two_pos (β : ℝ) : 0 < sinMoment 2 β := by
  have hc0 : c0 β = (2 / Real.pi) * sinMoment 2 β := by
    unfold c0 su2ClassDensity sinMoment
    rw [← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_congr fun θ _ => by ring
  have hpos : 0 < c0 β := c0_pos β
  have hfac : 0 < 2 / Real.pi := by positivity
  nlinarith

private lemma sinMoment_four_pos (β : ℝ) : 0 < sinMoment 4 β := by
  unfold sinMoment
  refine intervalIntegral.intervalIntegral_pos_of_pos_on ?_ ?_ Real.pi_pos
  · exact (by continuity : Continuous fun θ => Real.exp (β * Real.cos θ) * Real.sin θ ^ 4).intervalIntegrable _ _
  · intro θ hθ
    have hsin : 0 < Real.sin θ := Real.sin_pos_of_pos_of_lt_pi hθ.1 hθ.2
    exact mul_pos (Real.exp_pos _) (pow_pos hsin 4)

/-- Exact identity: `charCoeffRaw 1 β = (4 / π) * ∫₀^π exp (β * cos θ) * cos θ * sin² θ dθ`. -/
private lemma charCoeffRaw_one_eq (β : ℝ) :
    charCoeffRaw 1 β = (4 / Real.pi) *
      ∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * (Real.cos θ * Real.sin θ ^ 2) := by
  unfold charCoeffRaw
  have hrew : (∫ θ in (0 : ℝ)..Real.pi,
      Real.exp (β * Real.cos θ) * Real.sin (((1 + 1 : ℕ) : ℝ) * θ) * Real.sin θ) =
      2 * ∫ θ in (0 : ℝ)..Real.pi,
        Real.exp (β * Real.cos θ) * (Real.cos θ * Real.sin θ ^ 2) := by
    rw [← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_congr fun θ _ => ?_
    have hs : Real.sin (((1 + 1 : ℕ) : ℝ) * θ) = 2 * Real.sin θ * Real.cos θ := by
      norm_num
      exact Real.sin_two_mul θ
    rw [hs]
    ring
  rw [hrew]
  ring

/-- Integration-by-parts identity #1:
    `3 * ∫₀^π exp (β * cos θ) * cos θ * sin² θ dθ = β * ∫₀^π exp (β * cos θ) * sin⁴ θ dθ`. -/
private lemma ibp_cos_sin2 (β : ℝ) :
    3 * (∫ θ in (0 : ℝ)..Real.pi,
      Real.exp (β * Real.cos θ) * (Real.cos θ * Real.sin θ ^ 2)) =
    β * sinMoment 4 β := by
  let u : ℝ → ℝ := fun θ => Real.exp (β * Real.cos θ)
  let u' : ℝ → ℝ := fun θ => Real.exp (β * Real.cos θ) * (-β * Real.sin θ)
  let v : ℝ → ℝ := fun θ => Real.sin θ ^ 3
  let v' : ℝ → ℝ := fun θ => 3 * Real.sin θ ^ 2 * Real.cos θ
  have hu : ∀ θ ∈ Set.uIcc (0 : ℝ) Real.pi, HasDerivAt u (u' θ) θ := fun θ _ => by
    have h1 : HasDerivAt (fun t => β * Real.cos t) (β * (-Real.sin θ)) θ :=
      (Real.hasDerivAt_cos θ).const_mul β
    simpa [u, u', mul_comm, mul_left_comm, mul_assoc] using h1.exp
  have hv : ∀ θ ∈ Set.uIcc (0 : ℝ) Real.pi, HasDerivAt v (v' θ) θ := fun θ _ => by
    have h := (Real.hasDerivAt_sin θ).pow 3
    convert h using 1
  have hu' : IntervalIntegrable u' volume 0 Real.pi :=
    (by unfold u'; continuity : Continuous u').intervalIntegrable _ _
  have hv' : IntervalIntegrable v' volume 0 Real.pi :=
    (by unfold v'; continuity : Continuous v').intervalIntegrable _ _
  have hibp := intervalIntegral.integral_mul_deriv_eq_deriv_mul hu hv hu' hv'
  simp only [u, v, Real.sin_zero, Real.sin_pi, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    zero_pow, mul_zero, sub_self, zero_sub] at hibp
  have hlhs : (∫ θ in (0 : ℝ)..Real.pi, u θ * v' θ) =
      3 * ∫ θ in (0 : ℝ)..Real.pi,
        Real.exp (β * Real.cos θ) * (Real.cos θ * Real.sin θ ^ 2) := by
    rw [← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_congr fun θ _ => by unfold u v'; ring
  have hrhs : -(∫ θ in (0 : ℝ)..Real.pi, u' θ * v θ) = β * sinMoment 4 β := by
    unfold sinMoment
    rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_neg]
    refine intervalIntegral.integral_congr fun θ _ => by unfold u' v; ring
  rw [← hlhs, hibp, ← hrhs]

/-- Exact representation:
    `osRatio β = (β / 3) * (sinMoment 4 β / sinMoment 2 β)`. -/
theorem osRatio_eq_sin4_ratio (β : ℝ) :
    osRatio β = (β / 3) * (sinMoment 4 β / sinMoment 2 β) := by
  unfold osRatio
  rw [charCoeffRaw_one_eq]
  have hc0 : c0 β = (2 / Real.pi) * sinMoment 2 β := by
    unfold c0 su2ClassDensity sinMoment
    rw [← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_congr fun θ _ => by ring
  rw [hc0]
  have hibp := ibp_cos_sin2 β
  have hJ2 : sinMoment 2 β ≠ 0 := (sinMoment_two_pos β).ne'
  have hpi : Real.pi ≠ 0 := Real.pi_pos.ne'
  have hval : (∫ θ in (0 : ℝ)..Real.pi,
      Real.exp (β * Real.cos θ) * (Real.cos θ * Real.sin θ ^ 2)) =
      (β / 3) * sinMoment 4 β := by linarith
  rw [hval]
  field_simp [hJ2, hpi]
  ring

/-- For every `β > 0`, `osRatio β = I₂(β) / I₁(β) > 0`. -/
theorem osRatio_pos {β : ℝ} (hβ : 0 < β) : 0 < osRatio β := by
  rw [osRatio_eq_sin4_ratio]
  exact mul_pos (by linarith) (div_pos (sinMoment_four_pos β) (sinMoment_two_pos β))

/-! ### 2. Exact global upper bound `osRatio β ≤ β / 4` for all `β ≥ 0` -/

/-- Non-negativity of `∫₀^π exp (β * cos θ) * sin⁴ θ * cos θ dθ` for `β ≥ 0`
    by splitting at `π / 2` and reflecting `θ ↦ π - θ`. -/
private lemma sin4_cos_integral_nonneg {β : ℝ} (hβ : 0 ≤ β) :
    0 ≤ ∫ θ in (0 : ℝ)..Real.pi,
      Real.exp (β * Real.cos θ) * Real.sin θ ^ 4 * Real.cos θ := by
  let g : ℝ → ℝ := fun θ => Real.exp (β * Real.cos θ) * Real.sin θ ^ 4 * Real.cos θ
  have hg_cont : Continuous g := by unfold g; continuity
  have hsplit : (∫ θ in (0 : ℝ)..Real.pi, g θ) =
      (∫ θ in (0 : ℝ)..(Real.pi / 2), g θ) +
      (∫ θ in (Real.pi / 2)..Real.pi, g θ) :=
    (intervalIntegral.integral_add_adjacent_intervals
      (hg_cont.intervalIntegrable _ _) (hg_cont.intervalIntegrable _ _)).symm
  have hrefl : (∫ θ in (Real.pi / 2)..Real.pi, g θ) =
      ∫ θ in (0 : ℝ)..(Real.pi / 2), g (Real.pi - θ) := by
    have hsub := intervalIntegral.integral_comp_sub_left g Real.pi
      (a := 0) (b := Real.pi / 2)
    have hlim : Real.pi - Real.pi / 2 = Real.pi / 2 := by ring
    rw [sub_zero, hlim] at hsub
    exact hsub.symm
  have hgr_cont : Continuous (fun θ => g (Real.pi - θ)) := by unfold g; continuity
  change 0 ≤ ∫ θ in (0 : ℝ)..Real.pi, g θ
  rw [hsplit, hrefl, ← intervalIntegral.integral_add
    (hg_cont.intervalIntegrable _ _)
    (hgr_cont.intervalIntegrable _ _)]
  refine intervalIntegral.integral_nonneg (by positivity) fun θ hθ => ?_
  dsimp only [g]
  rw [Real.cos_pi_sub, Real.sin_pi_sub]
  have hcos : 0 ≤ Real.cos θ := Real.cos_nonneg_of_mem_Icc ⟨by linarith [hθ.1, Real.pi_pos], hθ.2⟩
  have hexp : Real.exp (β * -Real.cos θ) ≤ Real.exp (β * Real.cos θ) :=
    Real.exp_le_exp.mpr (by nlinarith)
  have hsin4 : 0 ≤ Real.sin θ ^ 4 := by positivity
  have hdiff : 0 ≤ (Real.exp (β * Real.cos θ) - Real.exp (β * -Real.cos θ)) *
      (Real.sin θ ^ 4 * Real.cos θ) :=
    mul_nonneg (by linarith) (mul_nonneg hsin4 hcos)
  linarith

/-- Integration-by-parts identity #2:
    `4 * sinMoment 4 β ≤ 3 * sinMoment 2 β` for all `β ≥ 0`. -/
private lemma four_mul_sinMoment4_le_three_mul_sinMoment2 {β : ℝ} (hβ : 0 ≤ β) :
    4 * sinMoment 4 β ≤ 3 * sinMoment 2 β := by
  let u : ℝ → ℝ := fun θ => Real.exp (β * Real.cos θ)
  let u' : ℝ → ℝ := fun θ => Real.exp (β * Real.cos θ) * (-β * Real.sin θ)
  let v : ℝ → ℝ := fun θ => Real.sin θ ^ 3 * Real.cos θ
  let v' : ℝ → ℝ := fun θ => Real.sin θ ^ 2 * (3 - 4 * Real.sin θ ^ 2)
  have hu : ∀ θ ∈ Set.uIcc (0 : ℝ) Real.pi, HasDerivAt u (u' θ) θ := fun θ _ => by
    have h1 : HasDerivAt (fun t => β * Real.cos t) (β * (-Real.sin θ)) θ :=
      (Real.hasDerivAt_cos θ).const_mul β
    simpa [u, u', mul_comm, mul_left_comm, mul_assoc] using h1.exp
  have hv : ∀ θ ∈ Set.uIcc (0 : ℝ) Real.pi, HasDerivAt v (v' θ) θ := fun θ _ => by
    have h1 : HasDerivAt (fun t => Real.sin t ^ 3) (3 * Real.sin θ ^ 2 * Real.cos θ) θ := by
      convert (Real.hasDerivAt_sin θ).pow 3 using 1
    have h2 : HasDerivAt Real.cos (-Real.sin θ) θ := Real.hasDerivAt_cos θ
    have hmul := h1.mul h2
    have hderiv : (3 * Real.sin θ ^ 2 * Real.cos θ) * Real.cos θ +
        Real.sin θ ^ 3 * (-Real.sin θ) = v' θ := by
      unfold v'
      have hsc : Real.cos θ ^ 2 = 1 - Real.sin θ ^ 2 := by
        linarith [Real.sin_sq_add_cos_sq θ]
      calc (3 * Real.sin θ ^ 2 * Real.cos θ) * Real.cos θ + Real.sin θ ^ 3 * (-Real.sin θ)
          = 3 * Real.sin θ ^ 2 * Real.cos θ ^ 2 - Real.sin θ ^ 4 := by ring
        _ = 3 * Real.sin θ ^ 2 * (1 - Real.sin θ ^ 2) - Real.sin θ ^ 4 := by rw [hsc]
        _ = Real.sin θ ^ 2 * (3 - 4 * Real.sin θ ^ 2) := by ring
    rwa [hderiv] at hmul
  have hu' : IntervalIntegrable u' volume 0 Real.pi :=
    (by unfold u'; continuity : Continuous u').intervalIntegrable _ _
  have hv' : IntervalIntegrable v' volume 0 Real.pi :=
    (by unfold v'; continuity : Continuous v').intervalIntegrable _ _
  have hibp := intervalIntegral.integral_mul_deriv_eq_deriv_mul hu hv hu' hv'
  simp only [u, v, Real.sin_zero, Real.sin_pi, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    zero_pow, zero_mul, mul_zero, sub_self, zero_sub] at hibp
  have hlhs : (∫ θ in (0 : ℝ)..Real.pi, u θ * v' θ) =
      3 * sinMoment 2 β - 4 * sinMoment 4 β := by
    unfold sinMoment
    have h1 : 3 * (∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * Real.sin θ ^ 2) =
        ∫ θ in (0 : ℝ)..Real.pi, 3 * (Real.exp (β * Real.cos θ) * Real.sin θ ^ 2) :=
      (intervalIntegral.integral_const_mul _ _).symm
    have h2 : 4 * (∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * Real.sin θ ^ 4) =
        ∫ θ in (0 : ℝ)..Real.pi, 4 * (Real.exp (β * Real.cos θ) * Real.sin θ ^ 4) :=
      (intervalIntegral.integral_const_mul _ _).symm
    rw [h1, h2, ← intervalIntegral.integral_sub
      ((by continuity : Continuous fun θ => 3 * (Real.exp (β * Real.cos θ) * Real.sin θ ^ 2)).intervalIntegrable _ _)
      ((by continuity : Continuous fun θ => 4 * (Real.exp (β * Real.cos θ) * Real.sin θ ^ 4)).intervalIntegrable _ _)]
    refine intervalIntegral.integral_congr fun θ _ => by unfold u v'; ring
  have hrhs : -(∫ θ in (0 : ℝ)..Real.pi, u' θ * v θ) =
      β * ∫ θ in (0 : ℝ)..Real.pi,
        Real.exp (β * Real.cos θ) * Real.sin θ ^ 4 * Real.cos θ := by
    rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_neg]
    refine intervalIntegral.integral_congr fun θ _ => by unfold u' v; ring
  have hnn : 0 ≤ β * ∫ θ in (0 : ℝ)..Real.pi,
      Real.exp (β * Real.cos θ) * Real.sin θ ^ 4 * Real.cos θ :=
    mul_nonneg hβ (sin4_cos_integral_nonneg hβ)
  linarith [hibp, hlhs, hrhs]

/-- **Sharp Global Osterwalder–Seiler Character-Ratio Bound**:
    for every `β ≥ 0`, `osRatio β = I₂(β) / I₁(β) ≤ β / 4`. -/
theorem osRatio_le_quarter_beta {β : ℝ} (hβ : 0 ≤ β) :
    osRatio β ≤ β / 4 := by
  rw [osRatio_eq_sin4_ratio]
  have hJ2 : 0 < sinMoment 2 β := sinMoment_two_pos β
  have hrat : sinMoment 4 β / sinMoment 2 β ≤ 3 / 4 := by
    rw [div_le_iff₀ hJ2]
    linarith [four_mul_sinMoment4_le_three_mul_sinMoment2 hβ]
  have hcoeff : 0 ≤ β / 3 := by linarith
  calc (β / 3) * (sinMoment 4 β / sinMoment 2 β)
      ≤ (β / 3) * (3 / 4) := mul_le_mul_of_nonneg_left hrat hcoeff
    _ = β / 4 := by ring

/-! ### 3. Consistent Osterwalder–Seiler threshold `β₀_OS(a)` and mass gap `osGap` -/

/-- Explicit strong-coupling threshold from the 4D plaquette animal bound `80^(n-1)`
    and the Osterwalder–Seiler bound `osRatio β ≤ β / 4`:
    `beta0OS a = 1 / (20 * exp a)` (`beta0OS 0 = 0.05` exactly). -/
noncomputable def beta0OS (a : ℝ) : ℝ :=
  1 / (20 * Real.exp a)

theorem beta0OS_pos (a : ℝ) : 0 < beta0OS a := by
  unfold beta0OS; positivity

theorem beta0OS_zero_eq : beta0OS 0 = 1 / 20 := by
  unfold beta0OS; norm_num

/-- Whenever `0 ≤ β < beta0OS a`, the exact KP threshold
    `80 * (osRatio β * exp a) < 1` holds. -/
theorem os_kp_criterion_of_lt_beta0OS {a β : ℝ} (hβ_nn : 0 ≤ β) (hβ_lt : β < beta0OS a) :
    80 * (osRatio β * Real.exp a) < 1 := by
  unfold beta0OS at hβ_lt
  have hden : 0 < 20 * Real.exp a := by positivity
  have h20 : 20 * β * Real.exp a < 1 := by
    have := mul_lt_mul_of_pos_right hβ_lt hden
    rw [one_div_mul_cancel hden.ne'] at this
    linarith
  have hle : osRatio β ≤ β / 4 := osRatio_le_quarter_beta hβ_nn
  have hexp_pos : 0 < Real.exp a := Real.exp_pos a
  calc 80 * (osRatio β * Real.exp a)
      ≤ 80 * ((β / 4) * Real.exp a) := by nlinarith
    _ = 20 * β * Real.exp a := by ring
    _ < 1 := h20

/-- **Consistent Osterwalder–Seiler mass gap**, recomputed directly from `r = osRatio β`
    (not from the unsharpened Mayer `exp β - 1`):
    `osGap β a = -log (80 * (osRatio β * exp a))`.

    Note: `osGap β a → 0` as `β → beta0OS a⁻`, and `osGap β a → +∞` as `β → 0⁺`.
    The theorem gives a strictly positive gap for every `0 < β < beta0OS a`
    and makes no claim at or above `beta0OS a`. -/
noncomputable def osGap (β a : ℝ) : ℝ :=
  -Real.log (80 * (osRatio β * Real.exp a))

/-- Strictly positive gap for every `0 < β < beta0OS a`. -/
theorem osGap_pos {β a : ℝ} (hβ_pos : 0 < β) (hβ_lt : β < beta0OS a) :
    0 < osGap β a := by
  unfold osGap
  rw [neg_pos]
  have hpos : 0 < 80 * (osRatio β * Real.exp a) := by
    have := osRatio_pos hβ_pos
    positivity
  exact Real.log_neg hpos (os_kp_criterion_of_lt_beta0OS hβ_pos.le hβ_lt)

/-- Explicit analytic lower bound on `osGap β a` from `osRatio β ≤ β / 4`. -/
theorem osGap_ge_neg_log {β a : ℝ} (hβ_pos : 0 < β) :
    -Real.log (20 * β * Real.exp a) ≤ osGap β a := by
  unfold osGap
  have h1 : 0 < 80 * (osRatio β * Real.exp a) := by
    have := osRatio_pos hβ_pos; positivity
  have hle : 80 * (osRatio β * Real.exp a) ≤ 20 * β * Real.exp a := by
    have := osRatio_le_quarter_beta hβ_pos.le
    have := Real.exp_pos a
    nlinarith
  linarith [Real.log_le_log h1 hle]

/-- **Worked midpoint value**: at `a = 0` and `β = beta0OS 0 / 2 = 1 / 40 = 0.025`,
    `osGap (1 / 40) 0 ≥ log 2` (`≈ 0.69315`). -/
theorem osGap_at_half_beta0OS_ge_log_two :
    Real.log 2 ≤ osGap (1 / 40) 0 := by
  have h := osGap_ge_neg_log (β := (1 / 40 : ℝ)) (a := (0 : ℝ)) (by norm_num)
  have heq : (20 * (1 / 40 : ℝ) * Real.exp 0 : ℝ) = (2 : ℝ)⁻¹ := by norm_num
  rw [heq, Real.log_inv, neg_neg] at h
  exact h

/-- **Sharpened SU(2) Osterwalder–Seiler KP-readiness bound**:
    for any `0 ≤ β < beta0OS a` and any finite set `A` of link-connected plaquette
    clusters containing `p₀` with weights `|w S| ≤ (osRatio β) ^ S.card`,
    `∑ S ∈ A, |w S| * exp (a * |S|) ≤ (osRatio β * exp a) / (1 - 80 * osRatio β * exp a)`. -/
theorem su2_os_pinned_sum_le
    (p₀ : Plaquette4D) (A : Finset (Finset Plaquette4D))
    (hA : ∀ S ∈ A, p₀ ∈ S ∧ 1 ≤ S.card ∧ IsConn plaq4DNbrs S)
    (w : Finset Plaquette4D → ℝ) (β a : ℝ) (hβ_pos : 0 < β) (hβ_lt : β < beta0OS a)
    (hw : ∀ S ∈ A, |w S| ≤ (osRatio β) ^ S.card) :
    ∑ S ∈ A, |w S| * Real.exp (a * (S.card : ℝ)) ≤
      (osRatio β * Real.exp a) / (1 - 80 * (osRatio β * Real.exp a)) :=
  kp_pinned_sum_le_of_plaq_bound p₀ A hA w (osRatio β) a
    (osRatio_pos hβ_pos).le hw (os_kp_criterion_of_lt_beta0OS hβ_pos.le hβ_lt)

end LatticeGauge.OsterwalderSeilerBound
