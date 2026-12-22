/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib
import LatticeGauge.LatticeAnimal

/-!
# SU(2) Wilson Mayer Weight Bound & Explicit Strong-Coupling Threshold

This module closes the SU(2) polymer-weight input for `LatticeGauge.LatticeAnimal`
(`80 * r * exp a < 1`) unconditionally using the elementary Mayer expansion of the
SU(2) Wilson plaquette Boltzmann factor `exp (β * cos θ) = 1 + (exp (β * cos θ) - 1)`.

## Main Results
- `su2ClassDensity_integral_eq_one`: the SU(2) Haar class measure
  `(2 / π) * sin² θ` integrates to `1` on `[0, π]`.
- `abs_mayerWeight_le`: for `β ≥ 0`, `|exp (β * cos θ) - 1| ≤ exp β - 1` for all `θ`.
- `one_le_c0`, `c0_le_exp`: the SU(2) character-expansion leading coefficient
  `c₀(β) = ∫₀^π exp (β * cos θ) * (2 / π) * sin² θ dθ` satisfies `1 ≤ c₀(β) ≤ exp β`.
- `abs_charCoeffRaw_le_c0`: `|c_k(β)| ≤ (k + 1) * c₀(β)` for every spin index `k : ℕ`.
- `mayer_expansion_eq`: exact algebraic expansion `∏ p ∈ Λ, (1 + f p ω) = ∑ S ∈ Λ.powerset, ∏ p ∈ S, f p ω`.
- `abs_integral_prod_mayer_le`: on any probability space `(Ω, μ)`,
  `|∫ ω, (∏ p ∈ S, f p ω) ∂μ| ≤ (exp β - 1) ^ S.card`.
- `beta0`, `mayer_kp_criterion_of_lt_beta0`, `su2_mayer_pinned_sum_le`:
  explicit unconditional threshold `β₀(a) = log (1 + 1 / (80 * exp a)) > 0`
  (with `β₀(0) = log (81 / 80) > 0.0124`) where `80 * (exp β - 1) * exp a < 1`
  and the pinned plaquette cluster sum from `LatticeAnimal.kp_pinned_sum_le_of_plaq_bound`
  is bounded by `((exp β - 1) * exp a) / (1 - 80 * (exp β - 1) * exp a)`.

Note: The character-expansion sharpening (replacing `r = exp β - 1` by the Bessel ratio
`I₂(β) / I₁(β)` via Haar orthogonality and closed-surface counting) is not performed here.
-/

set_option autoImplicit false

namespace LatticeGauge.SU2MayerBound

open Finset BigOperators MeasureTheory LatticeGauge.LatticeAnimal

/-! ### 1. Exact SU(2) class measure & normalization -/

/-- The SU(2) Haar class density `(2 / π) * sin² θ` on `[0, π]`. -/
noncomputable def su2ClassDensity (θ : ℝ) : ℝ :=
  (2 / Real.pi) * Real.sin θ ^ 2

theorem su2ClassDensity_nonneg (θ : ℝ) : 0 ≤ su2ClassDensity θ := by
  unfold su2ClassDensity
  exact mul_nonneg (by positivity) (sq_nonneg _)

/-- Exact normalization of the SU(2) Haar class measure:
    `∫ θ in 0..π, (2 / π) * sin² θ = 1`. -/
theorem su2ClassDensity_integral_eq_one :
    ∫ θ in (0 : ℝ)..Real.pi, su2ClassDensity θ = 1 := by
  unfold su2ClassDensity
  rw [intervalIntegral.integral_const_mul, integral_sin_sq]
  have hpi : Real.pi ≠ 0 := Real.pi_pos.ne'
  simp [Real.sin_pi, Real.cos_pi]

/-! ### 2. Single-plaquette Mayer weight bound -/

/-- The single-plaquette Mayer perturbation `f_β(θ) = exp (β * cos θ) - 1`. -/
noncomputable def mayerWeight (β θ : ℝ) : ℝ :=
  Real.exp (β * Real.cos θ) - 1

/-- Uniform `L∞` bound on the SU(2) Wilson Mayer weight:
    for `β ≥ 0` and all `θ : ℝ`, `|exp (β * cos θ) - 1| ≤ exp β - 1`. -/
theorem abs_mayerWeight_le {β : ℝ} (hβ : 0 ≤ β) (θ : ℝ) :
    |mayerWeight β θ| ≤ Real.exp β - 1 := by
  unfold mayerWeight
  have hcos_le : Real.cos θ ≤ 1 := Real.cos_le_one θ
  have hcos_ge : -1 ≤ Real.cos θ := Real.neg_one_le_cos θ
  have h1 : Real.exp (β * Real.cos θ) ≤ Real.exp β :=
    Real.exp_le_exp.mpr (by nlinarith)
  have h2 : Real.exp (-β) ≤ Real.exp (β * Real.cos θ) :=
    Real.exp_le_exp.mpr (by nlinarith)
  have hexp_ge : 1 - Real.exp (-β) ≤ Real.exp β - 1 := by
    have hsq : 0 ≤ (Real.exp β - 1) ^ 2 := sq_nonneg _
    have hmul : Real.exp β * Real.exp (-β) = 1 := by
      rw [← Real.exp_add]; simp
    have hpos : 0 < Real.exp β := Real.exp_pos β
    nlinarith
  rw [abs_le]
  constructor <;> linarith

/-! ### 3. Exact `c₀(β)` normalization and character coefficients -/

/-- Leading SU(2) character-expansion coefficient
    `c₀(β) = ∫₀^π exp (β * cos θ) * (2 / π) * sin² θ dθ`. -/
noncomputable def c0 (β : ℝ) : ℝ :=
  ∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * su2ClassDensity θ

/-- For every `β : ℝ`, `1 ≤ c₀(β)` (by the reflection `θ ↦ π - θ` and `cosh x ≥ 1`). -/
theorem one_le_c0 (β : ℝ) : 1 ≤ c0 β := by
  unfold c0
  have hcont : Continuous (fun θ => Real.exp (β * Real.cos θ) * su2ClassDensity θ) := by
    unfold su2ClassDensity; fun_prop
  have hcont' : Continuous (fun θ => Real.exp (-(β * Real.cos θ)) * su2ClassDensity θ) := by
    unfold su2ClassDensity; fun_prop
  have hsymm :
      (∫ θ in (0 : ℝ)..Real.pi, Real.exp (-(β * Real.cos θ)) * su2ClassDensity θ) =
      (∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * su2ClassDensity θ) := by
    have hsub := intervalIntegral.integral_comp_sub_left
      (f := fun θ => Real.exp (β * Real.cos θ) * su2ClassDensity θ) Real.pi (a := 0) (b := Real.pi)
    simp only [sub_self, sub_zero] at hsub
    refine Eq.trans ?_ hsub
    refine intervalIntegral.integral_congr fun θ _ => ?_
    simp [su2ClassDensity, Real.cos_pi_sub, Real.sin_pi_sub]
  have havg :
      (∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * su2ClassDensity θ) =
      ∫ θ in (0 : ℝ)..Real.pi, Real.cosh (β * Real.cos θ) * su2ClassDensity θ := by
    have hadd := intervalIntegral.integral_add
      (μ := volume)
      (hcont.intervalIntegrable (a := 0) (b := Real.pi))
      (hcont'.intervalIntegrable (a := 0) (b := Real.pi))
    have hsum :
        2 * (∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * su2ClassDensity θ) =
        ∫ θ in (0 : ℝ)..Real.pi,
          (Real.exp (β * Real.cos θ) + Real.exp (-(β * Real.cos θ))) * su2ClassDensity θ := by
      have : 2 * (∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * su2ClassDensity θ) =
          (∫ θ in (0 : ℝ)..Real.pi, Real.exp (β * Real.cos θ) * su2ClassDensity θ) +
          (∫ θ in (0 : ℝ)..Real.pi, Real.exp (-(β * Real.cos θ)) * su2ClassDensity θ) := by
        rw [hsymm]; ring
      rw [this, ← hadd]
      refine intervalIntegral.integral_congr fun θ _ => ?_
      ring
    have hcosh : ∀ θ, Real.cosh (β * Real.cos θ) =
        (Real.exp (β * Real.cos θ) + Real.exp (-(β * Real.cos θ))) / 2 := fun θ =>
      Real.cosh_eq _
    have hrhs :
        (∫ θ in (0 : ℝ)..Real.pi, Real.cosh (β * Real.cos θ) * su2ClassDensity θ) =
        (1 / 2) * ∫ θ in (0 : ℝ)..Real.pi,
          (Real.exp (β * Real.cos θ) + Real.exp (-(β * Real.cos θ))) * su2ClassDensity θ := by
      rw [← intervalIntegral.integral_const_mul]
      refine intervalIntegral.integral_congr fun θ _ => ?_
      rw [hcosh]; ring
    linarith
  rw [havg, ← su2ClassDensity_integral_eq_one]
  refine intervalIntegral.integral_mono_on Real.pi_pos.le ?_ ?_ ?_
  · exact (by unfold su2ClassDensity; fun_prop : Continuous su2ClassDensity).intervalIntegrable _ _
  · exact (by unfold su2ClassDensity; fun_prop :
      Continuous (fun θ => Real.cosh (β * Real.cos θ) * su2ClassDensity θ)).intervalIntegrable _ _
  · intro θ _
    have hc : 1 ≤ Real.cosh (β * Real.cos θ) := Real.one_le_cosh _
    have hd : 0 ≤ su2ClassDensity θ := su2ClassDensity_nonneg θ
    nlinarith

theorem c0_pos (β : ℝ) : 0 < c0 β :=
  lt_of_lt_of_le zero_lt_one (one_le_c0 β)

/-- For `β ≥ 0`, `c₀(β) ≤ exp β`. -/
theorem c0_le_exp {β : ℝ} (hβ : 0 ≤ β) : c0 β ≤ Real.exp β := by
  unfold c0
  have h1 : Real.exp β = ∫ θ in (0 : ℝ)..Real.pi, Real.exp β * su2ClassDensity θ := by
    rw [intervalIntegral.integral_const_mul, su2ClassDensity_integral_eq_one, mul_one]
  rw [h1]
  refine intervalIntegral.integral_mono_on Real.pi_pos.le ?_ ?_ ?_
  · exact (by unfold su2ClassDensity; fun_prop :
      Continuous (fun θ => Real.exp (β * Real.cos θ) * su2ClassDensity θ)).intervalIntegrable _ _
  · exact (by unfold su2ClassDensity; fun_prop :
      Continuous (fun θ => Real.exp β * su2ClassDensity θ)).intervalIntegrable _ _
  · intro θ _
    exact mul_le_mul_of_nonneg_right
      (Real.exp_le_exp.mpr (by have := Real.cos_le_one θ; nlinarith))
      (su2ClassDensity_nonneg θ)

/-- Elementary sine-ratio bound: `|sin (n * θ)| ≤ n * |sin θ|` for all `n : ℕ` and `θ : ℝ`. -/
theorem abs_sin_nat_mul_le (n : ℕ) (θ : ℝ) : |Real.sin ((n : ℝ) * θ)| ≤ (n : ℝ) * |Real.sin θ| := by
  induction n with
  | zero => simp
  | succ n ih =>
    push_cast
    rw [add_mul, one_mul, Real.sin_add]
    calc |Real.sin ((n : ℝ) * θ) * Real.cos θ + Real.cos ((n : ℝ) * θ) * Real.sin θ|
        ≤ |Real.sin ((n : ℝ) * θ) * Real.cos θ| + |Real.cos ((n : ℝ) * θ) * Real.sin θ| :=
          abs_add_le _ _
      _ = |Real.sin ((n : ℝ) * θ)| * |Real.cos θ| + |Real.cos ((n : ℝ) * θ)| * |Real.sin θ| := by
          rw [abs_mul, abs_mul]
      _ ≤ |Real.sin ((n : ℝ) * θ)| * 1 + 1 * |Real.sin θ| := by
          apply add_le_add
          · exact mul_le_mul_of_nonneg_left (Real.abs_cos_le_one θ) (abs_nonneg _)
          · exact mul_le_mul_of_nonneg_right (Real.abs_cos_le_one _) (abs_nonneg _)
      _ = |Real.sin ((n : ℝ) * θ)| + |Real.sin θ| := by ring
      _ ≤ (n : ℝ) * |Real.sin θ| + |Real.sin θ| := by linarith
      _ = ((n : ℝ) + 1) * |Real.sin θ| := by ring

/-- Raw SU(2) character-expansion coefficient (avoiding division by `sin θ`):
    `c_k(β) = (2 / π) * ∫₀^π exp (β * cos θ) * sin ((k + 1) * θ) * sin θ dθ`
    (equals `c₀(β)` at `k = 0`, and `(2 (k + 1) / β) * I_{k+1}(β)` for `β > 0`). -/
noncomputable def charCoeffRaw (k : ℕ) (β : ℝ) : ℝ :=
  (2 / Real.pi) * ∫ θ in (0 : ℝ)..Real.pi,
    Real.exp (β * Real.cos θ) * Real.sin (((k + 1 : ℕ) : ℝ) * θ) * Real.sin θ

theorem charCoeffRaw_zero_eq_c0 (β : ℝ) : charCoeffRaw 0 β = c0 β := by
  unfold charCoeffRaw c0 su2ClassDensity
  rw [← intervalIntegral.integral_const_mul]
  refine intervalIntegral.integral_congr fun θ _ => ?_
  simp [sq]
  ring

/-- Uniform coefficient bound from `|χ_{k/2}(θ)| ≤ k + 1`:
    `|charCoeffRaw k β| ≤ (k + 1) * c₀(β)`. -/
theorem abs_charCoeffRaw_le_c0 (k : ℕ) (β : ℝ) :
    |charCoeffRaw k β| ≤ ((k + 1 : ℕ) : ℝ) * c0 β := by
  unfold charCoeffRaw c0 su2ClassDensity
  have hfac : 0 ≤ 2 / Real.pi := by positivity
  rw [abs_mul, abs_of_nonneg hfac]
  calc (2 / Real.pi) * |∫ θ in (0 : ℝ)..Real.pi,
          Real.exp (β * Real.cos θ) * Real.sin (((k + 1 : ℕ) : ℝ) * θ) * Real.sin θ|
      ≤ (2 / Real.pi) * ∫ θ in (0 : ℝ)..Real.pi,
          |Real.exp (β * Real.cos θ) * Real.sin (((k + 1 : ℕ) : ℝ) * θ) * Real.sin θ| := by
        refine mul_le_mul_of_nonneg_left ?_ hfac
        exact intervalIntegral.abs_integral_le_integral_abs Real.pi_pos.le
    _ ≤ (2 / Real.pi) * ∫ θ in (0 : ℝ)..Real.pi,
          ((k + 1 : ℕ) : ℝ) * (Real.exp (β * Real.cos θ) * Real.sin θ ^ 2) := by
        refine mul_le_mul_of_nonneg_left ?_ hfac
        refine intervalIntegral.integral_mono_on Real.pi_pos.le ?_ ?_ ?_
        · have hc : Continuous (fun θ =>
              Real.exp (β * Real.cos θ) * Real.sin (((k + 1 : ℕ) : ℝ) * θ) * Real.sin θ) := by
            continuity
          exact hc.abs.intervalIntegrable _ _
        · have hc : Continuous (fun θ =>
              ((k + 1 : ℕ) : ℝ) * (Real.exp (β * Real.cos θ) * Real.sin θ ^ 2)) := by
            continuity
          exact hc.intervalIntegrable _ _
        · intro θ _
          rw [abs_mul, abs_mul, abs_of_pos (Real.exp_pos _)]
          have hsin := abs_sin_nat_mul_le (k + 1) θ
          calc Real.exp (β * Real.cos θ) * |Real.sin (((k + 1 : ℕ) : ℝ) * θ)| * |Real.sin θ|
              ≤ Real.exp (β * Real.cos θ) * (((k + 1 : ℕ) : ℝ) * |Real.sin θ|) * |Real.sin θ| := by
                apply mul_le_mul_of_nonneg_right
                · exact mul_le_mul_of_nonneg_left hsin (Real.exp_pos _).le
                · exact abs_nonneg _
            _ = ((k + 1 : ℕ) : ℝ) * (Real.exp (β * Real.cos θ) * (|Real.sin θ| * |Real.sin θ|)) := by ring
            _ = ((k + 1 : ℕ) : ℝ) * (Real.exp (β * Real.cos θ) * Real.sin θ ^ 2) := by
                rw [← abs_mul, ← sq, abs_of_nonneg (sq_nonneg _)]
    _ = ((k + 1 : ℕ) : ℝ) * ∫ θ in (0 : ℝ)..Real.pi,
          Real.exp (β * Real.cos θ) * ((2 / Real.pi) * Real.sin θ ^ 2) := by
        rw [intervalIntegral.integral_const_mul, ← mul_assoc, mul_comm (2 / Real.pi),
            mul_assoc, ← intervalIntegral.integral_const_mul]
        congr 1
        refine intervalIntegral.integral_congr fun θ _ => ?_
        ring

/-! ### 4. Finite-volume Mayer expansion and integral polymer weight bound -/

/-- Exact algebraic Mayer expansion on any finite plaquette set `Λ`:
    `∏ p ∈ Λ, (1 + f p ω) = ∑ S ∈ Λ.powerset, ∏ p ∈ S, f p ω`. -/
theorem mayer_expansion_eq {Ω : Type*} (Λ : Finset Plaquette4D)
    (f : Plaquette4D → Ω → ℝ) (ω : Ω) :
    ∏ p ∈ Λ, (1 + f p ω) = ∑ S ∈ Λ.powerset, ∏ p ∈ S, f p ω := by
  simpa [add_comm] using (Finset.prod_add (s := Λ) (f := fun p => f p ω) (g := fun _ => (1 : ℝ)))

/-- On any probability space `(Ω, μ)` (e.g. product SU(2) Haar measure on a finite lattice),
    any product of Mayer weights satisfies `|∫ ω, ∏ p ∈ S, f p ω ∂μ| ≤ (exp β - 1) ^ S.card`. -/
theorem abs_integral_prod_mayer_le
    {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
    (S : Finset Plaquette4D) (f : Plaquette4D → Ω → ℝ) (β : ℝ) (hβ : 0 ≤ β)
    (hf : ∀ p ∈ S, ∀ ω, |f p ω| ≤ Real.exp β - 1) :
    |∫ ω, (∏ p ∈ S, f p ω) ∂μ| ≤ (Real.exp β - 1) ^ S.card := by
  have hr_nn : 0 ≤ Real.exp β - 1 := by
    have := Real.one_le_exp hβ; linarith
  have hpoint : ∀ ω, ‖∏ p ∈ S, f p ω‖ ≤ (Real.exp β - 1) ^ S.card := by
    intro ω
    rw [Real.norm_eq_abs, Finset.abs_prod]
    calc ∏ p ∈ S, |f p ω|
        ≤ ∏ _p ∈ S, (Real.exp β - 1) := by
          induction S using Finset.induction_on with
          | empty => simp
          | @insert a s ha ih =>
            rw [Finset.prod_insert ha, Finset.prod_insert ha]
            have h_a : |f a ω| ≤ Real.exp β - 1 := hf a (Finset.mem_insert_self a s) ω
            have h_s : ∏ p ∈ s, |f p ω| ≤ ∏ _p ∈ s, (Real.exp β - 1) :=
              ih (fun p hp => hf p (Finset.mem_insert_of_mem hp))
            exact mul_le_mul h_a h_s (Finset.prod_nonneg fun _ _ => abs_nonneg _) hr_nn
      _ = (Real.exp β - 1) ^ S.card := by simp
  calc |∫ ω, (∏ p ∈ S, f p ω) ∂μ|
      = ‖∫ ω, (∏ p ∈ S, f p ω) ∂μ‖ := (Real.norm_eq_abs _).symm
    _ ≤ (Real.exp β - 1) ^ S.card * μ.real Set.univ :=
        MeasureTheory.norm_integral_le_of_norm_le_const (Filter.Eventually.of_forall hpoint)
    _ = (Real.exp β - 1) ^ S.card := by simp

/-! ### 5. Closing `80 * r * exp a < 1` with explicit `β₀(a)` -/

/-- Explicit unconditional strong-coupling threshold from the 4D plaquette animal bound `80^(n-1)`
    and the elementary SU(2) Mayer bound `r(β) = exp β - 1`:
    `β₀(a) = log (1 + 1 / (80 * exp a))`. -/
noncomputable def beta0 (a : ℝ) : ℝ :=
  Real.log (1 + 1 / (80 * Real.exp a))

theorem beta0_pos (a : ℝ) : 0 < beta0 a := by
  unfold beta0
  have hpos_div : 0 < 1 / (80 * Real.exp a) := by positivity
  exact Real.log_pos (by linarith)

/-- Whenever `0 ≤ β < β₀(a)`, the exact threshold `80 * ((exp β - 1) * exp a) < 1`
    required by `LatticeAnimal.kp_pinned_sum_le_of_plaq_bound` holds. -/
theorem mayer_kp_criterion_of_lt_beta0 {a β : ℝ} (hβ : β < beta0 a) :
    80 * ((Real.exp β - 1) * Real.exp a) < 1 := by
  unfold beta0 at hβ
  have hpos : 0 < 1 + 1 / (80 * Real.exp a) := by positivity
  have hexp : Real.exp β < 1 + 1 / (80 * Real.exp a) := by
    calc Real.exp β
        < Real.exp (Real.log (1 + 1 / (80 * Real.exp a))) := Real.exp_lt_exp.mpr hβ
      _ = 1 + 1 / (80 * Real.exp a) := Real.exp_log hpos
  have hsub : Real.exp β - 1 < 1 / (80 * Real.exp a) := by linarith
  have hden : 0 < 80 * Real.exp a := by positivity
  have := mul_lt_mul_of_pos_right hsub hden
  rw [one_div_mul_cancel hden.ne'] at this
  linarith

/-- **Unconditional SU(2) Mayer KP-readiness bound**:
    combining `abs_integral_prod_mayer_le` with `LatticeAnimal.kp_pinned_sum_le_of_plaq_bound`,
    for any `0 ≤ β < β₀(a)` and any finite set `A` of link-connected plaquette clusters
    containing `p₀`,
    `∑ S ∈ A, |∫ ∏_{p ∈ S} f p dμ| * exp (a * |S|) ≤ ((exp β - 1) * exp a) / (1 - 80 * (exp β - 1) * exp a)`. -/
theorem su2_mayer_pinned_sum_le
    {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
    (p₀ : Plaquette4D) (A : Finset (Finset Plaquette4D))
    (hA : ∀ S ∈ A, p₀ ∈ S ∧ 1 ≤ S.card ∧ IsConn plaq4DNbrs S)
    (f : Plaquette4D → Ω → ℝ) (β a : ℝ) (hβ_nn : 0 ≤ β) (hβ_lt : β < beta0 a)
    (hf : ∀ S ∈ A, ∀ p ∈ S, ∀ ω, |f p ω| ≤ Real.exp β - 1) :
    ∑ S ∈ A, |∫ ω, (∏ p ∈ S, f p ω) ∂μ| * Real.exp (a * (S.card : ℝ)) ≤
      ((Real.exp β - 1) * Real.exp a) / (1 - 80 * ((Real.exp β - 1) * Real.exp a)) := by
  have hr_nn : 0 ≤ Real.exp β - 1 := by
    have := Real.one_le_exp hβ_nn; linarith
  exact kp_pinned_sum_le_of_plaq_bound p₀ A hA
    (fun S => ∫ ω, (∏ p ∈ S, f p ω) ∂μ)
    (Real.exp β - 1) a hr_nn
    (fun S hS => abs_integral_prod_mayer_le μ S f β hβ_nn (hf S hS))
    (mayer_kp_criterion_of_lt_beta0 hβ_lt)

/-- Concrete numerical check at `a = 0`: `0.0124 < β₀(0) = log (81 / 80)`. -/
theorem beta0_zero_gt : (0.0124 : ℝ) < beta0 0 := by
  unfold beta0
  have h1 : (1 + 1 / (80 * Real.exp 0) : ℝ) = 81 / 80 := by norm_num
  rw [h1, Real.lt_log_iff_exp_lt (by norm_num)]
  have hexp_bound : Real.exp (0.0124 : ℝ) ≤ 1 + 0.0124 + (0.0124 : ℝ) ^ 2 / 2 + (0.0124 : ℝ) ^ 3 := by
    have h := Real.exp_bound (x := (0.0124 : ℝ)) (n := 3) (by norm_num) (by norm_num)
    simp [Finset.sum_range_succ, Nat.factorial] at h
    norm_num at h
    have := (abs_le.mp h).2
    linarith
  linarith

end LatticeGauge.SU2MayerBound
