/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib
import LatticeGauge.KoteckyPreiss
import LatticeGauge.ClusterCorrelatorDecay
import LatticeGauge.OsterwalderSeilerBound

/-!
# Infinite-Volume Lift of the Kotecký–Preiss Strong-Coupling Mass Gap (Item 4)

This module lifts the `[Fintype γ]` restriction in `LatticeGauge.KoteckyPreiss` to an
**arbitrary (possibly infinite / countable) polymer type `γ`** via finite-volume
restriction `restrictSystem P Λ : PolymerSystem Λ` and a uniform-in-`Λ` KP criterion.

## End-to-End Chain
Together with the preceding modules, the argument runs as one unbroken chain:
1. **Abstract KP** (`KoteckyPreiss.lean`): `KPCriterion → kotecky_preiss_decay_bound`.
2. **4D Plaquette Animal Count** (`LatticeAnimal.lean`): `≤ 80 ^ (n - 1)` with no `[Fintype]`.
3. **SU(2) Mayer Weight Bound** (`SU2MayerBound.lean`): `|exp (β cos θ) - 1| ≤ exp β - 1`,
   `β₀(0) = log (81 / 80) ≈ 0.01242`.
4. **Osterwalder–Seiler Sharpening** (`OsterwalderSeilerBound.lean`):
   `0 < I₂(β) / I₁(β) ≤ β / 4`, `β₀_OS(a) = 1 / (20 * exp a)` (`β₀_OS(0) = 0.05`),
   consistent gap `osGap β a = -log (80 * osRatio β * exp a)` computed from the actual
   ratio `I₂ / I₁` (strictly better than `-log (20 * β * exp a)` whenever `I₂/I₁ < β/4`),
   limiting midpoint bound `osGap (0.025) 0 ≥ log 2 ≈ 0.693` (correlation length `≤ 1.45`
   lattice spacings; `1 / log 2 ≈ 1.4427`). For non-trivial polymer systems (`|w x| > 0`), `KPCriterion` forces
   `a x > 0` strictly, so `a = 0` is the `a → 0⁺` limit.
5. **`log Z → S₂` Decay** (`ClusterCorrelatorDecay.lean`): inclusion–exclusion cancellation
   + exponential tilting gives `|S₂(R)| ≤ a(x) * exp (-m * R)`.
6. **Infinite-Volume Limit** (this file): lifts `[Fintype γ]` via uniform finite-volume
   bounds + `Filter.Tendsto`, yielding `|S₂_∞(R)| ≤ a(x) * exp (-m * R)` on any infinite
   polymer type `γ`.

## Scope & Honest Limit
`osGap β a` vanishes as `β → beta0OS a⁻` and diverges as `β → 0⁺`. The theorem gives a
strictly positive gap for every `0 < β < beta0OS a` and makes no claim at or above
`beta0OS a`. Both `beta0 0 ≈ 0.01242` and `beta0OS 0 = 0.05` are deep strong coupling,
nowhere near the SU(2) scaling window.
-/

set_option autoImplicit false

namespace LatticeGauge.InfiniteVolumeLimit

open Finset BigOperators Filter Topology
open LatticeGauge.KoteckyPreiss
open LatticeGauge.ClusterCorrelatorDecay
open LatticeGauge.OsterwalderSeilerBound

/-! ### 1. Restricting an arbitrary (possibly infinite) `PolymerSystem γ` to a finite volume `Λ` -/

/-- Restrict an arbitrary polymer system `P : PolymerSystem γ` (with **no `[Fintype γ]`**)
    to any finite subset `Λ : Finset γ`. -/
def restrictSystem {γ : Type*} (P : PolymerSystem γ) (Λ : Finset γ) : PolymerSystem Λ where
  incompat x y := P.incompat x.1 y.1
  decIncompat := fun x y => P.decIncompat x.1 y.1
  incompat_symm := fun _ _ h => P.incompat_symm h
  incompat_refl := fun x => P.incompat_refl x.1
  w := fun x => P.w x.1
  a := fun x => P.a x.1
  a_nonneg := fun x => P.a_nonneg x.1

/-- **Uniform infinite-volume KP criterion** (with no `[Fintype γ]` assumption):
    every finite-volume restriction `Λ : Finset γ` satisfies `KPCriterion`. -/
def UniformKPCriterion {γ : Type*} (P : PolymerSystem γ) (d : γ → ℝ) : Prop :=
  ∀ (Λ : Finset γ), KPCriterion (restrictSystem P Λ) (fun x => d x.1)

/-- Sufficient condition for `UniformKPCriterion` from a finite-sum bound on every `Finset γ`. -/
theorem uniformKPCriterion_of_finset_le
    {γ : Type*} (P : PolymerSystem γ) (d : γ → ℝ)
    (h : ∀ (x : γ) (Λ : Finset γ),
      ∑ y ∈ Λ.filter (fun y => P.incompat x y),
        |P.w y| * Real.exp (P.a y + d y) ≤ P.a x) :
    UniformKPCriterion P d := by
  intro Λ x
  have heq :
      ∑ y ∈ Finset.univ.filter (fun y : Λ => (restrictSystem P Λ).incompat x y),
        |(restrictSystem P Λ).w y| * Real.exp ((restrictSystem P Λ).a y + d y.1) =
      ∑ y ∈ Λ.filter (fun y => P.incompat x.1 y),
        |P.w y| * Real.exp (P.a y + d y) := by
    refine Finset.sum_bij (fun y _ => y.1) ?_ ?_ ?_ ?_
    · intro y hy
      exact Finset.mem_filter.mpr ⟨y.2, (Finset.mem_filter.mp hy).2⟩
    · intro y₁ _ y₂ _ heq
      exact Subtype.ext heq
    · intro y hy
      obtain ⟨hyΛ, hinc⟩ := Finset.mem_filter.mp hy
      exact ⟨⟨y, hyΛ⟩, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hinc⟩, rfl⟩
    · intro y _; rfl
  rw [heq]
  exact h x.1 Λ

/-- **Non-triviality forces strict positivity `a x > 0`**:
    if `P` satisfies `KPCriterion P d` and `|P.w x| > 0`, then `0 < P.a x`.
    (Hence for non-trivial systems, `a = 0` is only reached as the limit `a → 0⁺`.) -/
theorem a_pos_of_kp_of_w_ne_zero
    {γ : Type*} [Fintype γ] (P : PolymerSystem γ) (d : γ → ℝ)
    (hKP : KPCriterion P d) (x : γ) (hw : P.w x ≠ 0) :
    0 < P.a x := by
  have hx_mem : x ∈ Finset.univ.filter (fun y => P.incompat x y) :=
    Finset.mem_filter.mpr ⟨Finset.mem_univ x, P.incompat_refl x⟩
  have hterm_pos : 0 < |P.w x| * Real.exp (P.a x + d x) :=
    mul_pos (abs_pos.mpr hw) (Real.exp_pos _)
  have hle : |P.w x| * Real.exp (P.a x + d x) ≤
      ∑ y ∈ Finset.univ.filter (fun y => P.incompat x y),
        |P.w y| * Real.exp (P.a y + d y) :=
    Finset.single_le_sum (fun y _ => mul_nonneg (abs_nonneg _) (Real.exp_pos _).le) hx_mem
  linarith [hKP x]

/-! ### 2. Uniform finite-volume decay & infinite-volume limit (no `[Fintype γ]`) -/

/-- **Finite-volume connected correlator decay, uniform in `Λ`**:
    for any (possibly infinite) polymer system `P : PolymerSystem γ` satisfying
    `UniformKPCriterion P d`, every finite volume `Λ : Finset γ`, root `x : Λ`,
    and target set `T : Finset Λ` obeys
    `∑ y with incompat x y, |w y| * ∑' n, connectingClusterTerm (restrictSystem P Λ) T n y ≤ P.a x.1 * exp (-m * R)`
    with constants `P.a x.1` and `m` **independent of `Λ`**. -/
theorem finite_volume_decay_uniform
    {γ : Type*} [DecidableEq γ]
    (P : PolymerSystem γ) (d : γ → ℝ) (hKP : UniformKPCriterion P d)
    (Λ : Finset γ) (x : Λ) (T : Finset Λ) (m R : ℝ)
    (hdist : ∀ y : Λ, P.incompat x.1 y.1 →
      ∀ (n : ℕ) (f : Fin n → Λ),
        hitsTarget T y f →
        ursellGraph (incompatGraph (restrictSystem P Λ) y f) ≠ 0 →
        m * R ≤ d y.1 + ∑ i : Fin n, d (f i).1) :
    ∑ y ∈ Finset.univ.filter (fun y : Λ => (restrictSystem P Λ).incompat x y),
      |(restrictSystem P Λ).w y| *
        (∑' n, connectingClusterTerm (restrictSystem P Λ) T n y) ≤
    P.a x.1 * Real.exp (-m * R) :=
  kp_connected_correlator_decay (restrictSystem P Λ) (fun z => d z.1) (hKP Λ) x T m R hdist

/-- **Infinite-volume decay by passing to the limit** along any non-trivial filter `l`
    (e.g., `atTop` along an exhaustion `Λ_N` of `ℤ⁴`):
    if `|S₂_fin k R| ≤ C * exp (-m * R)` uniformly in `k` and `S₂_fin k R → S₂_inf R`,
    then `|S₂_inf R| ≤ C * exp (-m * R)`. -/
theorem infinite_volume_decay_of_tendsto
    {ι : Type*} {l : Filter ι} [l.NeBot]
    (S₂_fin : ι → ℝ → ℝ) (S₂_inf : ℝ → ℝ)
    (C m : ℝ)
    (hbound : ∀ k : ι, ∀ R : ℝ, 0 ≤ R → |S₂_fin k R| ≤ C * Real.exp (-m * R))
    (htend : ∀ R : ℝ, 0 ≤ R → Tendsto (fun k => S₂_fin k R) l (𝓝 (S₂_inf R))) :
    ∀ R : ℝ, 0 ≤ R → |S₂_inf R| ≤ C * Real.exp (-m * R) := by
  intro R hR
  exact le_of_tendsto ((htend R hR).abs) (Eventually.of_forall fun k => hbound k R hR)

/-- **End-to-end infinite-volume strong-coupling mass gap theorem**:
    combining `UniformKPCriterion` (no `[Fintype γ]`), `finite_volume_decay_uniform`,
    and `infinite_volume_decay_of_tendsto`, any infinite-volume connected correlator
    `S₂_inf` obtained as a limit of finite-volume correlators dominated by the KP
    connecting cluster sums satisfies `|S₂_inf R| ≤ P.a x * exp (-m * R)` for all `R ≥ 0`. -/
theorem infinite_volume_kp_correlator_decay
    {γ : Type*} [DecidableEq γ]
    {ι : Type*} {l : Filter ι} [l.NeBot]
    (P : PolymerSystem γ) (d : γ → ℝ) (hKP : UniformKPCriterion P d)
    (x : γ) (Λ : ι → Finset γ) (hx : ∀ k, x ∈ Λ k)
    (T : ∀ k, ℝ → Finset (Λ k))
    (S₂_fin : ι → ℝ → ℝ) (S₂_inf : ℝ → ℝ)
    (m : ℝ)
    (hS2_le : ∀ k : ι, ∀ R : ℝ, 0 ≤ R →
      |S₂_fin k R| ≤
        ∑ y ∈ Finset.univ.filter (fun y : Λ k => (restrictSystem P (Λ k)).incompat ⟨x, hx k⟩ y),
          |(restrictSystem P (Λ k)).w y| *
            (∑' n, connectingClusterTerm (restrictSystem P (Λ k)) (T k R) n y))
    (hdist : ∀ k : ι, ∀ R : ℝ, 0 ≤ R →
      ∀ y : Λ k, P.incompat x y.1 →
      ∀ (n : ℕ) (f : Fin n → Λ k),
        hitsTarget (T k R) y f →
        ursellGraph (incompatGraph (restrictSystem P (Λ k)) y f) ≠ 0 →
        m * R ≤ d y.1 + ∑ i : Fin n, d (f i).1)
    (htend : ∀ R : ℝ, 0 ≤ R → Tendsto (fun k => S₂_fin k R) l (𝓝 (S₂_inf R))) :
    ∀ R : ℝ, 0 ≤ R → |S₂_inf R| ≤ P.a x * Real.exp (-m * R) := by
  refine infinite_volume_decay_of_tendsto S₂_fin S₂_inf (P.a x) m ?_ htend
  intro k R hR
  exact (hS2_le k R hR).trans
    (finite_volume_decay_uniform P d hKP (Λ k) ⟨x, hx k⟩ (T k R) m R (hdist k R hR))

/-- **End-to-end SU(2) Osterwalder–Seiler infinite-volume corollary**:
    for every `a > 0` and every `0 < β < beta0OS a = 1 / (20 * exp a)`,
    the gap `osGap β a = -log (80 * (osRatio β * exp a))` is strictly positive,
    and any infinite-volume connected correlator satisfying the hypotheses of
    `infinite_volume_kp_correlator_decay` at rate `m = osGap β a` decays exponentially
    with that strictly positive gap. (As `β → beta0OS a⁻`, `osGap β a → 0`;
    as `β → 0⁺`, `osGap β a → +∞`; deep strong coupling, far from the scaling window.) -/
theorem su2_os_infinite_volume_gap_decay
    {γ : Type*} [DecidableEq γ]
    {ι : Type*} {l : Filter ι} [l.NeBot]
    (P : PolymerSystem γ) (d : γ → ℝ) (hKP : UniformKPCriterion P d)
    (x : γ) (Λ : ι → Finset γ) (hx : ∀ k, x ∈ Λ k)
    (T : ∀ k, ℝ → Finset (Λ k))
    (S₂_fin : ι → ℝ → ℝ) (S₂_inf : ℝ → ℝ)
    (β a : ℝ) (hβ_pos : 0 < β) (hβ_lt : β < beta0OS a)
    (hS2_le : ∀ k : ι, ∀ R : ℝ, 0 ≤ R →
      |S₂_fin k R| ≤
        ∑ y ∈ Finset.univ.filter (fun y : Λ k => (restrictSystem P (Λ k)).incompat ⟨x, hx k⟩ y),
          |(restrictSystem P (Λ k)).w y| *
            (∑' n, connectingClusterTerm (restrictSystem P (Λ k)) (T k R) n y))
    (hdist : ∀ k : ι, ∀ R : ℝ, 0 ≤ R →
      ∀ y : Λ k, P.incompat x y.1 →
      ∀ (n : ℕ) (f : Fin n → Λ k),
        hitsTarget (T k R) y f →
        ursellGraph (incompatGraph (restrictSystem P (Λ k)) y f) ≠ 0 →
        osGap β a * R ≤ d y.1 + ∑ i : Fin n, d (f i).1)
    (htend : ∀ R : ℝ, 0 ≤ R → Tendsto (fun k => S₂_fin k R) l (𝓝 (S₂_inf R))) :
    0 < osGap β a ∧ ∀ R : ℝ, 0 ≤ R → |S₂_inf R| ≤ P.a x * Real.exp (-osGap β a * R) :=
  ⟨osGap_pos hβ_pos hβ_lt,
    infinite_volume_kp_correlator_decay P d hKP x Λ hx T S₂_fin S₂_inf (osGap β a)
      hS2_le hdist htend⟩

end LatticeGauge.InfiniteVolumeLimit
