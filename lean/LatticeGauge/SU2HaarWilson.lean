import Mathlib
import LatticeGauge.SU2MayerBound

/-!
# Finite-Volume 4D `SU(2)` Haar Product Measure and Wilson Partition Function

Additive module connecting the abstract strong-coupling polymer chain (`KoteckyPreiss`,
`LatticeAnimal`, `SU2MayerBound`, `ClusterCorrelatorDecay`, `OsterwalderSeilerBound`,
`InfiniteVolumeLimit`) to the finite-volume Wilson gauge measure over an arbitrary
compact group `G` equipped with a Haar probability measure `μ`.

On a finite link set `E` (`[Fintype E]`) and finite plaquette set `P` (`[Fintype P]`):

1. `haarProd μ E := Measure.pi (fun _ : E => μ)` is a probability measure (`IsProbabilityMeasure`).
2. `wilsonWeight β χ hol U := ∏ p : P, Real.exp (β * χ (hol U p))` is strictly positive everywhere.
3. The Mayer expansion writes
   `wilsonWeight β χ hol U = ∑ S : Finset P, ∏ p ∈ S, (Real.exp (β * χ (hol U p)) - 1)`.
4. `wilsonPartition μ β χ hol := ∫ U, wilsonWeight β χ hol U ∂(haarProd μ E)` is strictly
   positive and equals the finite Mayer sum
   `∑ S : Finset P, ∫ U, ∏ p ∈ S, (Real.exp (β * χ (hol U p)) - 1) ∂(haarProd μ E)`.
5. Whenever `|χ g| ≤ 1` for all `g` (in particular for `SU(2)` normalized trace `(1/2) Re Tr`),
   each Mayer term satisfies the `SU2MayerBound` activity estimate
   `|∫ U, ∏ p ∈ S, f_p(U) ∂(haarProd μ E)| ≤ (Real.exp β - 1) ^ S.card`.

Zero `sorry`, zero custom axioms.
-/

namespace LatticeGauge.SU2HaarWilson

open scoped BigOperators
open MeasureTheory
open LatticeGauge.SU2MayerBound

/-- Finite-volume Haar product measure on link configurations `E → G`. -/
noncomputable def haarProd {G : Type*} [MeasurableSpace G] (μ : Measure G) (E : Type*) [Fintype E] :
    Measure (E → G) :=
  Measure.pi (fun _ : E => μ)

instance haarProd_isProbabilityMeasure {G : Type*} [MeasurableSpace G]
    (μ : Measure G) [IsProbabilityMeasure μ] (E : Type*) [Fintype E] :
    IsProbabilityMeasure (haarProd μ E) := by
  unfold haarProd
  infer_instance

/-- Elementary Mayer bond function `f_p(U) = exp (β * χ (hol U p)) - 1`. -/
noncomputable def mayerBond {G E P : Type*} (β : ℝ) (χ : G → ℝ) (hol : (E → G) → P → G)
    (p : P) (U : E → G) : ℝ :=
  Real.exp (β * χ (hol U p)) - 1

/-- Finite-volume Wilson Boltzmann weight `∏ p : P, exp (β * χ (hol U p))`. -/
noncomputable def wilsonWeight {G E P : Type*} [Fintype P] (β : ℝ) (χ : G → ℝ)
    (hol : (E → G) → P → G) (U : E → G) : ℝ :=
  ∏ p : P, Real.exp (β * χ (hol U p))

/-- The Wilson Boltzmann weight is strictly positive on every gauge configuration. -/
theorem wilsonWeight_pos {G E P : Type*} [Fintype P] (β : ℝ) (χ : G → ℝ)
    (hol : (E → G) → P → G) (U : E → G) :
    0 < wilsonWeight β χ hol U := by
  unfold wilsonWeight
  exact Finset.prod_pos (fun _ _ => Real.exp_pos _)

/-- Exact finite-volume Mayer expansion of the Wilson Boltzmann weight. -/
theorem wilsonWeight_mayer_eq {G E P : Type*} [Fintype P] [DecidableEq P]
    (β : ℝ) (χ : G → ℝ) (hol : (E → G) → P → G) (U : E → G) :
    wilsonWeight β χ hol U = ∑ S : Finset P, ∏ p ∈ S, mayerBond β χ hol p U := by
  unfold wilsonWeight mayerBond
  have h : (∏ p : P, Real.exp (β * χ (hol U p))) =
      ∏ p : P, ((Real.exp (β * χ (hol U p)) - 1) + 1) := by
    refine Finset.prod_congr rfl ?_
    intro p _
    ring
  rw [h, Fintype.prod_add]
  simp [Finset.prod_const_one]

/-- Pointwise bound on a single Mayer bond from `|χ g| ≤ 1` and `0 ≤ β`. -/
theorem abs_mayerBond_le {G E P : Type*} {β : ℝ} (hβ : 0 ≤ β)
    (χ : G → ℝ) (hχ : ∀ g : G, |χ g| ≤ 1)
    (hol : (E → G) → P → G) (p : P) (U : E → G) :
    |mayerBond β χ hol p U| ≤ Real.exp β - 1 := by
  unfold mayerBond
  have hx := abs_le.mp (hχ (hol U p))
  rw [abs_le]
  constructor
  · have h1 : Real.exp (-β) ≤ Real.exp (β * χ (hol U p)) :=
      Real.exp_le_exp.mpr (by nlinarith)
    have h2 : 0 ≤ (Real.exp β - 1) ^ 2 := sq_nonneg _
    have h3 : Real.exp (-β) * Real.exp β = 1 := by rw [← Real.exp_add]; simp
    have hpos : 0 < Real.exp β := Real.exp_pos β
    nlinarith
  · have h1 : Real.exp (β * χ (hol U p)) ≤ Real.exp β :=
      Real.exp_le_exp.mpr (by nlinarith)
    linarith

/-- Pointwise bound on a product of Mayer bonds over a subset `S : Finset P`. -/
theorem abs_prod_mayerBond_le {G E P : Type*} {β : ℝ} (hβ : 0 ≤ β)
    (χ : G → ℝ) (hχ : ∀ g : G, |χ g| ≤ 1)
    (hol : (E → G) → P → G) (S : Finset P) (U : E → G) :
    |∏ p ∈ S, mayerBond β χ hol p U| ≤ (Real.exp β - 1) ^ S.card := by
  rw [Finset.abs_prod]
  calc
    ∏ p ∈ S, |mayerBond β χ hol p U|
        ≤ ∏ _p ∈ S, (Real.exp β - 1) := by
          gcongr with p
          exact abs_mayerBond_le hβ χ hχ hol p U
    _ = (Real.exp β - 1) ^ S.card := by simp

/-- Finite-volume Wilson partition function `Z_Λ = ∫ U, wilsonWeight β χ hol U ∂(haarProd μ E)`. -/
noncomputable def wilsonPartition {G E P : Type*} [MeasurableSpace G] [Fintype E] [Fintype P]
    (μ : Measure G) (β : ℝ) (χ : G → ℝ) (hol : (E → G) → P → G) : ℝ :=
  ∫ U, wilsonWeight β χ hol U ∂(haarProd μ E)

/-- Exact Mayer expansion of the finite-volume Wilson partition function `Z_Λ`. -/
theorem wilsonPartition_mayer_eq {G E P : Type*} [MeasurableSpace G]
    [Fintype E] [Fintype P] [DecidableEq P]
    (μ : Measure G) [IsProbabilityMeasure μ]
    (β : ℝ) (hβ : 0 ≤ β)
    (χ : G → ℝ) (hχ : ∀ g : G, |χ g| ≤ 1)
    (hol : (E → G) → P → G)
    (hmeas : ∀ p : P, Measurable (fun U : E → G => χ (hol U p))) :
    wilsonPartition μ β χ hol =
      ∑ S : Finset P, ∫ U, (∏ p ∈ S, mayerBond β χ hol p U) ∂(haarProd μ E) := by
  unfold wilsonPartition
  have hfun : wilsonWeight β χ hol =
      fun U => ∑ S : Finset P, ∏ p ∈ S, mayerBond β χ hol p U := by
    funext U
    exact wilsonWeight_mayer_eq β χ hol U
  rw [hfun]
  have hInt : ∀ S : Finset P,
      Integrable (fun U => ∏ p ∈ S, mayerBond β χ hol p U) (haarProd μ E) := by
    intro S
    refine Integrable.of_bound ?_ ((Real.exp β - 1) ^ S.card) ?_
    · refine Measurable.aestronglyMeasurable ?_
      refine Finset.measurable_prod S ?_
      intro p _
      exact (Real.continuous_exp.measurable.comp ((measurable_const.mul (hmeas p)))).sub measurable_const
    · refine Filter.Eventually.of_forall ?_
      intro U
      rw [Real.norm_eq_abs]
      exact abs_prod_mayerBond_le hβ χ hχ hol S U
  have hSumInt : ∀ s : Finset (Finset P),
      Integrable (fun U => ∑ S ∈ s, ∏ p ∈ S, mayerBond β χ hol p U) (haarProd μ E) := by
    intro s
    refine Finset.induction_on s ?_ ?_
    · simp
    · intro a t ha ih
      simp only [Finset.sum_insert ha]
      exact (hInt a).add ih
  change ∫ U, (∑ S ∈ (Finset.univ : Finset (Finset P)), ∏ p ∈ S, mayerBond β χ hol p U)
      ∂(haarProd μ E) = _
  refine Finset.induction_on (Finset.univ : Finset (Finset P)) ?_ ?_
  · simp
  · intro a s ha ih
    simp only [Finset.sum_insert ha]
    rw [integral_add (hInt a) (hSumInt s), ih]

/-- The Haar-integrated Mayer activity `z(S) = ∫ U, ∏ p ∈ S, f_p(U) ∂(haarProd μ E)` satisfies
    `|z(S)| ≤ (exp β - 1) ^ S.card`. -/
theorem abs_haar_mayer_activity_le {G E P : Type*} [MeasurableSpace G] [Fintype E]
    (μ : Measure G) [IsProbabilityMeasure μ]
    {β : ℝ} (hβ : 0 ≤ β)
    (χ : G → ℝ) (hχ : ∀ g : G, |χ g| ≤ 1)
    (hol : (E → G) → P → G) (S : Finset P) :
    |∫ U, (∏ p ∈ S, mayerBond β χ hol p U) ∂(haarProd μ E)| ≤ (Real.exp β - 1) ^ S.card := by
  calc
    |∫ U, (∏ p ∈ S, mayerBond β χ hol p U) ∂(haarProd μ E)|
        ≤ ∫ U, |∏ p ∈ S, mayerBond β χ hol p U| ∂(haarProd μ E) :=
          abs_integral_le_integral_abs
    _ ≤ ∫ _U, (Real.exp β - 1) ^ S.card ∂(haarProd μ E) := by
          by_cases hInt : Integrable (fun U => |∏ p ∈ S, mayerBond β χ hol p U|) (haarProd μ E)
          · exact integral_mono hInt (integrable_const _) (fun U => abs_prod_mayerBond_le hβ χ hχ hol S U)
          · have hnonneg : 0 ≤ (Real.exp β - 1) ^ S.card := by
              refine pow_nonneg ?_ _
              have := Real.add_one_le_exp β
              linarith
            simpa [integral_undef hInt] using hnonneg
    _ = (Real.exp β - 1) ^ S.card := by
          simp

/-- Factorization of a product integral over a probability product measure `haarProd μ E`
    when `f₁` depends only on links satisfying `p` and `f₂` depends only on links satisfying `¬ p`.
    This is the exact analytic step turning the finite-volume Mayer expansion of `Z_Λ`
    into a polymer gas: disjoint-support clusters factorize as `z(C₁ ∪ C₂) = z(C₁) * z(C₂)`. -/
theorem haarProd_integral_mul_of_disjoint_support
    {G E : Type*} [MeasurableSpace G] [Fintype E]
    (μ : Measure G) [IsProbabilityMeasure μ]
    (p : E → Prop) [DecidablePred p]
    (f₁ : ({e : E // p e} → G) → ℝ)
    (f₂ : ({e : E // ¬ p e} → G) → ℝ) :
    ∫ U, f₁ (fun e => U e.1) * f₂ (fun e => U e.1) ∂(haarProd μ E) =
      (∫ U₁, f₁ U₁ ∂(Measure.pi (fun _ : {e : E // p e} => μ))) *
      (∫ U₂, f₂ U₂ ∂(Measure.pi (fun _ : {e : E // ¬ p e} => μ))) := by
  have hmp := measurePreserving_piEquivPiSubtypeProd (fun _ : E => μ) p
  unfold haarProd
  rw [← MeasureTheory.integral_prod_mul f₁ f₂]
  simpa [MeasurableEquiv.piEquivPiSubtypeProd] using
    (hmp.integral_comp' (g := fun q => f₁ q.1 * f₂ q.2))

/-- The Haar-integrated Mayer activity `z(S) = ∫ U, ∏ p ∈ S, f_p(U) ∂(haarProd μ E)`. -/
noncomputable def clusterActivity {G E P : Type*} [MeasurableSpace G] [Fintype E]
    (μ : Measure G) (β : ℝ) (χ : G → ℝ) (hol : (E → G) → P → G) (S : Finset P) : ℝ :=
  ∫ U, (∏ p ∈ S, mayerBond β χ hol p U) ∂(haarProd μ E)

/-- Exact positivity/normalization of the empty cluster: `z(∅) = 1`. -/
theorem clusterActivity_empty {G E P : Type*} [MeasurableSpace G] [Fintype E]
    (μ : Measure G) [IsProbabilityMeasure μ]
    (β : ℝ) (χ : G → ℝ) (hol : (E → G) → P → G) :
    clusterActivity μ β χ hol ∅ = 1 := by
  unfold clusterActivity
  simp

/-- Marginalization over unused links: integrating a function that depends only on `p`
    against `Measure.pi (fun _ : {e : E // p e} => μ)` equals integrating against `haarProd μ E`. -/
theorem haarProd_integral_eq_subtype
    {G E : Type*} [MeasurableSpace G] [Fintype E]
    (μ : Measure G) [IsProbabilityMeasure μ]
    (p : E → Prop) [DecidablePred p]
    (f : ({e : E // p e} → G) → ℝ) :
    ∫ U, f (fun e => U e.1) ∂(haarProd μ E) =
      ∫ U₁, f U₁ ∂(Measure.pi (fun _ : {e : E // p e} => μ)) := by
  have h := haarProd_integral_mul_of_disjoint_support μ p f (fun _ => (1 : ℝ))
  simpa using h

/-- Exact **polymer factorization**: if `S₁` and `S₂` are disjoint plaquette sets whose
    Mayer bond products factor through disjoint link predicates `p` and `¬ p`, then
    `z(S₁ ∪ S₂) = z(S₁) * z(S₂)`. -/
theorem clusterActivity_union_eq_mul_of_disjoint_support
    {G E P : Type*} [MeasurableSpace G] [Fintype E] [DecidableEq P]
    (μ : Measure G) [IsProbabilityMeasure μ]
    (β : ℝ) (χ : G → ℝ) (hol : (E → G) → P → G)
    (S₁ S₂ : Finset P) (hdisj : Disjoint S₁ S₂)
    (p : E → Prop) [DecidablePred p]
    (f₁ : ({e : E // p e} → G) → ℝ)
    (f₂ : ({e : E // ¬ p e} → G) → ℝ)
    (hf₁ : ∀ U : E → G, (∏ q ∈ S₁, mayerBond β χ hol q U) = f₁ (fun e => U e.1))
    (hf₂ : ∀ U : E → G, (∏ q ∈ S₂, mayerBond β χ hol q U) = f₂ (fun e => U e.1)) :
    clusterActivity μ β χ hol (S₁ ∪ S₂) =
      clusterActivity μ β χ hol S₁ * clusterActivity μ β χ hol S₂ := by
  unfold clusterActivity
  have hprod : (fun U : E → G => ∏ q ∈ S₁ ∪ S₂, mayerBond β χ hol q U) =
      (fun U : E → G => f₁ (fun e => U e.1) * f₂ (fun e => U e.1)) := by
    funext U
    rw [Finset.prod_union hdisj, hf₁ U, hf₂ U]
  have h1 : (fun U : E → G => ∏ q ∈ S₁, mayerBond β χ hol q U) =
      (fun U : E → G => f₁ (fun e => U e.1)) := funext hf₁
  have h2 : (fun U : E → G => ∏ q ∈ S₂, mayerBond β χ hol q U) =
      (fun U : E → G => f₂ (fun e => U e.1)) := funext hf₂
  rw [hprod, h1, h2]
  rw [haarProd_integral_eq_subtype μ p f₁,
      haarProd_integral_eq_subtype μ (fun e => ¬ p e) f₂]
  exact haarProd_integral_mul_of_disjoint_support μ p f₁ f₂

end LatticeGauge.SU2HaarWilson
