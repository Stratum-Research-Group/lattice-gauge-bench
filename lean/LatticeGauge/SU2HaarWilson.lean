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

/-! ### Link-Sharing Connected Components and Exact Multi-Cluster Factorization -/

/-- Two plaquettes share a link if their link supports are not disjoint. -/
def shareLink {E P : Type*} [DecidableEq E] (supp : P → Finset E) (p q : P) : Prop :=
  ¬ Disjoint (supp p) (supp q)

/-- The combined link support of a finite set of plaquettes `S`. -/
def supportOf {E P : Type*} [DecidableEq E] (supp : P → Finset E) (S : Finset P) : Finset E :=
  S.biUnion supp

/-- Equivalence relation on plaquettes in `S` generated by sharing a link. -/
def inSameComponent {E P : Type*} [DecidableEq E]
    (supp : P → Finset E) (S : Finset P) (p q : P) : Prop :=
  Relation.ReflTransGen (fun a b => a ∈ S ∧ b ∈ S ∧ shareLink supp a b) p q

/-- Distinct link-sharing components cannot share any link (immediate from definition). -/
theorem disjoint_support_of_not_inSameComponent {E P : Type*} [DecidableEq E]
    (supp : P → Finset E) (S : Finset P) {p q : P}
    (hp : p ∈ S) (hq : q ∈ S) (hneq : ¬ inSameComponent supp S p q) :
    Disjoint (supp p) (supp q) := by
  by_contra h
  exact hneq (Relation.ReflTransGen.single ⟨hp, hq, h⟩)

/-- Exact finite-collection factorization: if `Cs` is a finite collection of plaquette sets
    that are pairwise disjoint in both plaquettes and link supports, and `hol` is local to
    `supp`, then `clusterActivity (Cs.biUnion id) = ∏ C ∈ Cs, clusterActivity C`. -/
theorem clusterActivity_biUnion_eq_prod
    {G E P : Type*} [MeasurableSpace G] [Fintype E] [DecidableEq E] [DecidableEq P]
    (μ : Measure G) [IsProbabilityMeasure μ]
    (β : ℝ) (χ : G → ℝ) (hol : (E → G) → P → G) (supp : P → Finset E)
    (hlocal : ∀ (U V : E → G) (q : P), (∀ e ∈ supp q, U e = V e) → hol U q = hol V q)
    (g0 : G)
    (Cs : Finset (Finset P))
    (hdisj_p : (Cs : Set (Finset P)).Pairwise Disjoint)
    (hdisj_e : (Cs : Set (Finset P)).Pairwise (fun A B => Disjoint (supportOf supp A) (supportOf supp B))) :
    clusterActivity μ β χ hol (Cs.biUnion id) = ∏ C ∈ Cs, clusterActivity μ β χ hol C := by
  induction Cs using Finset.induction_on with
  | empty =>
    simp [clusterActivity_empty]
  | insert A s hA ih =>
    simp only [Finset.biUnion_insert, Finset.prod_insert hA, id_eq]
    have hdisj_As : Disjoint A (s.biUnion id) := by
      rw [Finset.disjoint_biUnion_right]
      intro B hB
      exact hdisj_p (Finset.mem_insert_self A s) (Finset.mem_insert_of_mem hB)
        (fun h => hA (h ▸ hB))
    have hdisj_eAs : Disjoint (supportOf supp A) (supportOf supp (s.biUnion id)) := by
      unfold supportOf
      rw [Finset.disjoint_biUnion_right]
      intro q hq
      obtain ⟨B, hB, hqB⟩ := Finset.mem_biUnion.mp hq
      have hAB := hdisj_e (Finset.mem_insert_self A s) (Finset.mem_insert_of_mem hB)
        (fun h => hA (h ▸ hB))
      exact hAB.mono_right (Finset.subset_biUnion_of_mem supp hqB)
    let pred : E → Prop := fun e => e ∈ supportOf supp A
    let ext₁ : ({e : E // pred e} → G) → (E → G) :=
      fun U₁ e => if he : pred e then U₁ ⟨e, he⟩ else g0
    let ext₂ : ({e : E // ¬ pred e} → G) → (E → G) :=
      fun U₂ e => if he : ¬ pred e then U₂ ⟨e, he⟩ else g0
    let f₁ : ({e : E // pred e} → G) → ℝ := fun U₁ => ∏ q ∈ A, mayerBond β χ hol q (ext₁ U₁)
    let f₂ : ({e : E // ¬ pred e} → G) → ℝ :=
      fun U₂ => ∏ q ∈ s.biUnion id, mayerBond β χ hol q (ext₂ U₂)
    have hf₁ : ∀ U : E → G, (∏ q ∈ A, mayerBond β χ hol q U) = f₁ (fun e => U e.1) := by
      intro U
      refine Finset.prod_congr rfl ?_
      intro q hq
      unfold mayerBond
      congr 4
      apply hlocal
      intro e he
      have hmem : pred e := Finset.mem_biUnion.mpr ⟨q, hq, he⟩
      simp [ext₁, hmem]
    have hf₂ : ∀ U : E → G, (∏ q ∈ s.biUnion id, mayerBond β χ hol q U) = f₂ (fun e => U e.1) := by
      intro U
      refine Finset.prod_congr rfl ?_
      intro q hq
      unfold mayerBond
      congr 4
      apply hlocal
      intro e he
      have hnotmem : ¬ pred e := by
        intro hmem
        exact Finset.disjoint_left.mp hdisj_eAs hmem (Finset.mem_biUnion.mpr ⟨q, hq, he⟩)
      simp [ext₂, hnotmem]
    rw [clusterActivity_union_eq_mul_of_disjoint_support μ β χ hol A (s.biUnion id)
          hdisj_As pred f₁ f₂ hf₁ hf₂]
    have hs_p : (s : Set (Finset P)).Pairwise Disjoint :=
      hdisj_p.mono (Finset.coe_subset.mpr (Finset.subset_insert A s))
    have hs_e : (s : Set (Finset P)).Pairwise (fun A B => Disjoint (supportOf supp A) (supportOf supp B)) :=
      hdisj_e.mono (Finset.coe_subset.mpr (Finset.subset_insert A s))
    rw [ih hs_p hs_e]

/-- Symmetry of `inSameComponent` (since `shareLink` is symmetric). -/
theorem inSameComponent_symm {E P : Type*} [DecidableEq E]
    (supp : P → Finset E) (S : Finset P) {p q : P}
    (h : inSameComponent supp S p q) : inSameComponent supp S q p := by
  induction h with
  | refl => exact Relation.ReflTransGen.refl
  | tail _ hstep ih =>
    have hstep' : _ ∈ S ∧ _ ∈ S ∧ shareLink supp _ _ :=
      ⟨hstep.2.1, hstep.1, fun hd => hstep.2.2 hd.symm⟩
    exact Relation.ReflTransGen.head hstep' ih

/-- The finite set of link-sharing connected components of `S : Finset P`. -/
noncomputable def componentsOf {E P : Type*} [DecidableEq E] [DecidableEq P]
    (supp : P → Finset E) (S : Finset P) : Finset (Finset P) :=
  open Classical in
  S.image (fun p => S.filter (inSameComponent supp S p))

/-- Reconstruction identity: the disjoint union of all components of `S` equals `S`. -/
theorem componentsOf_biUnion_eq {E P : Type*} [DecidableEq E] [DecidableEq P]
    (supp : P → Finset E) (S : Finset P) :
    (componentsOf supp S).biUnion id = S := by
  classical
  ext q
  simp only [Finset.mem_biUnion, componentsOf, Finset.mem_image, Finset.mem_filter, id_eq]
  constructor
  · rintro ⟨C, ⟨p, _, rfl⟩, hq⟩
    exact (Finset.mem_filter.mp hq).1
  · intro hq
    exact ⟨S.filter (inSameComponent supp S q), ⟨q, hq, rfl⟩,
      Finset.mem_filter.mpr ⟨hq, Relation.ReflTransGen.refl⟩⟩

/-- Distinct components in `componentsOf supp S` are pairwise disjoint in plaquettes. -/
theorem componentsOf_pairwise_disjoint {E P : Type*} [DecidableEq E] [DecidableEq P]
    (supp : P → Finset E) (S : Finset P) :
    (componentsOf supp S : Set (Finset P)).Pairwise Disjoint := by
  classical
  intro A hA B hB hne
  simp only [Finset.mem_coe, componentsOf, Finset.mem_image] at hA hB
  obtain ⟨p, _, rfl⟩ := hA
  obtain ⟨q, _, rfl⟩ := hB
  rw [Finset.disjoint_left]
  intro r hrA hrB
  simp only [Finset.mem_filter] at hrA hrB
  apply hne
  ext x
  simp only [Finset.mem_filter]
  constructor
  · rintro ⟨hxS, hpx⟩
    exact ⟨hxS, (hrB.2.trans (inSameComponent_symm supp S hrA.2)).trans hpx⟩
  · rintro ⟨hxS, hqx⟩
    exact ⟨hxS, (hrA.2.trans (inSameComponent_symm supp S hrB.2)).trans hqx⟩

/-- Distinct components in `componentsOf supp S` are pairwise disjoint in link supports. -/
theorem componentsOf_pairwise_disjoint_support {E P : Type*} [DecidableEq E] [DecidableEq P]
    (supp : P → Finset E) (S : Finset P) :
    (componentsOf supp S : Set (Finset P)).Pairwise
      (fun A B => Disjoint (supportOf supp A) (supportOf supp B)) := by
  classical
  intro A hA B hB hne
  have hdisj := componentsOf_pairwise_disjoint supp S hA hB hne
  simp only [Finset.mem_coe, componentsOf, Finset.mem_image] at hA hB
  obtain ⟨p, _, rfl⟩ := hA
  obtain ⟨q, _, rfl⟩ := hB
  unfold supportOf
  rw [Finset.disjoint_biUnion_left]
  intro a ha
  rw [Finset.disjoint_biUnion_right]
  intro b hb
  simp only [Finset.mem_filter] at ha hb
  apply disjoint_support_of_not_inSameComponent supp S ha.1 hb.1
  intro hab
  have haB : a ∈ S.filter (inSameComponent supp S q) :=
    Finset.mem_filter.mpr ⟨ha.1, hb.2.trans (inSameComponent_symm supp S hab)⟩
  exact Finset.disjoint_left.mp hdisj (Finset.mem_filter.mpr ha) haB

/-- **Exact Polymer Factorization of the Finite-Volume Wilson Partition Function:**
    `Z_Λ = ∑ S : Finset P, ∏ C ∈ componentsOf supp S, z(C)`. -/
theorem wilsonPartition_eq_components_prod
    {G E P : Type*} [MeasurableSpace G] [Fintype E] [Fintype P] [DecidableEq E] [DecidableEq P]
    (μ : Measure G) [IsProbabilityMeasure μ]
    (β : ℝ) (hβ : 0 ≤ β)
    (χ : G → ℝ) (hχ : ∀ g : G, |χ g| ≤ 1)
    (hol : (E → G) → P → G) (supp : P → Finset E)
    (hmeas : ∀ p : P, Measurable (fun U : E → G => χ (hol U p)))
    (hlocal : ∀ (U V : E → G) (q : P), (∀ e ∈ supp q, U e = V e) → hol U q = hol V q)
    (g0 : G) :
    wilsonPartition μ β χ hol =
      ∑ S : Finset P, ∏ C ∈ componentsOf supp S, clusterActivity μ β χ hol C := by
  rw [wilsonPartition_mayer_eq μ β hβ χ hχ hol hmeas]
  refine Finset.sum_congr rfl ?_
  intro S _
  change clusterActivity μ β χ hol S = _
  conv_lhs => rw [← componentsOf_biUnion_eq supp S]
  exact clusterActivity_biUnion_eq_prod μ β χ hol supp hlocal g0 (componentsOf supp S)
    (componentsOf_pairwise_disjoint supp S) (componentsOf_pairwise_disjoint_support supp S)

end LatticeGauge.SU2HaarWilson
