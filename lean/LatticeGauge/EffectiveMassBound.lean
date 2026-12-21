/-
STATUS, 21 December 2026: verified. Built cleanly against leanprover/lean4:v4.37.0 and
Mathlib 625bded993825da3300647b38d2643b2f72462cd via `cd lean && lake build LatticeGauge.EffectiveMassBound`.
-/

/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib

/-!
# The effective mass of a finite spectral representation bounds the gap

For a correlator that is a finite sum of decaying exponentials

`C t = ∑ i in s, w i * exp (-(m i * t))`,  `0 ≤ w i`,  `0 ≤ m i`,

with effective mass `m_eff t = log (C t / C (t + 1))`, this module proves three statements:

1. `mmin ≤ mEff t` for every `t`, where `mmin` is at most every mass that carries non-zero weight
   (so in particular the smallest mass with non-zero weight).
2. `mEff` is non-increasing in `t`.
3. `mEff t → mmin` as `t → ∞` when a state of mass `mmin` carries strictly positive weight.

Statement 1 is what turns a measured effective mass into a bound: the smallest `m_eff` over a window
is an upper bound on the lightest mass in the spectral representation, not only an estimate of it.
Statement 2 says the bound is approached from above, so extending the window toward larger `t` can only
tighten it, and statement 3 says it becomes exact in the large-`t` limit.

The hypotheses are about the exact correlator. A Monte Carlo estimate of `C` carries a statistical
error that nothing here certifies, and on a periodic lattice the measured correlator also contains the
mirror term `∑ i, w i * exp (-(m i * (Lt - t)))`, which is not of the form above. See
`docs/effective-mass-bound.md` for what is and is not proved.
-/

namespace LatticeGauge.EffectiveMassBound

open Finset Filter
open scoped BigOperators Topology

variable {ι : Type*} [DecidableEq ι]

/-- Correlator of a finite spectral representation: `C t = ∑ i in s, w i * exp (-(m i * t))`. -/
noncomputable def corr (s : Finset ι) (w m : ι → ℝ) (t : ℕ) : ℝ :=
  ∑ i ∈ s, w i * Real.exp (-(m i * (t : ℝ)))

/-- Effective mass `m_eff t = log (C t / C (t + 1))`. -/
noncomputable def mEff (s : Finset ι) (w m : ι → ℝ) (t : ℕ) : ℝ :=
  Real.log (corr s w m t / corr s w m (t + 1))

/-- The correlator is strictly positive when some state carries positive weight. -/
theorem corr_pos {s : Finset ι} {w m : ι → ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hpos : ∃ i ∈ s, 0 < w i) (t : ℕ) :
    0 < corr s w m t := by
  unfold corr
  obtain ⟨i, hi, hwi⟩ := hpos
  exact Finset.sum_pos' (fun j hj => mul_nonneg (hw j hj) (Real.exp_pos _).le)
    ⟨i, hi, mul_pos hwi (Real.exp_pos _)⟩

/-- **Step down by at least the lightest mass**: `C (t+1) ≤ exp (-mmin) * C t`.

Every state decays by the factor `exp (-(m i)) ≤ exp (-mmin)` per unit of `t`. -/
theorem corr_succ_le {s : Finset ι} {w m : ι → ℝ} {mmin : ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∀ i ∈ s, 0 < w i → mmin ≤ m i) (t : ℕ) :
    corr s w m (t + 1) ≤ Real.exp (-mmin) * corr s w m t := by
  unfold corr
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  have hwi : 0 ≤ w i := hw i hi
  by_cases hw0 : w i = 0
  · simp [hw0]
  have hwpos : 0 < w i := lt_of_le_of_ne hwi (Ne.symm hw0)
  have hmi : mmin ≤ m i := hm i hi hwpos
  have hcast : ((t + 1 : ℕ) : ℝ) = (t : ℝ) + 1 := by push_cast; ring
  rw [hcast]
  have hsplit : Real.exp (-(m i * ((t : ℝ) + 1)))
      = Real.exp (-(m i * (t : ℝ))) * (Real.exp (-mmin) * Real.exp (-(m i - mmin))) := by
    rw [show -(m i * ((t : ℝ) + 1)) = -(m i * (t : ℝ)) + (-mmin + -(m i - mmin)) by ring,
      Real.exp_add, Real.exp_add]
  rw [hsplit]
  have hle1 : Real.exp (-(m i - mmin)) ≤ 1 := by
    rw [← Real.exp_zero]
    exact Real.exp_le_exp.mpr (by linarith)
  have hnn : 0 ≤ Real.exp (-mmin) * (w i * Real.exp (-(m i * (t : ℝ)))) :=
    mul_nonneg (Real.exp_pos _).le (mul_nonneg hwi (Real.exp_pos _).le)
  calc w i * (Real.exp (-(m i * (t : ℝ))) * (Real.exp (-mmin) * Real.exp (-(m i - mmin))))
      = Real.exp (-mmin) * (w i * Real.exp (-(m i * (t : ℝ)))) * Real.exp (-(m i - mmin)) := by
        ring
    _ ≤ Real.exp (-mmin) * (w i * Real.exp (-(m i * (t : ℝ)))) * 1 :=
        mul_le_mul_of_nonneg_left hle1 hnn
    _ = Real.exp (-mmin) * (w i * Real.exp (-(m i * (t : ℝ)))) := by ring

/-- **(a) The effective mass is at least the lightest mass carrying weight.** -/
theorem mmin_le_mEff {s : Finset ι} {w m : ι → ℝ} {mmin : ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∀ i ∈ s, 0 < w i → mmin ≤ m i)
    (hpos : ∃ i ∈ s, 0 < w i) (t : ℕ) : mmin ≤ mEff s w m t := by
  have hCt : 0 < corr s w m t := corr_pos hw hpos t
  have hCt1 : 0 < corr s w m (t + 1) := corr_pos hw hpos (t + 1)
  have hle : corr s w m (t + 1) ≤ Real.exp (-mmin) * corr s w m t := corr_succ_le hw hm t
  have hratio : corr s w m (t + 1) / corr s w m t ≤ Real.exp (-mmin) := by
    rw [div_le_iff₀ hCt]
    linarith
  have hratio_pos : 0 < corr s w m (t + 1) / corr s w m t := div_pos hCt1 hCt
  have hlog := Real.log_le_log hratio_pos hratio
  rw [Real.log_exp] at hlog
  have hinv : corr s w m t / corr s w m (t + 1) = (corr s w m (t + 1) / corr s w m t)⁻¹ := by
    field_simp
  unfold mEff
  rw [hinv, Real.log_inv]
  linarith

/-- **Log-convexity of the correlator**: `C (t+1)^2 ≤ C t * C (t+2)`.

Cauchy–Schwarz on `C (t+1) = ∑ i, sqrt (w i e^{-m i t}) * sqrt (w i e^{-m i (t+2)})`. -/
theorem corr_sq_le {s : Finset ι} {w m : ι → ℝ} (hw : ∀ i ∈ s, 0 ≤ w i) (t : ℕ) :
    (corr s w m (t + 1)) ^ 2 ≤ corr s w m t * corr s w m (t + 2) := by
  have ht1 : ((t + 1 : ℕ) : ℝ) = (t : ℝ) + 1 := by push_cast; ring
  have ht2 : ((t + 2 : ℕ) : ℝ) = (t : ℝ) + 2 := by push_cast; ring
  -- the cross term is the middle slice
  have hcross : (∑ i ∈ s, Real.sqrt (w i * Real.exp (-(m i * (t : ℝ)))) *
      Real.sqrt (w i * Real.exp (-(m i * ((t : ℝ) + 2))))) = corr s w m (t + 1) := by
    unfold corr
    rw [ht1]
    refine Finset.sum_congr rfl fun i hi => ?_
    have hwi : 0 ≤ w i := hw i hi
    have ha : 0 ≤ w i * Real.exp (-(m i * (t : ℝ))) :=
      mul_nonneg hwi (Real.exp_pos _).le
    have hprod : (w i * Real.exp (-(m i * (t : ℝ)))) * (w i * Real.exp (-(m i * ((t : ℝ) + 2))))
        = (w i * Real.exp (-(m i * ((t : ℝ) + 1)))) ^ 2 := by
      have he : Real.exp (-(m i * (t : ℝ))) * Real.exp (-(m i * ((t : ℝ) + 2)))
          = Real.exp (-(m i * ((t : ℝ) + 1))) * Real.exp (-(m i * ((t : ℝ) + 1))) := by
        rw [← Real.exp_add, ← Real.exp_add]
        congr 1
        ring
      calc (w i * Real.exp (-(m i * (t : ℝ)))) * (w i * Real.exp (-(m i * ((t : ℝ) + 2))))
          = w i ^ 2 * (Real.exp (-(m i * (t : ℝ))) * Real.exp (-(m i * ((t : ℝ) + 2)))) := by
            ring
        _ = w i ^ 2 * (Real.exp (-(m i * ((t : ℝ) + 1)))
              * Real.exp (-(m i * ((t : ℝ) + 1)))) := by rw [he]
        _ = (w i * Real.exp (-(m i * ((t : ℝ) + 1)))) ^ 2 := by ring
    rw [← Real.sqrt_mul ha, hprod, Real.sqrt_sq (mul_nonneg hwi (Real.exp_pos _).le)]
  rw [← hcross]
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (s := s)
    (f := fun i => Real.sqrt (w i * Real.exp (-(m i * (t : ℝ)))))
    (g := fun i => Real.sqrt (w i * Real.exp (-(m i * ((t : ℝ) + 2)))))
  have hfa : (∑ i ∈ s, (Real.sqrt (w i * Real.exp (-(m i * (t : ℝ))))) ^ 2) = corr s w m t := by
    unfold corr
    refine Finset.sum_congr rfl fun i hi => ?_
    exact Real.sq_sqrt (mul_nonneg (hw i hi) (Real.exp_pos _).le)
  have hfb : (∑ i ∈ s, (Real.sqrt (w i * Real.exp (-(m i * ((t : ℝ) + 2))))) ^ 2)
      = corr s w m (t + 2) := by
    unfold corr
    rw [ht2]
    refine Finset.sum_congr rfl fun i hi => ?_
    exact Real.sq_sqrt (mul_nonneg (hw i hi) (Real.exp_pos _).le)
  rw [hfa, hfb] at hcs
  exact hcs

/-- **(b) The effective mass is non-increasing in `t`.** -/
theorem mEff_succ_le {s : Finset ι} {w m : ι → ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hpos : ∃ i ∈ s, 0 < w i) (t : ℕ) :
    mEff s w m (t + 1) ≤ mEff s w m t := by
  have h1 : 0 < corr s w m (t + 1) := corr_pos hw hpos (t + 1)
  have h2 : 0 < corr s w m (t + 2) := corr_pos hw hpos (t + 2)
  have hcs : (corr s w m (t + 1)) ^ 2 ≤ corr s w m t * corr s w m (t + 2) := corr_sq_le hw t
  have hratio : corr s w m (t + 1) / corr s w m (t + 2) ≤ corr s w m t / corr s w m (t + 1) := by
    rw [div_le_div_iff₀ h2 h1]
    nlinarith [hcs]
  unfold mEff
  exact Real.log_le_log (div_pos h1 h2) hratio

/-- `m_eff` is antitone in `t`. -/
theorem mEff_antitone {s : Finset ι} {w m : ι → ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hpos : ∃ i ∈ s, 0 < w i) :
    Antitone (mEff s w m) :=
  antitone_nat_of_succ_le (mEff_succ_le hw hpos)

/-- The total weight of the lightest states: `W = ∑ i ∈ s with m i = mmin, w i`. -/
noncomputable def minWeight (s : Finset ι) (w m : ι → ℝ) (mmin : ℝ) : ℝ :=
  ∑ i ∈ s.filter (fun i => m i = mmin), w i

/-- The peeled-off sum `S t = ∑ i, w i * exp (-(m i - mmin) t)`; its limit is `minWeight`. -/
noncomputable def peel (s : Finset ι) (w m : ι → ℝ) (mmin : ℝ) (t : ℕ) : ℝ :=
  ∑ i ∈ s, w i * Real.exp (-((m i - mmin) * (t : ℝ)))

/-- `C t = exp (-(mmin t)) * S t`. -/
theorem corr_eq_peel {s : Finset ι} {w m : ι → ℝ} {mmin : ℝ} (t : ℕ) :
    corr s w m t = Real.exp (-(mmin * (t : ℝ))) * peel s w m mmin t := by
  unfold corr peel
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [show -(m i * (t : ℝ)) = -(mmin * (t : ℝ)) + -((m i - mmin) * (t : ℝ)) by ring,
    Real.exp_add]
  ring

/-- `S t ≥ W` when every mass carrying weight is at least `mmin`. -/
theorem minWeight_le_peel {s : Finset ι} {w m : ι → ℝ} {mmin : ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∀ i ∈ s, 0 < w i → mmin ≤ m i) (t : ℕ) :
    minWeight s w m mmin ≤ peel s w m mmin t := by
  unfold minWeight peel
  rw [← Finset.sum_filter_add_sum_filter_not s (fun i => m i = mmin)]
  have hmin : (∑ i ∈ s.filter (fun i => m i = mmin), w i * Real.exp (-((m i - mmin) * (t : ℝ))))
      = ∑ i ∈ s.filter (fun i => m i = mmin), w i := by
    refine Finset.sum_congr rfl fun i hi => ?_
    have hmi : m i = mmin := (Finset.mem_filter.mp hi).2
    simp [hmi]
  rw [hmin]
  have hnonneg : 0 ≤ ∑ i ∈ s.filter (fun i => ¬ m i = mmin),
      w i * Real.exp (-((m i - mmin) * (t : ℝ))) :=
    Finset.sum_nonneg fun i hi =>
      mul_nonneg (hw i (Finset.mem_filter.mp hi).1) (Real.exp_pos _).le
  linarith

/-- `S t → W` as `t → ∞`. -/
theorem tendsto_peel {s : Finset ι} {w m : ι → ℝ} {mmin : ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∀ i ∈ s, 0 < w i → mmin ≤ m i) :
    Tendsto (peel s w m mmin) atTop (𝓝 (minWeight s w m mmin)) := by
  have hsplit : ∀ t, peel s w m mmin t =
      (∑ i ∈ s.filter (fun i => m i = mmin), w i * Real.exp (-((m i - mmin) * (t : ℝ))))
      + ∑ i ∈ s.filter (fun i => ¬ m i = mmin),
          w i * Real.exp (-((m i - mmin) * (t : ℝ))) := by
    intro t
    unfold peel
    exact (Finset.sum_filter_add_sum_filter_not s (fun i => m i = mmin) _).symm
  have hconst : ∀ t : ℕ, (∑ i ∈ s.filter (fun i => m i = mmin),
      w i * Real.exp (-((m i - mmin) * (t : ℝ)))) = minWeight s w m mmin := by
    intro t
    unfold minWeight
    refine Finset.sum_congr rfl fun i hi => ?_
    have hmi : m i = mmin := (Finset.mem_filter.mp hi).2
    simp [hmi]
  have hzero : Tendsto (fun t : ℕ => ∑ i ∈ s.filter (fun i => ¬ m i = mmin),
      w i * Real.exp (-((m i - mmin) * (t : ℝ)))) atTop (𝓝 0) := by
    have hterm : ∀ i ∈ s.filter (fun i => ¬ m i = mmin),
        Tendsto (fun t : ℕ => w i * Real.exp (-((m i - mmin) * (t : ℝ)))) atTop (𝓝 0) := by
      intro i hi
      by_cases hw0 : w i = 0
      · simp [hw0]
      have hwpos : 0 < w i := lt_of_le_of_ne (hw i (Finset.mem_filter.mp hi).1) (Ne.symm hw0)
      have hne : m i ≠ mmin := (Finset.mem_filter.mp hi).2
      have hlt : mmin < m i := lt_of_le_of_ne (hm i (Finset.mem_filter.mp hi).1 hwpos) hne.symm
      have hc : 0 < m i - mmin := sub_pos.mpr hlt
      have hpow : Tendsto (fun t : ℕ => Real.exp (-(m i - mmin)) ^ t) atTop (𝓝 0) := by
        refine tendsto_pow_atTop_nhds_zero_of_lt_one ?_ ?_
        · exact (Real.exp_pos _).le
        · exact (Real.exp_lt_one_iff).mpr (by linarith)
      have hcongr : (fun t : ℕ => Real.exp (-(m i - mmin)) ^ t)
          = fun t : ℕ => Real.exp (-((m i - mmin) * (t : ℝ))) := by
        funext t
        rw [← Real.exp_natCast_mul]
        congr 1
        ring
      rw [hcongr] at hpow
      simpa using hpow.const_mul (w i)
    have hsum_tendsto : ∀ u : Finset ι,
        (∀ i ∈ u, Tendsto (fun t : ℕ => w i * Real.exp (-((m i - mmin) * (t : ℝ)))) atTop (𝓝 0)) →
        Tendsto (fun t : ℕ => ∑ i ∈ u, w i * Real.exp (-((m i - mmin) * (t : ℝ)))) atTop (𝓝 0) := by
      intro u hu
      induction u using Finset.induction_on with
      | empty => simp
      | @insert a u ha ih =>
        simp only [Finset.sum_insert ha]
        simpa using (hu a (Finset.mem_insert_self a u)).add
          (ih fun i hi => hu i (Finset.mem_insert_of_mem hi))
    exact hsum_tendsto _ hterm
  have hsum : Tendsto (fun t : ℕ => (∑ i ∈ s.filter (fun i => m i = mmin),
        w i * Real.exp (-((m i - mmin) * (t : ℝ))))
      + ∑ i ∈ s.filter (fun i => ¬ m i = mmin),
          w i * Real.exp (-((m i - mmin) * (t : ℝ)))) atTop (𝓝 (minWeight s w m mmin)) := by
    simpa using (tendsto_const_nhds.congr' (Eventually.of_forall fun t => (hconst t).symm)).add hzero
  refine hsum.congr' ?_
  filter_upwards with t
  exact (hsplit t).symm

/-- **(c) The effective mass tends to the lightest mass** when that mass carries positive weight. -/
theorem tendsto_mEff {s : Finset ι} {w m : ι → ℝ} {mmin : ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∀ i ∈ s, 0 < w i → mmin ≤ m i)
    (hmin : ∃ i ∈ s, 0 < w i ∧ m i = mmin) :
    Tendsto (mEff s w m) atTop (𝓝 mmin) := by
  obtain ⟨i0, hi0, hw0, hm0⟩ := hmin
  have hpos : ∃ i ∈ s, 0 < w i := ⟨i0, hi0, hw0⟩
  have hWpos : 0 < minWeight s w m mmin := by
    unfold minWeight
    exact Finset.sum_pos' (fun i hi => hw i (Finset.mem_filter.mp hi).1)
      ⟨i0, Finset.mem_filter.mpr ⟨hi0, hm0⟩, hw0⟩
  have hS : Tendsto (peel s w m mmin) atTop (𝓝 (minWeight s w m mmin)) := tendsto_peel hw hm
  have hlogS : Tendsto (fun t => Real.log (peel s w m mmin t)) atTop
      (𝓝 (Real.log (minWeight s w m mmin))) :=
    (Real.continuousAt_log hWpos.ne').tendsto.comp hS
  have hlogS1 : Tendsto (fun t => Real.log (peel s w m mmin (t + 1))) atTop
      (𝓝 (Real.log (minWeight s w m mmin))) :=
    hlogS.comp (tendsto_add_atTop_nat 1)
  have hlim : Tendsto (fun t => mmin + Real.log (peel s w m mmin t)
      - Real.log (peel s w m mmin (t + 1))) atTop (𝓝 (mmin + Real.log (minWeight s w m mmin)
        - Real.log (minWeight s w m mmin))) :=
    (tendsto_const_nhds.add hlogS).sub hlogS1
  rw [add_sub_cancel_right] at hlim
  refine hlim.congr' ?_
  filter_upwards with t
  have hSpos : 0 < peel s w m mmin t := lt_of_lt_of_le hWpos (minWeight_le_peel hw hm t)
  have hSpos1 : 0 < peel s w m mmin (t + 1) :=
    lt_of_lt_of_le hWpos (minWeight_le_peel hw hm (t + 1))
  have hrw : corr s w m t / corr s w m (t + 1) =
      Real.exp mmin * (peel s w m mmin t / peel s w m mmin (t + 1)) := by
    rw [corr_eq_peel (mmin := mmin) t, corr_eq_peel (mmin := mmin) (t + 1)]
    have ht1 : ((t + 1 : ℕ) : ℝ) = (t : ℝ) + 1 := by push_cast; ring
    rw [ht1, ← div_mul_div_comm, ← Real.exp_sub,
      show -(mmin * (t : ℝ)) - -(mmin * ((t : ℝ) + 1)) = mmin by ring]
  unfold mEff
  rw [hrw, Real.log_mul (Real.exp_pos mmin).ne' (div_pos hSpos hSpos1).ne', Real.log_exp,
    Real.log_div hSpos.ne' hSpos1.ne']
  ring

end LatticeGauge.EffectiveMassBound
