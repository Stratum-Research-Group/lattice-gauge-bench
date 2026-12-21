/-
STATUS, 21 December 2026.

The three theorems of the finite-spectral-representation result (`mmin_le_mEff`, `mEff_antitone`,
`tendsto_mEff`) are verified: built cleanly against leanprover/lean4:v4.37.0 and Mathlib
625bded993825da3300647b38d2643b2f72462cd via `cd lean && lake build LatticeGauge.EffectiveMassBound`.

The Monte Carlo layers added below them (`mmin_le_log_corrected`, `mmin_le_mEffOf_add`,
`hoeffding_exp_eq_delta`, `delta_of_hoeffding_tail`, `hoeffding_mean_exp_arg_eq`,
`hoeffding_tail_of_iIndepFun`, `hoeffdingTail_of_iIndepFun`,
`mixFactor_le_of_decorrelation`, `chebyshev_ratio_le`, `mixing_certificate`) are NOT yet built: they were written without a Lean
toolchain in reach and need `cd lean && lake build LatticeGauge.EffectiveMassBound` before any of
them is quoted. Do not report the module as verified until that build is clean.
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

/-! ## Layer 1: a bound on the correlator error gives a bound on the gap

Everything above is about the exact correlator. A Monte Carlo estimate `meas` differs from it by at
most `eps` on every slice of the window, and what survives that replacement is

`mmin ≤ log ((meas t + eps) / (meas (t + 1) - eps))`,

which is `mmin` at most the effective mass of the measured correlator plus an explicit correction.
Nothing in this section is probabilistic and no sampling assumption enters.
-/

/-- Effective mass of an arbitrary function of `t`: `log (C t / C (t + 1))`.
`mEffOf (corr s w m)` is `mEff s w m`. -/
noncomputable def mEffOf (C : ℕ → ℝ) (t : ℕ) : ℝ :=
  Real.log (C t / C (t + 1))

/-- `mEff` is the effective mass of the correlator. -/
theorem mEff_eq_mEffOf (s : Finset ι) (w m : ι → ℝ) (t : ℕ) :
    mEff s w m t = mEffOf (corr s w m) t := rfl

/-- **Layer 1, exact form.** If the measured correlator `meas` is within `eps` of the true one on the
two slices `t` and `t+1`, and the measured value at `t+1` clears `eps`, then

`m_min ≤ log ((meas t + eps) / (meas (t+1) - eps))`.

This is the deterministic propagation of a correlator-error bound to a gap bound: no probability,
no independence, no sampling assumption. -/
theorem mmin_le_log_corrected {s : Finset ι} {w m : ι → ℝ} {mmin eps : ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∀ i ∈ s, 0 < w i → mmin ≤ m i)
    (hpos : ∃ i ∈ s, 0 < w i)
    (meas : ℕ → ℝ) (hε : ∀ t, |meas t - corr s w m t| ≤ eps) (t : ℕ)
    (hden : 0 < meas (t + 1) - eps) :
    mmin ≤ Real.log ((meas t + eps) / (meas (t + 1) - eps)) := by
  have hCt : 0 < corr s w m t := corr_pos hw hpos t
  have hCt1 : 0 < corr s w m (t + 1) := corr_pos hw hpos (t + 1)
  -- the measured value at `t` does not undershoot the true one by more than `eps`
  have hup : corr s w m t ≤ meas t + eps := by
    have h := (abs_le.mp (hε t)).1
    linarith
  -- the measured value at `t + 1` does not overshoot the true one by more than `eps`
  have hlo : meas (t + 1) - eps ≤ corr s w m (t + 1) := by
    have h := (abs_le.mp (hε (t + 1))).2
    linarith
  have hstep : corr s w m (t + 1) ≤ Real.exp (-mmin) * corr s w m t := corr_succ_le hw hm t
  have hbase : 0 < meas t + eps := by linarith
  have hratio : (meas (t + 1) - eps) / (meas t + eps) ≤ Real.exp (-mmin) := by
    rw [div_le_iff₀ hbase]
    have hmul : Real.exp (-mmin) * corr s w m t ≤ Real.exp (-mmin) * (meas t + eps) :=
      mul_le_mul_of_nonneg_left hup (Real.exp_pos _).le
    linarith
  have hposr : 0 < (meas (t + 1) - eps) / (meas t + eps) := div_pos hden hbase
  have hlog := Real.log_le_log hposr hratio
  rw [Real.log_exp] at hlog
  have hA : meas t + eps ≠ 0 := hbase.ne'
  have hB : meas (t + 1) - eps ≠ 0 := hden.ne'
  have hneg : Real.log ((meas (t + 1) - eps) / (meas t + eps))
      = -Real.log ((meas t + eps) / (meas (t + 1) - eps)) := by
    rw [Real.log_div hB hA, Real.log_div hA hB]
    ring
  rw [hneg] at hlog
  linarith

/-- **Layer 1, correction form.** Under the same hypothesis,

`m_min ≤ m_eff (meas) t + (eps / meas t + eps / (meas (t+1) - eps))`,

so the measured effective mass plus an explicit function of `eps` bounds the gap. Each correction
term is one application of `log (1 + x) ≤ x`. -/
theorem mmin_le_mEffOf_add {s : Finset ι} {w m : ι → ℝ} {mmin eps : ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∀ i ∈ s, 0 < w i → mmin ≤ m i)
    (hpos : ∃ i ∈ s, 0 < w i)
    (meas : ℕ → ℝ) (hε : ∀ t, |meas t - corr s w m t| ≤ eps) (t : ℕ)
    (hCt : 0 < meas t) (hCt1 : eps < meas (t + 1)) :
    mmin ≤ mEffOf meas t + (eps / meas t + eps / (meas (t + 1) - eps)) := by
  have heps : 0 ≤ eps := (abs_nonneg _).trans (hε 0)
  have hden : 0 < meas (t + 1) - eps := by linarith
  have hbase : 0 < meas t + eps := by linarith
  have hmain := mmin_le_log_corrected hw hm hpos meas hε t hden
  have hA : meas t + eps ≠ 0 := hbase.ne'
  have hB : meas (t + 1) - eps ≠ 0 := hden.ne'
  have hAt : meas t ≠ 0 := hCt.ne'
  have hBt : meas (t + 1) ≠ 0 := by linarith
  -- split the corrected logarithm into the measured effective mass plus two correction terms
  have hsplit : Real.log ((meas t + eps) / (meas (t + 1) - eps))
      = Real.log (meas t / meas (t + 1))
        + (Real.log ((meas t + eps) / meas t) + Real.log (meas (t + 1) / (meas (t + 1) - eps))) := by
    rw [Real.log_div hA hB, Real.log_div hAt hBt, Real.log_div hA hAt, Real.log_div hBt hB]
    ring
  have hi : Real.log ((meas t + eps) / meas t) ≤ eps / meas t := by
    have hp : 0 < (meas t + eps) / meas t := div_pos hbase hCt
    have h := Real.log_le_sub_one_of_pos hp
    have he : (meas t + eps) / meas t - 1 = eps / meas t := by
      field_simp
      ring
    linarith
  have hii : Real.log (meas (t + 1) / (meas (t + 1) - eps)) ≤ eps / (meas (t + 1) - eps) := by
    have hp : 0 < meas (t + 1) / (meas (t + 1) - eps) := div_pos (by linarith) hden
    have h := Real.log_le_sub_one_of_pos hp
    have he : meas (t + 1) / (meas (t + 1) - eps) - 1 = eps / (meas (t + 1) - eps) := by
      field_simp
      ring
    linarith
  rw [hsplit] at hmain
  unfold mEffOf
  linarith

/-! ## Layer 2: the Hoeffding certificate, conditional on independent sampling

The per-configuration correlator is a bounded number: on a normalized lattice measurement each
configuration contributes a value in `[0, B]`. Hoeffding's inequality then says the sample mean of
`N` independent such values deviates from the true correlator by more than `eps` with probability at
most `2 exp (-2 N eps^2 / B^2)`, and choosing `eps = B sqrt (log (2/delta) / (2N))` makes that
probability `delta`.

That inequality is the statistical input, and it is the only place independence is used, so it is a
named hypothesis here (`HoeffdingTail`) rather than a proof step. No rigorous spectral-gap or mixing
bound exists for 4D SU(2) Wilson theory at these couplings, so the input cannot be discharged from
the theory; layer 3 below replaces it with a hypothesis on the mixing rate instead.
-/

/-- The statistical input of layer 2: the deviation probability `p` of the sample mean of `N`
bounded per-configuration values is at most `2 exp (-2 N eps^2 / B^2)`. The derivation of this shape from Mathlib's
`hasSubgaussianMGF_of_mem_Icc` and `measure_sum_range_ge_le_of_iIndepFun` is not in this file:
it is in progress on a branch, because it does not build yet. So the input stays a named
hypothesis. `iIndepFun` is the assumption it rests on, and that is the assumption no rigorous
mixing bound supplies at these couplings. -/
def HoeffdingTail (N : ℕ) (B eps p : ℝ) : Prop :=
  p ≤ 2 * Real.exp (-(2 * (N : ℝ) * eps ^ 2 / B ^ 2))

/-- **The calibration.** With `eps = B sqrt (log (2/delta) / (2N))` and `0 < delta ≤ 2`, the
Hoeffding right-hand side `2 exp (-2 N eps^2 / B^2)` is exactly `delta`. -/
theorem hoeffding_exp_eq_delta {N : ℕ} {B δ : ℝ} (hN : 0 < N) (hB : 0 < B)
    (hδ : 0 < δ) (hδ2 : δ ≤ 2) :
    2 * Real.exp (-(2 * (N : ℝ) *
      (B * Real.sqrt (Real.log (2 / δ) / (2 * (N : ℝ)))) ^ 2 / B ^ 2)) = δ := by
  have hN' : (0 : ℝ) < (N : ℝ) := by exact_mod_cast hN
  have hlog : 0 ≤ Real.log (2 / δ) := by
    apply Real.log_nonneg
    rw [le_div_iff₀ hδ]
    linarith
  have hsq : (B * Real.sqrt (Real.log (2 / δ) / (2 * (N : ℝ)))) ^ 2
      = B ^ 2 * (Real.log (2 / δ) / (2 * (N : ℝ))) := by
    rw [mul_pow, Real.sq_sqrt (div_nonneg hlog (by positivity))]
  have hexp : 2 * (N : ℝ) * (B * Real.sqrt (Real.log (2 / δ) / (2 * (N : ℝ)))) ^ 2 / B ^ 2
      = Real.log (2 / δ) := by
    rw [hsq]
    field_simp
  rw [hexp, Real.exp_neg, Real.exp_log (by positivity : (0 : ℝ) < 2 / δ)]
  field_simp

/-- **Layer 2.** The certificate: if the deviation probability is at most the Hoeffding bound — the
i.i.d. input, carried as `HoeffdingTail` — then at `eps = B sqrt (log (2/delta) / (2N))` the
deviation probability is at most `delta`. -/
theorem delta_of_hoeffding_tail {N : ℕ} {B δ p eps : ℝ} (hN : 0 < N) (hB : 0 < B)
    (hδ : 0 < δ) (hδ2 : δ ≤ 2)
    (heps : eps = B * Real.sqrt (Real.log (2 / δ) / (2 * (N : ℝ))))
    (hTail : HoeffdingTail N B eps p) :
    p ≤ δ := by
  unfold HoeffdingTail at hTail
  rw [heps] at hTail
  rw [hoeffding_exp_eq_delta hN hB hδ hδ2] at hTail
  exact hTail

/-! ## Layer 3: the same certificate parameterised by the mixing rate

HMC configurations are correlated, so layer 2's independence hypothesis is false as stated for a
raw chain. What a spectral gap of `gamma` gives instead is exponential decay of autocorrelations at
rate `gamma`, and the variance of the sample mean of `N` configurations then carries the geometric
inflation `mixFactor gamma t0 = (1 + exp (-gamma t0)) / (1 - exp (-gamma t0))`, where `t0` is the
separation between retained configurations. Chebyshev turns that variance into a deviation bound at
level `delta`, with `eps = B sqrt (mixFactor gamma t0 / (N delta))`.

The gap `gamma` is a parameter here, not a proved quantity: putting it in the statement is the point.
-/

/-- Variance inflation from a spectral gap `gamma` and separation `t0`: the geometric sum
`sum over k in Z of exp (-gamma |k| t0) = (1 + exp (-gamma t0)) / (1 - exp (-gamma t0))`. -/
noncomputable def mixFactor (γ t₀ : ℝ) : ℝ :=
  (1 + Real.exp (-(γ * t₀))) / (1 - Real.exp (-(γ * t₀)))

/-- The inflation factor is positive when `gamma * t0 > 0`. -/
theorem mixFactor_pos {γ t₀ : ℝ} (h : 0 < γ * t₀) : 0 < mixFactor γ t₀ := by
  have he : Real.exp (-(γ * t₀)) < 1 := by
    rw [Real.exp_lt_one_iff]
    linarith
  have hpos := Real.exp_pos (-(γ * t₀))
  unfold mixFactor
  exact div_pos (by linarith) (by linarith)

/-- **Layer 3, step 1.** If configurations `t0` apart are decorrelated to within `delta'`, that is
`exp (-gamma t0) ≤ delta'`, the variance inflation is at most `(1 + delta') / (1 - delta')`. -/
theorem mixFactor_le_of_decorrelation {γ t₀ δ' : ℝ}
    (hdec : Real.exp (-(γ * t₀)) ≤ δ') (hδ' : δ' < 1) :
    mixFactor γ t₀ ≤ (1 + δ') / (1 - δ') := by
  have he := Real.exp_pos (-(γ * t₀))
  have hxn : 0 < 1 - Real.exp (-(γ * t₀)) := by linarith
  have hdn : 0 < 1 - δ' := by linarith
  unfold mixFactor
  rw [div_le_div_iff₀ hxn hdn]
  nlinarith [hdec, he]

/-- **Layer 3, step 2 (Chebyshev).** If the variance of the sample mean of `N` configurations is at
most `B^2 / N * c`, then at level `delta` the deviation `eps = B sqrt (c / (N delta))` satisfies
`variance / eps^2 ≤ delta`, which is the Chebyshev bound with the inflation `c` folded in. -/
theorem chebyshev_ratio_le {N : ℕ} {B c δ varMean : ℝ} (hN : 0 < N) (hB : 0 < B)
    (hc : 0 < c) (hδ : 0 < δ)
    (hVar : varMean ≤ B ^ 2 / (N : ℝ) * c) :
    varMean / (B * Real.sqrt (c / ((N : ℝ) * δ))) ^ 2 ≤ δ := by
  have hN' : (0 : ℝ) < (N : ℝ) := by exact_mod_cast hN
  have hcd : 0 ≤ c / ((N : ℝ) * δ) := by positivity
  have hsq : (B * Real.sqrt (c / ((N : ℝ) * δ))) ^ 2 = B ^ 2 * (c / ((N : ℝ) * δ)) := by
    rw [mul_pow, Real.sq_sqrt hcd]
  have hpos : 0 < B ^ 2 * (c / ((N : ℝ) * δ)) := by positivity
  rw [hsq, div_le_iff₀ hpos]
  have heq : δ * (B ^ 2 * (c / ((N : ℝ) * δ))) = B ^ 2 / (N : ℝ) * c := by
    field_simp
  rw [heq]
  exact hVar

/-- **Layer 3: the certificate with the mixing hypothesis in place of independence.** For a chain
with spectral gap `gamma` sampled at separation `t0 > 0`, with `exp (-gamma t0) ≤ delta'` and
`delta' < 1`, and a sample mean whose variance is at most the inflated `B^2 / N * mixFactor gamma t0`,
the deviation `eps = B sqrt (mixFactor gamma t0 / (N delta))` is exceeded with probability at most
`delta` (Chebyshev). This is the statement a proved mixing bound would discharge; nothing here
supplies `gamma`. -/
theorem mixing_certificate {N : ℕ} {B γ t₀ δ δ' varMean : ℝ} (hN : 0 < N) (hB : 0 < B)
    (hδ : 0 < δ) (hγt : 0 < γ * t₀) (hdec : Real.exp (-(γ * t₀)) ≤ δ') (hδ' : δ' < 1)
    (hVar : varMean ≤ B ^ 2 / (N : ℝ) * mixFactor γ t₀) :
    varMean / (B * Real.sqrt (mixFactor γ t₀ / ((N : ℝ) * δ))) ^ 2 ≤ δ :=
  chebyshev_ratio_le hN hB (mixFactor_pos hγt) hδ hVar

/-- The two exponent conventions agree: for the sum of `N` centred variables with `c = (B/2)^2`,
Hoeffding's exponent at sum-deviation `N eps` is `2 N eps^2 / B^2`, the mean convention used in
`HoeffdingTail`. -/
theorem hoeffding_mean_exp_arg_eq {N : ℕ} {B eps : ℝ} (hN : 0 < N) (hB : 0 < B) :
    ((N : ℝ) * eps) ^ 2 / (2 * (N : ℝ) * ((B / 2) ^ 2)) = 2 * (N : ℝ) * eps ^ 2 / B ^ 2 := by
  have hN' : (0 : ℝ) < (N : ℝ) := by exact_mod_cast hN
  field_simp

/-! ## Layer 2, derived from Mathlib's Hoeffding inequality

Mathlib carries the two ingredients of Hoeffding's inequality, so the statistical input of layer 2
does not have to be posited. `ProbabilityTheory.hasSubgaussianMGF_of_mem_Icc` is Hoeffding's lemma
(a centred random variable bounded in `[a, b]` is sub-Gaussian with parameter `((b - a) / 2) ^ 2`)
and `ProbabilityTheory.HasSubgaussianMGF.measure_sum_range_ge_le_of_iIndepFun` is Hoeffding's
inequality for a sum of independent sub-Gaussian variables. Composing them, and applying the
one-sided bound to the sum and to its negative, gives the two-sided deviation bound below.

The only assumption left is `iIndepFun`, the independence of the configurations, which is exactly
what a mixing bound would have to replace. -/

open MeasureTheory ProbabilityTheory in
/-- **Hoeffding's inequality for bounded independent configurations**, derived rather than assumed.
If `X 0, X 1, …` are independent with values in `[a, B]`, the sample sum of the centred variables
deviates from zero by more than `eps` with probability at most `2 exp (-eps^2 / (2 N c))`, where
`c = ((‖B - a‖₊) / 2) ^ 2`. -/
theorem hoeffding_tail_of_iIndepFun {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    {N : ℕ} {a B eps : ℝ} (hε : 0 ≤ eps)
    {X : ℕ → Ω → ℝ} (h_indep : iIndepFun X μ)
    (h_meas : ∀ i, AEMeasurable (X i) μ)
    (h_bdd : ∀ i, ∀ᵐ ω ∂μ, X i ω ∈ Set.Icc a B) :
    μ.real {ω | eps ≤ |∑ i ∈ Finset.range N, (X i ω - μ[X i])|} ≤
      2 * Real.exp (-(eps ^ 2 / (2 * (N : ℝ) * (((‖B - a‖₊ / 2) ^ 2 : ℝ≥0) : ℝ)))) := by
  classical
  haveI : IsProbabilityMeasure μ := h_indep.isProbabilityMeasure
  -- Hoeffding's lemma, at the parameter Mathlib returns
  have hcen : ∀ i, HasSubgaussianMGF (fun ω => X i ω - μ[X i]) ((‖B - a‖₊ / 2) ^ 2) μ :=
    fun i => hasSubgaussianMGF_of_mem_Icc (h_meas i) (h_bdd i)
  have hmeas_c : ∀ i, AEMeasurable (fun ω => X i ω - μ[X i]) μ :=
    fun i => (h_meas i).sub aemeasurable_const
  -- independence survives centring and negation
  have hindep_c : iIndepFun (fun i ω => X i ω - μ[X i]) μ :=
    h_indep.comp₀ (fun i y => y - μ[X i]) h_meas
      (fun i => aemeasurable_id.sub aemeasurable_const)
  have hindep_n : iIndepFun (fun i ω => -(X i ω - μ[X i])) μ :=
    hindep_c.comp₀ (fun _ y => -y) hmeas_c (fun _ => measurable_neg.aemeasurable)
  have hsub_n : ∀ i, HasSubgaussianMGF (fun ω => -(X i ω - μ[X i])) ((‖B - a‖₊ / 2) ^ 2) μ :=
    fun i => (hcen i).neg
  -- Hoeffding for the sum, on each side
  have hpos := HasSubgaussianMGF.measure_sum_range_ge_le_of_iIndepFun
    (X := fun i ω => X i ω - μ[X i]) hindep_c
    (c := ((‖B - a‖₊ / 2) ^ 2)) (n := N) (fun i _ => hcen i) hε
  have hneg := HasSubgaussianMGF.measure_sum_range_ge_le_of_iIndepFun
    (X := fun i ω => -(X i ω - μ[X i])) hindep_n
    (c := ((‖B - a‖₊ / 2) ^ 2)) (n := N) (fun i _ => hsub_n i) hε
  have hpos' : μ.real {ω | eps ≤ ∑ i ∈ Finset.range N, (X i ω - μ[X i])}
      ≤ Real.exp (-(eps ^ 2 / (2 * (N : ℝ) * (((‖B - a‖₊ / 2) ^ 2 : ℝ≥0) : ℝ)))) := by
    simpa only [Nat.cast_mul, Nat.cast_ofNat] using hpos
  have hneg' : μ.real {ω | eps ≤ -∑ i ∈ Finset.range N, (X i ω - μ[X i])}
      ≤ Real.exp (-(eps ^ 2 / (2 * (N : ℝ) * (((‖B - a‖₊ / 2) ^ 2 : ℝ≥0) : ℝ)))) := by
    simpa only [Nat.cast_mul, Nat.cast_ofNat, Finset.sum_neg_distrib] using hneg
  have hsub : {ω | eps ≤ |∑ i ∈ Finset.range N, (X i ω - μ[X i])|}
      ⊆ {ω | eps ≤ ∑ i ∈ Finset.range N, (X i ω - μ[X i])}
        ∪ {ω | eps ≤ -∑ i ∈ Finset.range N, (X i ω - μ[X i])} := by
    intro ω hω
    rcases le_abs.mp hω with h | h
    · exact Or.inl h
    · exact Or.inr h
  have hcR : (((‖B - a‖₊ / 2) ^ 2 : ℝ≥0) : ℝ) = ((‖B - a‖₊ : ℝ) / 2) ^ 2 := by
    push_cast
    ring
  calc μ.real {ω | eps ≤ |∑ i ∈ Finset.range N, (X i ω - μ[X i])|}
      ≤ μ.real ({ω | eps ≤ ∑ i ∈ Finset.range N, (X i ω - μ[X i])}
          ∪ {ω | eps ≤ -∑ i ∈ Finset.range N, (X i ω - μ[X i])}) := measureReal_mono hsub
    _ ≤ μ.real {ω | eps ≤ ∑ i ∈ Finset.range N, (X i ω - μ[X i])}
          + μ.real {ω | eps ≤ -∑ i ∈ Finset.range N, (X i ω - μ[X i])} := measureReal_union_le _ _
    _ ≤ Real.exp (-(eps ^ 2 / (2 * (N : ℝ) * (((‖B - a‖₊ / 2) ^ 2 : ℝ≥0) : ℝ))))
          + Real.exp (-(eps ^ 2 / (2 * (N : ℝ) * (((‖B - a‖₊ / 2) ^ 2 : ℝ≥0) : ℝ)))) := by
        linarith [hpos', hneg']
    _ = 2 * Real.exp (-(eps ^ 2 / (2 * (N : ℝ) * (((‖B - a‖₊ : ℝ) / 2) ^ 2)))) := by
        rw [hcR]; ring

open MeasureTheory ProbabilityTheory in
/-- **`HoeffdingTail` is discharged, not posited.** For independent configurations with values in
`[0, B]`, the deviation of the sample mean is at most the Hoeffding bound, so `HoeffdingTail` holds
for it with independence as the only assumption. The sum convention of Mathlib's lemma and the mean
convention of `HoeffdingTail` are bridged by `hoeffding_mean_exp_arg_eq`. -/
theorem hoeffdingTail_of_iIndepFun {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    {N : ℕ} {B eps : ℝ} (hN : 0 < N) (hB : 0 < B) (hε : 0 ≤ eps)
    {X : ℕ → Ω → ℝ} (h_indep : iIndepFun X μ)
    (h_meas : ∀ i, AEMeasurable (X i) μ)
    (h_bdd : ∀ i, ∀ᵐ ω ∂μ, X i ω ∈ Set.Icc (0 : ℝ) B) :
    HoeffdingTail N B eps
      (μ.real {ω | eps ≤ |(∑ i ∈ Finset.range N, (X i ω - μ[X i])) / (N : ℝ)|}) := by
  have hN' : (0 : ℝ) < (N : ℝ) := by exact_mod_cast hN
  have hεN : 0 ≤ (N : ℝ) * eps := by positivity
  have h := hoeffding_tail_of_iIndepFun (N := N) (a := 0) (B := B) (eps := (N : ℝ) * eps)
    hεN h_indep h_meas h_bdd
  have hnn : (‖B - (0 : ℝ)‖₊ : ℝ) = B := by
    rw [sub_zero]
    simp [Real.coe_nnabs, abs_of_pos hB]
  have hnorm : (((‖B - (0 : ℝ)‖₊ / 2) ^ 2 : ℝ≥0) : ℝ) = (B / 2) ^ 2 := by
    push_cast
    rw [hnn]
  rw [hnorm, hoeffding_mean_exp_arg_eq hN hB] at h
  have hset : {ω | eps ≤ |(∑ i ∈ Finset.range N, (X i ω - μ[X i])) / (N : ℝ)|}
      = {ω | (N : ℝ) * eps ≤ |∑ i ∈ Finset.range N, (X i ω - μ[X i])|} := by
    ext ω
    simp only [Set.mem_ofPred_eq, abs_div, abs_of_pos hN', le_div_iff₀ hN', mul_comm eps]
  unfold HoeffdingTail
  rw [hset]
  exact h

end LatticeGauge.EffectiveMassBound
