/-
  Variational GEVP & Effective-Mass Positivity Core
  Formalizes finite-dimensional spectral positivity:
  1. For any non-negative spectral weights `w k >= 0` and eigenvalues `0 <= lam k`,
     the correlator `C(t) = sum_k w_k * lam_k^t` is non-negative and monotonically non-increasing
     when `lam_k <= 1` (`0 <= C(t + 1) <= C(t)`).
  2. Consequently, the effective-mass numerator `C(t) - C(t + 1) >= 0` (meaning `m_eff(t) >= 0`).
  Zero `sorry`, zero custom axioms.
-/
import LatticeGauge.ReflectionPositivity
import LatticeGauge.TransferMatrixGap

namespace LatticeGauge

/-- Spectral correlator `C(t) = \sum_{k < M} w_k * lam_k^t`. -/
def spectralCorr (M : Nat) (w lam : Nat → Int) (t : Nat) : Int :=
  sumFin M (fun k => w k * (lam k) ^ t)

/-- Spectral correlator is non-negative for all `t` when `w_k >= 0` and `0 <= lam_k <= 1`. -/
theorem spectralCorr_nonneg (M : Nat) (w lam : Nat → Int)
    (hw : ∀ k, k < M → 0 ≤ w k)
    (hlam0 : ∀ k, k < M → 0 ≤ lam k)
    (hlam1 : ∀ k, k < M → lam k ≤ 1)
    (t : Nat) :
    0 ≤ spectralCorr M w lam t := by
  apply sumFin_nonneg
  intro k hk
  have hpow := (transfer_contraction_bound (lam k) (hlam0 k hk) (hlam1 k hk) t).1
  exact Int.mul_nonneg (hw k hk) hpow

private theorem spectralCorr_sub_eq (M : Nat) (w lam : Nat → Int) (t : Nat) :
    sumFin M (fun k => w k * ((lam k) ^ t - (lam k) ^ (t + 1))) =
    spectralCorr M w lam t - spectralCorr M w lam (t + 1) := by
  induction M with
  | zero => simp [sumFin, spectralCorr]
  | succ m ih =>
    simp only [sumFin, spectralCorr] at ih ⊢
    rw [ih]
    simp only [Int.mul_sub]
    omega

/-- Monotonicity of positive-spectral correlators: `C(t + 1) <= C(t)` (so `m_eff(t) >= 0`). -/
theorem spectralCorr_monotone (M : Nat) (w lam : Nat → Int)
    (hw : ∀ k, k < M → 0 ≤ w k)
    (hlam0 : ∀ k, k < M → 0 ≤ lam k)
    (hlam1 : ∀ k, k < M → lam k ≤ 1)
    (t : Nat) :
    spectralCorr M w lam (t + 1) ≤ spectralCorr M w lam t := by
  have hdiff : 0 ≤ sumFin M (fun k => w k * ((lam k) ^ t - (lam k) ^ (t + 1))) := by
    apply sumFin_nonneg
    intro k hk
    have hdec : (lam k) ^ (t + 1) ≤ (lam k) ^ t :=
      transfer_monotone_decay (lam k) (hlam0 k hk) (hlam1 k hk) t
    have hsub : 0 ≤ (lam k) ^ t - (lam k) ^ (t + 1) := Int.sub_nonneg_of_le hdec
    exact Int.mul_nonneg (hw k hk) hsub
  rw [spectralCorr_sub_eq] at hdiff
  exact Int.le_of_sub_nonneg hdiff

end LatticeGauge
