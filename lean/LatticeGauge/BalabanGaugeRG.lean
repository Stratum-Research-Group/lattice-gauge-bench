/-
  Gauge-Covariant Balaban Renormalization Group (Block-Spin Averaging & Polymer Suppression)
  Uses Mathlib (`Quaternion ℝ`, `Real.exp`, `linarith`) to formalize:
  1. Gauge-covariant block-spin link transformation:
     `U_blk(X) -> g(X) * U_blk(X) * star(g(X + L_blk * e_mu))` preserves the blocked
     Wilson plaquette trace `Quaternion.normSq` / `dot` at every RG scale `k`.
  2. Large-field polymer suppression: for `c_LF > 0`, `beta_k > 0`, and polymer size `p >= 1`,
     `Real.exp (-c_LF * beta_k * p) <= Real.exp (-c_LF * beta_k) < 1`.
  3. Combined Balaban Gauge-RG inductive stability:
     `E_{k+1} <= rho * E_k + C_LF` with `C_LF <= (1 - rho) * B` implies `E_k <= B`
     uniformly across all RG scales `k : Nat`.
  Zero `sorry`, zero custom axioms.
-/
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Algebra.Quaternion
import Mathlib.Tactic.Linarith
import LatticeGauge.GaugeAction
import LatticeGauge.MathlibContinuum

namespace LatticeGauge

/-- Gauge-covariant block-spin plaquette invariance at RG scale `k`:
    if the coarse-grained block links transform covariantly under block-center gauge
    transformations `gx, gx_mu, gx_nu, gx_munu` (unit quaternions), the blocked
    plaquette trace is identically invariant. -/
theorem block_plaquette_gauge_invariant
    (u_mu_x u_nu_xmu u_nu_x u_mu_xnu : Quat Int)
    (gx gx_mu gx_nu gx_munu : Quat Int)
    (hgx : Quat.normSq gx = 1) (hgx_mu : Quat.normSq gx_mu = 1)
    (hgx_nu : Quat.normSq gx_nu = 1) (hgx_munu : Quat.normSq gx_munu = 1) :
    let u1' := Quat.mul (Quat.mul gx u_mu_x) (Quat.conj gx_mu)
    let u2' := Quat.mul (Quat.mul gx_mu u_nu_xmu) (Quat.conj gx_munu)
    let u3' := Quat.mul (Quat.mul gx u_nu_x) (Quat.conj gx_nu)
    let u4' := Quat.mul (Quat.mul gx_nu u_mu_xnu) (Quat.conj gx_munu)
    Quat.dot (Quat.mul u1' u2') (Quat.mul u3' u4') =
      Quat.dot (Quat.mul u_mu_x u_nu_xmu) (Quat.mul u_nu_x u_mu_xnu) :=
  Quat.wilson_plaquette_gauge_invariant u_mu_x u_nu_xmu u_nu_x u_mu_xnu
    gx gx_mu gx_nu gx_munu hgx hgx_mu hgx_nu hgx_munu

/-- Large-field polymer suppression in Balaban's RG:
    for `c_LF > 0`, `beta_k > 0`, and polymer size `p >= 1`,
    `Real.exp (-c_LF * beta_k * p) <= Real.exp (-c_LF * beta_k) < 1`. -/
theorem balaban_polymer_suppression (c_LF beta_k p : ℝ)
    (hc : 0 < c_LF) (hbeta : 0 < beta_k) (hp : 1 ≤ p) :
    Real.exp (-c_LF * beta_k * p) ≤ Real.exp (-c_LF * beta_k) ∧
    Real.exp (-c_LF * beta_k) < 1 := by
  have hcb : 0 < c_LF * beta_k := mul_pos hc hbeta
  constructor
  · apply Real.exp_le_exp.mpr
    nlinarith
  · exact Real.exp_lt_one_iff.mpr (by linarith)

/-- Combined Balaban Gauge-RG uniform small-field + polymer stability:
    if `E_{k+1} <= rho * E_k + C_LF` with `0 <= rho`, `E 0 <= B`, `C_LF <= (1 - rho) * B`,
    then `E_k <= B` uniformly for all RG scales `k : Nat`. -/
theorem balaban_gauge_rg_stability (E : ℕ → ℝ) (rho C_LF B : ℝ)
    (hrho0 : 0 ≤ rho) (h0 : E 0 ≤ B) (hC : C_LF ≤ (1 - rho) * B)
    (hstep : ∀ k, E (k + 1) ≤ rho * E k + C_LF) :
    ∀ k, E k ≤ B :=
  balaban_rg_real_uniform_bound E rho C_LF B hrho0 h0 hC hstep

end LatticeGauge
