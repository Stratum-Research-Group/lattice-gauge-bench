/-
  4D Lattice Gauge Transformations & Exact Wilson Plaquette Gauge Invariance
  Zero `sorry`, zero custom axioms.
-/
import LatticeGauge.SU2Quat

namespace LatticeGauge

namespace Quat

theorem mul_assoc (a b c : Quat Int) : mul (mul a b) c = mul a (mul b c) := by
  simp only [mul, Quat.mk.injEq]
  refine ⟨by grind, by grind, by grind, by grind⟩

theorem mul_unit_left (a : Quat Int) : mul unit a = a := by
  cases a
  simp [mul, unit]

theorem mul_unit_right (a : Quat Int) : mul a unit = a := by
  cases a
  simp [mul, unit]

theorem mul_conj_right (g : Quat Int) (hg : normSq g = 1) : mul g (conj g) = unit := by
  simp only [mul, conj, unit, Quat.mk.injEq]
  simp only [normSq, dot] at hg
  refine ⟨by grind, by grind, by grind, by grind⟩

theorem mul_conj_left (g : Quat Int) (hg : normSq g = 1) : mul (conj g) g = unit := by
  simp only [mul, conj, unit, Quat.mk.injEq]
  simp only [normSq, dot] at hg
  refine ⟨by grind, by grind, by grind, by grind⟩

theorem conj_mul (a b : Quat Int) : conj (mul a b) = mul (conj b) (conj a) := by
  simp only [conj, mul, Quat.mk.injEq]
  refine ⟨by grind, by grind, by grind, by grind⟩

/-- Exact SU(2) trace cyclicity / conjugation invariance:
    `dot (mul g a) (mul g b) = normSq g * dot a b`, so for unit `g` (`normSq g = 1`),
    left-multiplying by `g` preserves inner products (and thus Wilson plaquette traces). -/
theorem dot_mul_left (g a b : Quat Int) : dot (mul g a) (mul g b) = normSq g * dot a b := by
  simp only [dot, mul, normSq]
  grind

/-- Right-multiplication by `g` also scales `dot` by `normSq g`. -/
theorem dot_mul_right (a b g : Quat Int) : dot (mul a g) (mul b g) = normSq g * dot a b := by
  simp only [dot, mul, normSq]
  grind

/-- Exact Wilson Plaquette Gauge Invariance:
    Under `U_mu(x) -> g(x) * U_mu(x) * conj(g(x+mu))` with unit `g`,
    the plaquette trace `dot (U_mu(x) U_nu(x+mu)) (U_nu(x) U_mu(x+nu))` is identically invariant. -/
theorem wilson_plaquette_gauge_invariant
    (u_mu_x u_nu_xmu u_nu_x u_mu_xnu : Quat Int)
    (gx gx_mu gx_nu gx_munu : Quat Int)
    (hgx : normSq gx = 1) (hgx_mu : normSq gx_mu = 1)
    (hgx_nu : normSq gx_nu = 1) (hgx_munu : normSq gx_munu = 1) :
    let u1' := mul (mul gx u_mu_x) (conj gx_mu)
    let u2' := mul (mul gx_mu u_nu_xmu) (conj gx_munu)
    let u3' := mul (mul gx u_nu_x) (conj gx_nu)
    let u4' := mul (mul gx_nu u_mu_xnu) (conj gx_munu)
    dot (mul u1' u2') (mul u3' u4') = dot (mul u_mu_x u_nu_xmu) (mul u_nu_x u_mu_xnu) := by
  dsimp only
  have h12 : mul (mul (mul gx u_mu_x) (conj gx_mu)) (mul (mul gx_mu u_nu_xmu) (conj gx_munu)) =
      mul (mul gx (mul u_mu_x u_nu_xmu)) (conj gx_munu) := by
    rw [mul_assoc (mul gx u_mu_x) (conj gx_mu)]
    rw [← mul_assoc (conj gx_mu) (mul gx_mu u_nu_xmu) (conj gx_munu)]
    rw [← mul_assoc (conj gx_mu) gx_mu u_nu_xmu]
    rw [mul_conj_left gx_mu hgx_mu, mul_unit_left]
    simp only [mul_assoc]
  have h34 : mul (mul (mul gx u_nu_x) (conj gx_nu)) (mul (mul gx_nu u_mu_xnu) (conj gx_munu)) =
      mul (mul gx (mul u_nu_x u_mu_xnu)) (conj gx_munu) := by
    rw [mul_assoc (mul gx u_nu_x) (conj gx_nu)]
    rw [← mul_assoc (conj gx_nu) (mul gx_nu u_mu_xnu) (conj gx_munu)]
    rw [← mul_assoc (conj gx_nu) gx_nu u_mu_xnu]
    rw [mul_conj_left gx_nu hgx_nu, mul_unit_left]
    simp only [mul_assoc]
  rw [h12, h34, dot_mul_right, normSq_conj, hgx_munu, Int.one_mul, dot_mul_left, hgx, Int.one_mul]

end Quat

end LatticeGauge
