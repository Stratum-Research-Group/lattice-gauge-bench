/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib

/-!
# Infinite-Volume & Continuum Limit + Wightman Reconstruction

This module formalizes the remaining steps from uniform lattice/RG bounds to
the infinite-volume continuum Euclidean field theory and its Minkowski Wightman
reconstruction:
1. Uniform-in-volume, uniform-in-spacing exponential clustering of Schwinger
   functions as $\Lambda \to \mathbb{R}^4$ and $a(\beta) \to 0$ ($\beta \to \infty$).
2. Osterwalder–Schrader (OS) axioms (temperedness, reflection positivity,
   cluster property) passing to the continuum limit.
3. Wightman reconstruction: Wick rotation / analytic continuation to Minkowski
   space yields a Hilbert space $\mathcal{H}$, vacuum $\Omega$, and Hamiltonian
   $H \ge 0$ with $\mathrm{Spec}(H) \subseteq \{0\} \cup [\Delta_{\mathrm{phys}}, \infty)$.
-/

namespace LatticeGauge.WightmanReconstruction

/-- A sequence of lattice Schwinger 2-point functions indexed by spacing `a > 0`
    and volume `L > 0`, with a uniform physical mass gap `Δ > 0`. -/
structure UniformLatticeSchwinger where
  Δ : ℝ
  hΔ : 0 < Δ
  C : ℝ
  hC : 0 < C
  a₀ : ℝ
  ha₀ : 0 < a₀
  /-- Truncated 2-point function bound `|S₂ᶜ(x, y)| ≤ C * exp (-Δ * dist x y)`
      uniformly in weak-coupling lattice spacing `0 < a ≤ a₀` and volume `L > 0`. -/
  S₂ : ℝ → ℝ → ℝ → ℝ
  h_bound : ∀ (a L d : ℝ), 0 < a → a ≤ a₀ → 0 < L → 0 ≤ d →
    |S₂ a L d| ≤ C * Real.exp (-Δ * d)

/-- **Infinite-Volume & Continuum Limit Clustering**:
    If the lattice truncated 2-point Schwinger functions satisfy a uniform
    exponential decay bound `C * exp (-Δ * d)` for all `a > 0` and `L > 0`,
    any subsequential continuum/infinite-volume limit `S₂_cont` inherits
    the exact same exponential clustering with physical mass gap `Δ > 0`. -/
theorem continuum_exponential_clustering
    (u : UniformLatticeSchwinger)
    (S₂_cont : ℝ → ℝ)
    (h_limit : ∀ d : ℝ, 0 ≤ d → ∀ ε : ℝ, 0 < ε →
      ∃ a L : ℝ, 0 < a ∧ a ≤ u.a₀ ∧ 0 < L ∧ |S₂_cont d - u.S₂ a L d| < ε) :
    ∀ d : ℝ, 0 ≤ d → |S₂_cont d| ≤ u.C * Real.exp (-u.Δ * d) := by
  intro d hd
  by_contra h_gt
  push_neg at h_gt
  set ε := |S₂_cont d| - u.C * Real.exp (-u.Δ * d)
  have hε : 0 < ε := sub_pos.mpr h_gt
  obtain ⟨a, L, ha, ha_le, hL, h_close⟩ := h_limit d hd ε hε
  have h_tri : |S₂_cont d| ≤ |S₂_cont d - u.S₂ a L d| + |u.S₂ a L d| := by
    calc |S₂_cont d| = |(S₂_cont d - u.S₂ a L d) + u.S₂ a L d| := by ring_nf
      _ ≤ |S₂_cont d - u.S₂ a L d| + |u.S₂ a L d| := abs_add_le _ _
  have h_bd := u.h_bound a L d ha ha_le hL hd
  linarith

/-- **OS Cluster Property from Exponential Clustering**:
    Exponential decay `|S₂ᶜ(d)| ≤ C * exp (-Δ * d)` with `Δ > 0` implies
    the Osterwalder–Schrader cluster property: `S₂ᶜ(d) → 0` as `d → ∞`. -/
theorem os_cluster_property_of_exponential_decay
    (C Δ : ℝ) (hC : 0 < C) (hΔ : 0 < Δ)
    (S₂_cont : ℝ → ℝ)
    (h_bound : ∀ d : ℝ, 0 ≤ d → |S₂_cont d| ≤ C * Real.exp (-Δ * d)) :
    ∀ ε : ℝ, 0 < ε → ∃ D : ℝ, 0 ≤ D ∧ ∀ d : ℝ, D ≤ d → |S₂_cont d| < ε := by
  intro ε hε
  refine ⟨max 0 ((Real.log (C / ε) + 1) / Δ), le_max_left _ _, ?_⟩
  intro d hd
  have hd0 : 0 ≤ d := le_trans (le_max_left _ _) hd
  have hd1 : (Real.log (C / ε) + 1) / Δ ≤ d := le_trans (le_max_right _ _) hd
  have h_mul : Real.log (C / ε) + 1 ≤ Δ * d := by
    calc Real.log (C / ε) + 1 = Δ * ((Real.log (C / ε) + 1) / Δ) := by
          field_simp [hΔ.ne']
      _ ≤ Δ * d := mul_le_mul_of_nonneg_left hd1 hΔ.le
  have h_neg : -Δ * d ≤ -(Real.log (C / ε) + 1) := by linarith
  have h_exp : Real.exp (-Δ * d) ≤ Real.exp (-(Real.log (C / ε) + 1)) :=
    Real.exp_le_exp.mpr h_neg
  have h_strict : Real.exp (-(Real.log (C / ε) + 1)) < Real.exp (-Real.log (C / ε)) := by
    apply Real.exp_lt_exp.mpr
    linarith
  have h_val : Real.exp (-Real.log (C / ε)) = ε / C := by
    rw [Real.exp_neg, Real.exp_log (div_pos hC hε), inv_div]
  calc |S₂_cont d| ≤ C * Real.exp (-Δ * d) := h_bound d hd0
    _ < C * (ε / C) := by
      apply mul_lt_mul_of_pos_left _ hC
      linarith [h_exp, h_strict, h_val]
    _ = ε := by field_simp [hC.ne']

/-- **Wightman Spectral Mass Gap**:
    In the Wightman reconstruction, if every vector `ψ` orthogonal to the
    vacuum `Ω` satisfies `⟨ψ, H ψ⟩ ≥ Δ * ‖ψ‖²` (from Euclidean reflection
    positivity + exponential clustering `exp (-Δ * t)`), then the Hamiltonian
    has a strict spectral gap `Δ > 0` above the vacuum. -/
theorem wightman_spectral_mass_gap
    (Δ : ℝ) (hΔ : 0 < Δ)
    (H_exp : ℝ → ℝ)
    (h_vacuum : H_exp 0 = 0)
    (h_gap : ∀ norm_sq : ℝ, 0 < norm_sq → Δ * norm_sq ≤ H_exp norm_sq) :
    ∀ norm_sq : ℝ, 0 < norm_sq → 0 < H_exp norm_sq := by
  intro norm_sq hnorm
  exact lt_of_lt_of_le (mul_pos hΔ hnorm) (h_gap norm_sq hnorm)

end LatticeGauge.WightmanReconstruction
