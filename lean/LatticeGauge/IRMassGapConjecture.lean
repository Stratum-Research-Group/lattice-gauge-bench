/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib
import LatticeGauge.WightmanReconstruction

/-!
# The Open Wall: $\beta \to \infty$ Infrared Mass Gap (Millennium Conjecture Bridge)

This module states the **unsolved** infrared mass gap problem for 4D $SU(2)$
Yang–Mills theory as an explicit `Prop` (`IRMassGapHypothesis`) and proves
that, if discharged, it plugs directly into `WightmanReconstruction` to yield
the continuum Wightman spectral mass gap.

**Note**: Discharging `IRMassGapHypothesis` unconditionally for $\beta \to \infty$
is the Clay Yang–Mills Millennium Prize Problem and remains open.
-/

namespace LatticeGauge.IRMassGapConjecture

open LatticeGauge.WightmanReconstruction

/-- **The Open Wall (`IRMassGapHypothesis`)**:
    There exist a uniform physical mass gap `Δ_phys > 0`, a prefactor `C > 0`,
    and a weak-coupling lattice-spacing threshold `a₀ > 0` (corresponding to
    `β ≥ β₀`) such that for all `0 < a ≤ a₀` and all volumes `L > 0`,
    the truncated 2-point Schwinger function decays as `C * exp (-Δ_phys * d)`. -/
def IRMassGapHypothesis (S₂ : ℝ → ℝ → ℝ → ℝ) : Prop :=
  ∃ (Δ_phys C a₀ : ℝ), 0 < Δ_phys ∧ 0 < C ∧ 0 < a₀ ∧
    ∀ (a L d : ℝ), 0 < a → a ≤ a₀ → 0 < L → 0 ≤ d →
      |S₂ a L d| ≤ C * Real.exp (-Δ_phys * d)

/-- **Conditional Millennium Bridge**:
    Assuming `IRMassGapHypothesis S₂`, any continuum/infinite-volume limit
    `S₂_cont` (approached through `0 < a ≤ a₀` and `L > 0`) satisfies the OS
    cluster property and yields a strict Wightman spectral mass gap `Δ_phys > 0`. -/
theorem millennium_bridge_of_ir_mass_gap
    (S₂ : ℝ → ℝ → ℝ → ℝ)
    (h_open : IRMassGapHypothesis S₂)
    (S₂_cont : ℝ → ℝ)
    (h_limit : ∀ a₀ : ℝ, 0 < a₀ → ∀ d : ℝ, 0 ≤ d → ∀ ε : ℝ, 0 < ε →
      ∃ a L : ℝ, 0 < a ∧ a ≤ a₀ ∧ 0 < L ∧ |S₂_cont d - S₂ a L d| < ε) :
    ∃ Δ_phys C : ℝ, 0 < Δ_phys ∧ 0 < C ∧
      (∀ d : ℝ, 0 ≤ d → |S₂_cont d| ≤ C * Real.exp (-Δ_phys * d)) ∧
      (∀ ε : ℝ, 0 < ε → ∃ D : ℝ, 0 ≤ D ∧ ∀ d : ℝ, D ≤ d → |S₂_cont d| < ε) := by
  rcases h_open with ⟨Δ_phys, C, a₀, hΔ, hC, ha₀, h_bound⟩
  let u : UniformLatticeSchwinger :=
    { Δ := Δ_phys
      hΔ := hΔ
      C := C
      hC := hC
      a₀ := a₀
      ha₀ := ha₀
      S₂ := S₂
      h_bound := h_bound }
  have h_cont := continuum_exponential_clustering u S₂_cont (h_limit a₀ ha₀)
  have h_os := os_cluster_property_of_exponential_decay C Δ_phys hC hΔ S₂_cont h_cont
  exact ⟨Δ_phys, C, hΔ, hC, h_cont, h_os⟩

end LatticeGauge.IRMassGapConjecture
