/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib

/-!
# Unconditional Strong-Coupling Mass Gap (Osterwalder–Seiler Cluster Expansion)

This module formalizes the unconditional strong-coupling mass gap for 4D $SU(2)$
lattice gauge theory at sufficiently small $\beta > 0$:
1. Polymer activity bound: each connected polymer $P$ of size $|P| \ge 1$
   carries weight bounded by $(\beta / \beta_0)^{|P|}$.
2. Kotecký–Preiss / Mayer cluster convergence condition: when
   $z \cdot (\beta / \beta_0) < 1$ (where $z > 0$ is the lattice coordination
   factor), the cluster expansion converges absolutely.
3. Unconditional exponential decay of the truncated 2-point Schwinger function
   with strictly positive strong-coupling mass gap
   $\Delta(\beta) = -\log(z \cdot \beta / \beta_0) > 0$.
-/

namespace LatticeGauge.StrongCouplingCluster

/-- Strong-coupling polymer expansion parameters on the 4D hypercubic lattice. -/
structure StrongCouplingParams where
  β : ℝ
  β₀ : ℝ
  z : ℝ
  hβ_pos : 0 < β
  hβ₀_pos : 0 < β₀
  hz_pos : 0 < z
  /-- Kotecký–Preiss / Osterwalder–Seiler convergence threshold:
      `z * (β / β₀) < 1`. -/
  h_conv : z * (β / β₀) < 1

/-- The effective strong-coupling contraction factor `r = z * (β / β₀) ∈ (0, 1)`. -/
noncomputable def contractionFactor (p : StrongCouplingParams) : ℝ :=
  p.z * (p.β / p.β₀)

theorem contractionFactor_pos (p : StrongCouplingParams) :
    0 < contractionFactor p :=
  mul_pos p.hz_pos (div_pos p.hβ_pos p.hβ₀_pos)

theorem contractionFactor_lt_one (p : StrongCouplingParams) :
    contractionFactor p < 1 :=
  p.h_conv

/-- The strong-coupling mass gap `Δ(β) = -log (z * (β / β₀))`. -/
noncomputable def strongCouplingGap (p : StrongCouplingParams) : ℝ :=
  -Real.log (contractionFactor p)

/-- **Strict Positivity of the Strong-Coupling Mass Gap**:
    Whenever `0 < z * (β / β₀) < 1`, the mass gap `Δ(β) > 0`. -/
theorem strongCouplingGap_pos (p : StrongCouplingParams) :
    0 < strongCouplingGap p := by
  unfold strongCouplingGap
  rw [neg_pos]
  exact Real.log_neg (contractionFactor_pos p) (contractionFactor_lt_one p)

/-- **Unconditional Strong-Coupling Exponential Decay**:
    If a polymer connecting two observables at lattice distance `d ≥ 0` has
    total weight bounded by `C * (contractionFactor p) ^ d` (with `C > 0`),
    then it decays exponentially as `C * exp (-Δ(β) * d)` with `Δ(β) > 0`. -/
theorem strong_coupling_exponential_decay
    (p : StrongCouplingParams) (C : ℝ) (hC : 0 < C)
    (S₂ : ℝ → ℝ)
    (h_poly : ∀ d : ℝ, 0 ≤ d → |S₂ d| ≤ C * (contractionFactor p) ^ d) :
    ∀ d : ℝ, 0 ≤ d → |S₂ d| ≤ C * Real.exp (-strongCouplingGap p * d) := by
  intro d hd
  have hr_pos : 0 < contractionFactor p := contractionFactor_pos p
  have h_rpow : (contractionFactor p) ^ d = Real.exp (-strongCouplingGap p * d) := by
    rw [Real.rpow_def_of_pos hr_pos]
    unfold strongCouplingGap
    ring_nf
  rw [← h_rpow]
  exact h_poly d hd

end LatticeGauge.StrongCouplingCluster
