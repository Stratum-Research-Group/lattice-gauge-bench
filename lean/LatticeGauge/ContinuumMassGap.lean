/-
  Balaban RG Stability -> Uniform Continuum Mass-Gap Survival
  Uses Mathlib (`Filter.Tendsto`, `le_of_tendsto`, `linarith`) to prove:
  1. Uniform RG gap lower bound: if `E_k <= B` across all RG scales `k : Nat` (from
     `balaban_rg_real_uniform_bound`) and `Delta k >= Delta0 - E k`, then `Delta k >= Delta0 - B > 0`.
  2. Continuum limit survival: if `Delta_phys n >= m_low > 0` for all `n >= N0` and
     `Tendsto Delta_phys atTop (nhds Delta_inf)`, then `Delta_inf >= m_low > 0`.
  Zero `sorry`, zero custom axioms.
-/
import Mathlib.Topology.Order.OrderClosed
import LatticeGauge.MathlibContinuum

open Filter

namespace LatticeGauge

/-- Uniform RG mass-gap lower bound:
    if the Balaban RG error satisfies `E_{k+1} <= rho * E_k + C` (`0 <= rho`, `C <= (1 - rho) * B`, `E 0 <= B`)
    and `Delta k >= Delta0 - E k`, then `Delta k >= Delta0 - B` for all RG scales `k : Nat`,
    and `0 < Delta k` whenever `B < Delta0`. -/
theorem balaban_rg_mass_gap_lower_bound
    (E Delta : ℕ → ℝ) (rho C B Delta0 : ℝ)
    (hrho0 : 0 ≤ rho) (h0 : E 0 ≤ B) (hC : C ≤ (1 - rho) * B)
    (hstep : ∀ k, E (k + 1) ≤ rho * E k + C)
    (hgap : ∀ k, Delta0 - E k ≤ Delta k)
    (hB : B < Delta0) :
    ∀ k, Delta0 - B ≤ Delta k ∧ 0 < Delta k := by
  intro k
  have hEk : E k ≤ B := balaban_rg_real_uniform_bound E rho C B hrho0 h0 hC hstep k
  have hgk : Delta0 - E k ≤ Delta k := hgap k
  constructor
  · linarith
  · linarith

/-- Continuum limit survival of the physical mass gap:
    if `Delta_phys n >= m_low` eventually as `n -> ∞` (`a_n -> 0`) with `0 < m_low`,
    and `Delta_phys` converges to `Delta_inf`, then `m_low <= Delta_inf` and `0 < Delta_inf`. -/
theorem continuum_mass_gap_survival
    (Delta_phys : ℕ → ℝ) (m_low Delta_inf : ℝ)
    (hm : 0 < m_low)
    (hevent : ∃ N0 : ℕ, ∀ n ≥ N0, m_low ≤ Delta_phys n)
    (htend : Tendsto Delta_phys atTop (nhds Delta_inf)) :
    m_low ≤ Delta_inf ∧ 0 < Delta_inf := by
  have h_le : m_low ≤ Delta_inf := by
    rcases hevent with ⟨N0, hN0⟩
    exact ge_of_tendsto htend (eventually_atTop.mpr ⟨N0, hN0⟩)
  exact ⟨h_le, lt_of_lt_of_le hm h_le⟩

end LatticeGauge
