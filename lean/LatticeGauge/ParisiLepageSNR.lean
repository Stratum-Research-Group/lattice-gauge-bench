/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib

/-!
# Parisi–Lepage Exponential Signal-to-Noise Decay

This module formalizes the Parisi–Lepage signal-to-noise ratio (SNR) bound
for Euclidean lattice correlators:
1. If the signal decays as $|S(t)| \le C_s e^{-m t}$ and the noise standard
   deviation is bounded below by $\sigma(t) \ge c_n e^{-m_{\mathrm{noise}} t}$
   ($c_n > 0$), then $\mathrm{SNR}(t) = |S(t)| / \sigma(t) \le (C_s / c_n) e^{-(m - m_{\mathrm{noise}}) t}$.
2. For glueball correlators ($m_{\mathrm{noise}} = 0$), $\mathrm{SNR}(t) \le (C_s / c_n) e^{-m t}$.
-/

namespace LatticeGauge.ParisiLepageSNR

/-- **Parisi–Lepage Signal-to-Noise Bound**:
    If `|S t| ≤ C_s * exp (-m * t)` and `c_n * exp (-m_noise * t) ≤ σ t` with `c_n > 0`,
    then `|S t| / σ t ≤ (C_s / c_n) * exp (-(m - m_noise) * t)`. -/
theorem parisi_lepage_snr_bound
    (C_s c_n m m_noise t S_t σ_t : ℝ)
    (hCs : 0 ≤ C_s) (hcn : 0 < c_n)
    (hS : |S_t| ≤ C_s * Real.exp (-m * t))
    (hσ : c_n * Real.exp (-m_noise * t) ≤ σ_t) :
    |S_t| / σ_t ≤ (C_s / c_n) * Real.exp (-(m - m_noise) * t) := by
  have h_exp_pos : 0 < Real.exp (-m_noise * t) := Real.exp_pos _
  have hσ_pos : 0 < σ_t := lt_of_lt_of_le (mul_pos hcn h_exp_pos) hσ
  calc |S_t| / σ_t
      ≤ (C_s * Real.exp (-m * t)) / (c_n * Real.exp (-m_noise * t)) :=
        div_le_div₀ (mul_nonneg hCs (Real.exp_pos _).le) hS (mul_pos hcn h_exp_pos) hσ
    _ = (C_s / c_n) * (Real.exp (-m * t) / Real.exp (-m_noise * t)) := by ring
    _ = (C_s / c_n) * Real.exp (-m * t - (-m_noise * t)) := by
        rw [Real.exp_sub]
    _ = (C_s / c_n) * Real.exp (-(m - m_noise) * t) := by
        ring_nf

/-- **Glueball SNR Exponential Decay** (`m_noise = 0`):
    When the vacuum/disconnected variance is time-independent (`c_n ≤ σ_t`),
    the signal-to-noise ratio decays as `(C_s / c_n) * exp (-m * t)`. -/
theorem glueball_snr_exponential_decay
    (C_s c_n m t S_t σ_t : ℝ)
    (hCs : 0 ≤ C_s) (hcn : 0 < c_n)
    (hS : |S_t| ≤ C_s * Real.exp (-m * t))
    (hσ : c_n ≤ σ_t) :
    |S_t| / σ_t ≤ (C_s / c_n) * Real.exp (-m * t) := by
  have h := parisi_lepage_snr_bound C_s c_n m 0 t S_t σ_t hCs hcn hS (by simpa using hσ)
  simpa using h

end LatticeGauge.ParisiLepageSNR
