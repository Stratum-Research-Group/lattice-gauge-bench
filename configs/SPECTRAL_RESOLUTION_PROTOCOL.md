# Blind Spectral-Function Resolution Protocol (Tier 1)

## 1. Purpose
Quantify how many states SU(2) glueball correlators can actually support under realistic, correlated lattice noise—and specifically whether a two-state separation at $N_\tau = 8$ is recoverable at $30{,}000$ configurations (gating Tier 2).

## 2. Data & Covariance Inventory
- **Full per-configuration ensembles (full $C(t, t')$ covariance recoverable):**
  - `build/su2_diag_2509_20x26_extra.bin`: $\beta = 2.509$, $L_t = 20, L = 26$, $N_{\text{meas}} = 16{,}000$, channels `a1_ops` ($0^{++}$, 15 ops), `e1_ops`/`e2_ops` ($2^{++}$, 9 ops each), `poly_odd` (9 ops).
  - `build/su2_diag_255_24x24.bin`: $\beta = 2.550$, $L_t = 24, L = 24$, $N_{\text{meas}} = 3{,}000$, same channels.
- **Summary-only ensembles (diagonal errors only, not used for primary covariance):**
  - `runs/su2_gate06.json`: $\beta = 2.509$ (`20x22^3`, `20x26^3`) and $\beta = 2.600$ (`30^4`, `30x36^3`).

## 3. Noise Model
Synthetic correlators are generated as:
$$C_{\text{syn}}(t) = \int_0^\infty K(t, \omega)\,\rho_{\text{true}}(\omega)\,d\omega + \eta(t), \quad \eta \sim \mathcal{N}(0, \Sigma)$$
where $K(t, \omega) = \cosh\!\big(\omega (L_t/2 - t)\big) / \sinh(\omega L_t/2)$ and $\Sigma_{t,t'}$ is the blocked covariance matrix of the $0^{++}$ (and $2^{++}$) correlator from `su2_diag_2509_20x26_extra.bin` (scaled by $N_{\text{ref}} / N_{\text{meas}}$ for $N_{\text{meas}} \in \{3000, 16000, 30000\}$).

## 4. Pre-Registered Resolution Criterion (Pass Line)
A two-state spectrum $\rho_{\text{true}}(\omega) = A_1 \delta(\omega - m_1) + A_2 \delta(\omega - m_2)$ ($m_1 < m_2$) is **RESOLVED** by an inversion method if and only if, across $N_{\text{trials}} = 50$ independent noise realizations:
1. **Bimodality:** $\hat{\rho}(\omega)$ has two distinct local maxima $\hat{m}_1 < \hat{m}_2$ in $\omega \in [0.1, 3.0]$ with a valley $\hat{\rho}(\omega_{\min}) < 0.5\,\min(\hat{\rho}(\hat{m}_1), \hat{\rho}(\hat{m}_2))$ between them in $\ge 80\%$ of trials.
2. **Mass accuracy:** $|\hat{m}_1 - m_1|/m_1 \le 0.15$ and $|\hat{m}_2 - m_2|/m_2 \le 0.15$ in $\ge 80\%$ of trials.
3. **False-positive control:** On a 1-state injection ($A_2 = 0$), the method produces a spurious second peak passing the valley criterion in $\le 10\%$ of trials.

## 5. Blindness Architecture
1. `analysis/spectral_blind_inject.py`: writes `out/spectral_blind/correlators.json` (inputs only: $t$, $C(t)$, $\Sigma$) and `out/spectral_blind/truth.json` (ground truth, never read by the inverter).
2. `analysis/spectral_invert.py`: reads only `correlators.json` (plus real ensembles for the physics run) and writes `out/spectral_blind/reconstructions.json`.
3. `analysis/spectral_score.py`: reads `truth.json` and `reconstructions.json` and outputs `out/spectral_blind/scorecard.json`.

## 6. Gate Interpretation & Usable Configuration
- **Scope of the $N_\tau = 8$ kill:** The $N_\tau = 8$ failure (`0%–4%` bimodal, `0%` accurate) closes **temporal spectral reconstruction from isotropic $N_\tau = 8$ ensembles** at `30,000` configurations. It does **not** rule out anisotropic lattices ($a_\tau \ll a_s$) or spatial screening-mass measurements above $T_c$.
- **Method selection:**
  - **Tikhonov NNLS** (`28.0%` false-positive rate on the $L_t=20$ 1-state control) is **not usable** on real data without a stronger prior.
  - **Backus-Gilbert** (`4.0%` FP on 1-state, `0%–2%` 2-state bimodality) acts as a **lower bound**, not a multi-state reconstruction.
  - **Useful positive:** At $L_t = 20$ (`30,000` configs), a gap-2.0 two-state spectrum is detectable (`76%` bimodal, `20%` mass accuracy), which is sufficient for a qualitative excited-state drainage check on the $\beta = 2.600$ `30^4` and `30x36^3` torelon ($a\sqrt{\sigma}$) correlators.
