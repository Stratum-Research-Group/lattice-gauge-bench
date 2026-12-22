# Cross-Ensemble Diagnostic for $a_1^{++}$

**Date.** 22 December 2026.

**Scope.** This note documents the three explanations tested and rejected for the `12%` spread across $a_1^{++}$ extractions and the `2.1σ` volume split at $\beta = 2.600$. Fixing the model choice (2-state correlated GLS, `t = 0..6`, `meas_v2`) is what makes `3.879 ± 0.105` ($\beta = 2.509$) and `3.786 ± 0.131` ($\beta = 2.600$) quotable; neither number is a precision measurement of the continuum ratio.

---

## 1. The $a_1^{++}$–Torelon Crossing (Rejected)

Both small boxes (`20x22^3` at $\beta = 2.509$ and `30^4` at $\beta = 2.600$) sit near $E_{\text{tor}} = m(0^{++})$, i.e. $L\sqrt{\sigma} \approx 3.8$.

- **Why rejected:** In all four boxes, the $a_1^{++}$ ground state is mode `0` with contractible fraction `0.9977` to `0.9999`. A `0.23%` admixture with a state `0.018` away shifts the mass by `4e-5`, whereas the split is `0.035`. Moving $a_1^{++}$ by `0.035` would require a winding amplitude fraction of order `2`.
- **Recorded failed prediction (not to be re-proposed):** Had the crossing been responsible, dropping winding operators would have moved `20x22^3` up by `+0.023` (plateau) or `+0.028` (GLS), and `30^4` down by `-0.021` or `-0.035`.

---

## 2. The 1-State Model as an Alternative Extraction (Rejected)

- **Why rejected:** The 1-state model fails at `2.600_30x36^3` over the full window (`chi2/dof = 9.03` at `t = 2..6` and `11.53` at `t = 2..5`), and runs high at `2.509 L=26` on its own `t = 3..4` slices.

---

## 3. A Bad Chunk at $\beta = 2.600$ (Rejected)

Per-chunk plaquette over all `26` chunks of `500` measurements per box:

| Box | Chunks | Median plaquette | Std | `max\|z\|` |
| --- | --- | --- | --- | --- |
| `30^4` | `26` | `0.717171` | `0.000312` | `2.32` |
| `30x36^3` | `26` | `0.717182` | `0.000258` | `1.98` |

- The medians agree to `1.1e-5`, ruling out a $\beta$ offset between the boxes.
- Over `26` chunks, the expected largest deviation of a normal sample is `~2.2`, so `2.32` and `1.98` are ordinary.
- **Why plaquette is the right test:** A chunk `0.01%` off the common plaquette stands out at `7.7σ`, whereas per-chunk masses have almost no power (one chunk is `3.85%` of the data, so a `0.035` pooled shift would require that chunk to be off by `0.91` in $a m_0$).

### Per-chunk $\tau_{\text{int}}$

Running `analysis/autocorrelation_tau_int.py` on the `30^4` bin glob gives `26` chunks with median $\tau_{\text{int}} = 2.068$ and max `2.069` ($N_{\text{eff}} = 3141$ to `3144`). At stride `3`, that is `6.2` sweeps, matching the pooled `6.14` and `6.63` already recorded—confirming the two estimators agree and no chunk is stuck.

---

## Open Item

`gate06` still flags `2.600_30^4` on both channels—the $a\sqrt{\sigma}$ match at `3.51σ` (and in `failed_criteria`) and the $a m_0$ match at `1.96σ`—while `30x36^3` passes both at `2.06` and `0.33`.

The plaquette and $\tau_{\text{int}}$ checks rule out a thermal or chunk-level cause, not an analysis-level one. This remains the one recorded discrepancy sitting under the quoted numbers.
