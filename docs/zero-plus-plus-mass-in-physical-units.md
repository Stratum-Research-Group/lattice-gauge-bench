# $0^{++}$ Glueball Mass in Physical Units ($m(0^{++})/\sqrt{\sigma}$)

**Date.** 22 December 2026.

**Scope.** This note records the $m(0^{++})/\sqrt{\sigma}$ ratio at $\beta = 2.509$ and $\beta = 2.600$ under a single, fixed extraction. It is **not** a precision measurement of the continuum ratio: the spread across extractions was `12%` until the model choice was fixed, and fixing it is what makes these two numbers quotable at all.

---

## Result

- **$m(0^{++}) / \sqrt{\sigma} = 3.879 \pm 0.105$** at $\beta = 2.509$
- **$m(0^{++}) / \sqrt{\sigma} = 3.786 \pm 0.131$** at $\beta = 2.600$ (Birge-scaled)

Difference: `-0.093 ± 0.168`. Both are consistent with each other and with Michael–Teper's `3.8`, with no variation larger than about `7%` between the two couplings.

---

## Extraction (Fixed)

- **Model:** 2-state correlated generalized least squares (GLS) over `t = 0..6`, using `40` jackknife blocks on `meas_v2` across all four boxes.
- **Why `t = 0..6`:** It is the only window that constrains two states. At $\beta = 2.509$, `L = 22`, `t = 1..6` gives `0.6771 ± 0.0481` with the second state poorly separated, and `t = 2..6` at `L = 26` is singular. The 2-state masses therefore have no `t_min` alternative.

### Per-box $a_1^{++}$ masses (`meas_v2`, 2-state GLS, `t = 0..6`)

| Box | $N$ | $a m(a_1^{++})$ |
| --- | --- | --- |
| `2.509` `L=22` | `16000` | `0.6760 ± 0.0281` |
| `2.509` `L=26` | `16000` | `0.7040 ± 0.0239` |
| `2.600` `L=30` | `13000` | `0.5272 ± 0.0118` |
| `2.600` `L=36` | `13000` | `0.4920 ± 0.0111` |

### Reproducing the four fits

The four `meas_v2` numbers above were originally produced by an inline 2-state GLS script on the folded trace correlator (not `blocked_covariance_fit.py`, which fits the GEVP-projected correlator starting at `t_min >= 1`). They have been verified to four decimal places by the reconstructed script `analysis/trace_2state_gls.py`:

```bash
python3 analysis/trace_2state_gls.py --bin-glob 'build/su2_gate06_runs/meas_v2_2509_20x22_c*_n500_s2.bin' --channel a1pp --n-blocks 40 --t-max 6
python3 analysis/trace_2state_gls.py --bin-glob 'build/su2_gate06_runs/meas_v2_2509_20x26_c*_n500_s2.bin' --channel a1pp --n-blocks 40 --t-max 6
python3 analysis/trace_2state_gls.py --bin-glob 'build/su2_gate06_runs/meas_v2_2600_30x30_c*_n500_s3.bin' --channel a1pp --n-blocks 40 --t-max 6
python3 analysis/trace_2state_gls.py --bin-glob 'build/su2_gate06_runs/meas_v2_2600_30x36_c*_n500_s3.bin' --channel a1pp --n-blocks 40 --t-max 6
```

---

## String Tension (Lüscher Coefficient Fixed at $c = 1$)

- **$\beta = 2.509$:**
  - `L = 22`: $a^2\sigma = 0.032164 \pm 0.000736$
  - `L = 26`: $a^2\sigma = 0.031711 \pm 0.000465$
  - Weighted: $a^2\sigma = 0.031840 \pm 0.000393$ $\implies$ **$a\sqrt{\sigma} = 0.17844 \pm 0.00110$**
- **$\beta = 2.600$:**
  - `L = 30`: $a^2\sigma = 0.018144 \pm 0.000357$
  - `L = 36`: $a^2\sigma = 0.017975 \pm 0.000277$
  - Weighted: $a^2\sigma = 0.018038 \pm 0.000219$ $\implies$ **$a\sqrt{\sigma} = 0.13431 \pm 0.00081$**

The two $\beta = 2.600$ volumes agree to `0.37σ`, and the torelon step from `L = 30` to `L = 36` matches the $c = 1$ prediction at `-0.38σ` (`0.1142` predicted against `0.1086 ± 0.0146` measured).

---

## Error Budget & Carried Systematics

- At $\beta = 2.509$, `2.6%` of the error comes from the mass against `0.6%` from $\sigma$, so the mass dominates and no additional volume at these couplings improves the number.
- **Carried in the error rather than explained:**
  - The $\beta = 2.600$ volume split of `0.0352 ± 0.0162` (`2.1σ`).
  - A common model bias of `+0.015` to `+0.018` on the $\beta = 2.509$ mass (`0.08` to `0.10` in the ratio).

---

## Superseded Numbers

- **`0.6617 ± 0.0216`** ($a_1^{++}$ at `2.509 L=22`): Not present anywhere in the repo at `13e7ab5`; an unrecorded extraction without a documented window, block count, or measurement version.
- **`0.7331 ± 0.0335`** (torelon at `2.509 L=26`): 2-state GLS over `t = 0..7`; collapses to `±1.03` on `t = 2..7`, so it depends entirely on the contaminated `t = 0..1` slices and is not a measurement.
- **`3.71 ± 0.12`** ($m/\sqrt{\sigma}$ at `2.509`): Built on the superseded `0.6617`.
- **`σ = 0.02365`** (two-volume fit at `2.509`): Predicts $E_{\text{tor}}(22) = 0.4727$ against `0.6600` measured (`11σ` failure of its own anchor).
- **`3.78 ± 0.06`** ($m/\sqrt{\sigma}$ at `2.600`): Unscaled weighted mean over two values differing by `2.17σ` ($\chi^2/\text{dof} = 4.72$).

## Provenance

The gate06 record these numbers come from was written from a tree that was dirty at `6de58c8`. `src/su2/su2_measure.c` differs from that commit by 327 insertions and 48 deletions as of 9e0ef1b (git diff --numstat --diff-algorithm=myers; histogram reports 329 and 50), `src/su2/su2_measure.h` by 11 lines, and `src/su2/su2_quat.c` by 111 lines, including the Teper blocking and APE smearing schedule for `a1pp` and `torelon` and the D-generalisation of the heat-bath update. The gauge configurations were not persisted, only the measurement output. These numbers are therefore recorded measurements, not results reproducible from this repository at any commit; reproducing them requires a fresh run at `HEAD`.
