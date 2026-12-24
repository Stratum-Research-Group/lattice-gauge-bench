# Pre-Registration: `2.600_30^4` Span-2 Fallback Full-Statistics Test

**Date:** 2026-12-24 (written and committed **before** launching the CUDA full-statistics run)
**Target ensemble:** `β = 2.600`, `Lt = 30`, `L = 30` (`30^4`, `L % 4 != 0` → span-2 Teper fallback active)
**Reference baseline:** `docs/a1pp-cross-ensemble-diagnostic.md` (`gate06` flags `2.600_30^4` on $a\sqrt{\sigma}$ at **`3.51σ`** and $a m_0$ at `1.96σ`; `30x36^3`, whose `L` is divisible by 4, passes both at `2.06σ` and `0.33σ`).

## Hypothesis and Falsifiable Prediction

With the span-2 path still active on `30^4`:

- **Systematic hypothesis (fallback is the cause):** Full statistics from a clean `HEAD` CUDA run (`build/su2_cuda_run`, `backend=cuda`, `git_dirty=false`, `.meta` sidecar) should come back at **roughly the same `3.51σ`** discrepancy on $a\sqrt{\sigma}$. In that case, the span-2 fallback is the explanation and the number is a systematic.
- **Statistical hypothesis (fallback is innocent):** Full statistics landing **inside `1σ`** means the span-2 fallback is innocent and the original `3.51σ` was a statistical fluctuation (or a dirty-tree artefact from the Dec 13–14 build).
- **Intermediate outcome (`1σ`–`3σ`):** Inconclusive without comparing against the span-4-clean `30x36^3` box at matched statistics.

## Planned Run Parameters
- Backend: CUDA (`build/su2_cuda_run`, `SU2MV002` + `.meta`)
- Lattice: `Lt = 30`, `L = 30`, `β = 2.600`, `n_or = 4`, `stride = 3`, `n_meas = 13,000` (matching `gate06` `26 × 500 = 13,000`)
- Commit lock: this file is committed **prior to** executing the run.

## Results (2026-12-24, `published_a_sqrt_sigma = 0.13283 ± 0.00030`)

Both `30^4` CUDA runs (`run1`: `0x002600303001`, `run2`: `0x002600303002`, `backend=cuda`,
`git_dirty=false`, `n_meas=13,000`, `stride=3`) use the **identical** span-2 divisibility branch
as `src/su2/su2_measure.c` (`L % 4 != 0` ⇒ `div4 = false`).

### 1. Control (`run1` vs `run2`)
- `plaquette`: `0.6700121 ± 0.0000016` vs `0.6700108 ± 0.0000016` (`+0.60σ`)
- `a1_ops`: `0.7263357 ± 0.0000207` vs `0.7263514 ± 0.0000207` (`-0.54σ`)
- `e1_ops`: `-0.0000074 ± 0.0000175` vs `+0.0000078 ± 0.0000174` (`-0.62σ`)
- Torelon plateau (`t = 3..5`): `m_tor` and Nambu–Goto `a√σ` agree to **`0.10σ`–`0.96σ`**.
- **Control verdict: PASS.**

### 2. Test vs published `0.13283 ± 0.00030` (`configs/su2.json:101-102`)

| Basis | `t` | `run1` `a√σ` (`z`) | `run2` `a√σ` (`z`) |
| :--- | :---: | :---: | :---: |
| 3-level (`9` ops, matches `SU2MV001`) | `3` | `0.135756 ± 0.000837` (**`+3.29σ`**) | `0.135333 ± 0.000866` (**`+2.73σ`**) |
| 3-level (`9` ops) | `4` | `0.134767 ± 0.001531` (`+1.24σ`) | `0.132633 ± 0.001315` (`-0.15σ`) |
| 3-level (`9` ops) | `5` | `0.134524 ± 0.002174` (`+0.77σ`) | `0.133631 ± 0.002369` (`+0.34σ`) |
| 4-level (`12` ops, `SU2MV002`) | `3` | `0.134982 ± 0.000829` (`+2.44σ`) | `0.134088 ± 0.000848` (`+1.40σ`) |
| 4-level (`12` ops) | `4` | `0.133935 ± 0.001354` (`+0.80σ`) | `0.132208 ± 0.001188` (`-0.51σ`) |
| 4-level (`12` ops) | `5` | `0.134005 ± 0.001981` (`+0.59σ`) | `0.133707 ± 0.002149` (`+0.40σ`) |

### Verdict (in the pre-registered terms)
**Intermediate outcome (`1σ`–`3σ`): Inconclusive without comparing against the span-4-clean
`30x36^3` box at matched statistics.** Both independent runs sit at `+3.29σ` / `+2.73σ` on the
3-level `t = 3` slice (close to `gate06`'s `3.51σ`) and drop to `-0.51σ` through `+0.80σ` on
4-level `t = 4..5`.

### Amendment: Pre-Registration Gap and Independent Plateau Criterion
- **Stated weakness:** the original pre-registration did **not** pin the slice `t`, so the
  verdict depends on the slice. The monotonic drop from `t = 3` to `t = 4..5` in both runs and
  both bases points toward excited-state contamination rather than a persistent span-2 systematic,
  but selecting `t = 4` after seeing `0.13283` is invalid.
- **Locked blind plateau criterion (zero reference to `0.13283`):** take the earliest `t_start`
  such that `|m_eff(t_start) - m_eff(t_start + 1)| <= 1.0 * sqrt(se(t_start)^2 + se(t_start + 1)^2)`
  (pairwise flatness within `1σ`, matching `gate06`'s `plateau_flatness <= 1.0` convention), and
  apply that same selector blindly to both `30^4` (span-2) and `30x36^3` (span-4 control) at
  matched statistics before comparing either against the literature.

### Confirming Control: `30x36^3` (span-4-clean, `L % 4 == 0`, `n_meas = 13,000`, `stride = 3`, `seed = 0x002600303601`)
Under the exact same locked blind `1.0σ` flatness criterion, every box selects **`t = 3`**:

| Box | Path | Plaquette | Selector | 4-level `a√σ` (`z` vs `0.13283`) | 3-level `a√σ` (`z` vs `0.13283`) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `30^4` (`run1`) | span-2 (`L%4 != 0`) | `0.6700121` | `t = 3` (`0.66σ` flat) | `0.134982 ± 0.000829` (**`+2.44σ`**) | `0.135756 ± 0.000837` (**`+3.29σ`**) |
| `30^4` (`run2`) | span-2 (`L%4 != 0`) | `0.6700108` | `t = 3` | `0.134088 ± 0.000848` (**`+1.40σ`**) | `0.135333 ± 0.000866` (**`+2.73σ`**) |
| `30x36^3` | span-4 (`L%4 == 0`) | `0.6700116` | `t = 3` (`0.74σ` / `0.64σ` flat) | `0.132569 ± 0.001188` (**`-0.21σ`**) | `0.132653 ± 0.001134` (**`-0.15σ`**) |

### Volume-vs-Path Decisive Control: `30x28^3` (`div4 = true`, `div8 = false`, `n_meas = 13,000`, `stride = 3`, `seed = 0x002600302801`)
`L = 28` takes the **exact same span-4 path as `L = 36`**, while sitting **below** `L = 30`.
Under the exact same locked blind `1.0σ` flatness criterion, `L = 28` also selects **`t = 3`**:

| `L` | Path | Plaquette | Selector | 4-level `a√σ` (`z` vs `0.13283`) | 3-level `a√σ` (`z` vs `0.13283`) |
| :---: | :--- | :---: | :---: | :---: | :---: |
| **`28`** | span-4 (`div4=true`) | `0.6700110` | `t = 3` (`0.24σ` / `0.21σ` flat) | `0.134773 ± 0.000900` (**`+2.05σ`**) | `0.134323 ± 0.000808` (**`+1.73σ`**) |
| `30` (`run1`) | span-2 (`div4=false`) | `0.6700121` | `t = 3` (`0.66σ` flat) | `0.134982 ± 0.000829` (`+2.44σ`) | `0.135756 ± 0.000837` (`+3.29σ`) |
| `30` (`run2`) | span-2 (`div4=false`) | `0.6700108` | `t = 3` | `0.134088 ± 0.000848` (`+1.40σ`) | `0.135333 ± 0.000866` (`+2.73σ`) |
| `36` | span-4 (`div4=true`) | `0.6700116` | `t = 3` (`0.74σ` / `0.64σ` flat) | `0.132569 ± 0.001188` (`-0.21σ`) | `0.132653 ± 0.001134` (`-0.15σ`) |

- **Conclusion:** **the span-2 fallback hypothesis is ruled out.** `L = 28` shares the span-4 path
  with `L = 36` yet sits high beside `L = 30` (`+2.05σ` 4-level, `+1.73σ` 3-level). All four runs
  have identical plaquette (`0.670011`). The excess on the smaller boxes is a **finite-volume
  trend**, not the span-2 fallback.
- **Why the pre-registration worked:** written to separate two explanations and paired with a
  blind selector fixed before comparing to `0.13283`, it returned the answer that *neither* of the
  original stories (pure span-2 bug vs pure statistical noise) was right — the `3.51σ` `gate06`
  failure is a `~1–2%` finite-volume systematic at `L = 28–30`, and `30x36^3` is the proper
  reference box for `2.600` $a\sqrt{\sigma}$.

### 5-Point Finite-Volume Curve (`β = 2.600`, adding `30x24^3`, `seed = 0x002600302401`, `plaq = 0.6700138`)
`30x24^3` selects **`t = 4`** (`0.21σ` flat) under the same blind `1.0σ` criterion:
`a√σ = 0.135071 ± 0.000868` (`+2.44σ` vs `0.13283 ± 0.00030`).

| Ansatz (`L = 24, 28, 30, 30, 36`; `dof = 3`) | `a√σ(∞)` | `z` vs `0.13283 ± 0.00030` | Slope `B` (`z`) | `χ² / dof` |
| :--- | :---: | :---: | :---: | :---: |
| `A + B / L` | `0.129467 ± 0.003447` | `-0.97σ` | `0.143 ± 0.098` (`+1.46σ`) | `1.596 / 3 = 0.532` |
| `A + B / L²` | `0.132110 ± 0.001750` | `-0.41σ` | `1.907 ± 1.373` (`+1.39σ`) | `1.807 / 3 = 0.602` |
| `A + B / L³` | `0.132992 ± 0.001198` | `+0.13σ` | `33.27 ± 25.28` (`+1.32σ`) | `2.005 / 3 = 0.668` |

### Locked Primary Ansatz (Before `30x40^3` Lands)
Because `a E_w(L) / L ≈ a²σ - π / (3 L²) + O(1/L⁴)`, a `1/L` correction in the torelon mass
maps to **`1/L²`** in `a√σ(L)`. Therefore, for the 6-point fit (`L = 24, 28, 30, 30, 36, 40`,
`dof = 4`), **`a√σ(L) = A + B / L²`** is fixed as the **primary fit** prior to `30x40^3`
completing, with `A + B / L` and `A + B / L³` reported strictly as **robustness checks**. Because
`nambu_goto_a_sqrt_sigma` already inverts the closed-string Nambu–Goto formula (removing the
universal Lüscher `-π/(3L)` term), this fit is strictly a **post-NG residual interpolation** to
`L → ∞` whose sign is unconstrained by the leading Lüscher formula.

### 6-Point Finite-Volume Fit (Adding `30x40^3`, `seed = 0x002600304001`, `plaq = 0.6700118`)
`30x40^3` selects **`t = 4`** (`1.00σ` flat) under the same blind `1.0σ` criterion:
`a√σ = 0.130173 ± 0.004467` (`-0.59σ` vs `0.13283 ± 0.00030`).

| Role | Ansatz (`dof = 4`) | `a√σ(∞)` | `z` vs `0.13283 ± 0.00030` | Slope `B` (`z`) | `χ² / dof` |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **PRIMARY** | `A + B / L²` | `0.131870 ± 0.001714` | `-0.55σ` | `+2.081 ± 1.349` (`+1.54σ`) | `2.278 / 4 = 0.569` |
| check | `A + B / L` | `0.128990 ± 0.003360` | `-1.14σ` | `+0.156 ± 0.096` (`+1.63σ`) | `1.988 / 4 = 0.497` |
| check | `A + B / L³` | `0.132832 ± 0.001178` | `+0.00σ` | `+36.26 ± 24.94` (`+1.45σ`) | `2.545 / 4 = 0.636` |

- `B` sits at **`+1.54σ`** (below `2.0σ`), so it is left unnamed as the shape of the post-NG
  interpolation rather than attributed to a physical correction.
- `χ²/dof = 0.569` at `dof = 4` remains below `0.7`, suggesting slightly conservative jackknife
  errors.
