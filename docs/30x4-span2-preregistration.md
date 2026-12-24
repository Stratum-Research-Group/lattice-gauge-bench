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

- **What this establishes:** a **strong correlation** — at identical plaquette and under the exact
  same blind selector, the span-4-clean `30x36^3` box lands dead on the published value
  (`-0.21σ` / `-0.15σ`), while both independent span-2 `30^4` runs sit high (`+1.40σ`–`+3.29σ`).
- **What this does not yet establish:** **causation**, because `L = 30` and `L = 36` differ in
  volume as well as in span. Convicting the fallback requires changing the `L = 30` span-2 path
  itself and re-running `30^4`.
