# Blind Window-Selection Spec v2 (`C(t)` Correlator Criterion)

Supersedes `docs/lattice-blind-window-rule-spec-v1.md` (`R2` on `m_eff(t)`), which used `m_eff(t)` rather than `C(t)` and left `t_max` undefined.

## 1. `m_eff(t)` vs `C(t)` Distinction
- `R2` in v1 was defined on single-slice `m_eff(t) = solve_cosh_meff(C(t)/C(t+1))`, whereas `analysis/blocked_covariance_fit.py` fits the full covariance matrix of `C(t)` over `[t_min, t_max]` (requiring `len ≥ 5`, `dof ≥ 3`).

## 2. `C(t)` Blind Selection Criterion
For each `β` (using the full 20-op `a1pp` correlator, 40-block jackknife):
1. Scan `t_min ≥ 4` (with `t_max = min(t_last_pos, t_min + 5)`, where `t_last_pos` is the last slice with `C(t) > 0` and `rel_se(C(t)) ≤ 25%`, and window length `t_max - t_min + 1 ≥ 5`).
2. Select the **smallest `t_min`** whose 1-state cosh fit on `[t_min, t_max]` satisfies:
   - `χ²/dof ≤ 2.0` (`p ≥ 0.10`), and
   - `se(a·m₀) / (a·m₀) ≤ 3.5%`.
3. **Failure branch:** if no window of length `≥ 5` satisfies both criteria, report `no-plateau` and exclude that `β` from the continuum fit.

## 3. Application to `β = 2.509..3.000` (`blocked_covariance_fit.py`)
| `β` | Box | Admitted `[t_min, t_max]` | `a·m₀` | `χ²/dof` | `a·√σ` | `R₀` |
|---|---|---|---|---|---|---|
| `2.509` | `20×26³` | `no-plateau` (`< 5` pts at `t ≥ 5`) | — | — | `0.1800` | excluded |
| `2.600` | `30⁴` | `4..8` | `0.4714 ± 0.0145` | `1.30 / 3` | `0.13283 ± 0.00030` | `3.549 ± 0.109` |
| `2.700` | `40×48³` | `4..8` | `0.3783 ± 0.0082` | `1.60 / 3` | `0.09899 ± 0.00050` | `3.822 ± 0.085` |
| `2.800` | `80×64³` | `6..10` | `0.2786 ± 0.0054` | `0.33 / 3` | `0.07321 ± 0.00044` | `3.805 ± 0.077` |
| `2.900` | `64⁴` | `5..10` | `0.2146 ± 0.0044` | `1.31 / 4` | `0.05619 ± 0.00216` | `3.819 ± 0.166` |
| `3.000` | `80⁴` | `5..10` | `0.1801 ± 0.0034` | `2.27 / 4` | `0.04596 ± 0.00120` | `3.919 ± 0.126` |

## 4. Continuum `R₀(0)` Fit vs Constant-Only Mean
- **Linear in `a²σ` (`3 dof`, `2.600..3.000`):** **`R₀(0) = 3.942 ± 0.086`**, `slope = -19.77 ± 8.95`, `χ² = 1.23` for `3 dof` (`p = 0.746`), pulls `[-0.41σ, +0.86σ, -0.41σ, -0.37σ, +0.14σ]`, sitting `1.82σ` above `3.781 ± 0.023`.
- **Constant-only mean (`4 dof`, `2.600..3.000`):** **`3.782 ± 0.045`**, `χ² = 6.11` for `4 dof` (`p = 0.19`).
- **Model comparison:** the linear `a²σ` extrapolation is preferred over the constant fit by `Δχ² = 4.88` (`2.2σ`).
