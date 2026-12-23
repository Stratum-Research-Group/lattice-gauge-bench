# $N_t = 4$ SU(2) Polyakov-Loop Finite-Size Scaling Study

## 1. Scope and Observable

This note records the finite-size scaling (FSS) analysis of the 4D SU(2) deconfinement transition at $N_t = 4$ using the Wilson gauge action (`su2_poly_chi4_run`, `CH41` format).

- **Grid**: $\beta \in \{2.290, 2.293, 2.296, 2.298, 2.300\}$, $L \in \{16, 24, 32\}$ (`15` points total, $L_{\text{sub}} = 4$).
- **Thermalisation**: uniform `burn_in = 2500` configurations on the crossing-window runs (`2.293`, `2.296`, `2.298`, and `24k` $L=32$ chains).
- **Order parameter**: $\xi_{2\text{nd}}/L$, where the second-moment correlation length $\xi_{2\text{nd}}$ is built from the zero-momentum susceptibility $S(0) = \chi_{\text{sub}} = L^3 \operatorname{Var}(\bar{q})$ and the lowest non-zero lattice momentum $S(k_1)$ ($k_1 = 2\pi/L$) of $L_{\text{sub}} = 4$ subvolume-averaged Polyakov loops:
  $$\xi_{2\text{nd}} = \frac{\sqrt{\max\big(S(0)/S(k_1) - 1,\; 0\big)}}{2\sin(k_1/2)}.$$
- **Error estimation**: binned jackknife with bin size $\ge 10\tau_{\text{int}}$, where $\tau_{\text{int}}$ is the Madras–Sokal integrated autocorrelation time of $\bar{q}$. For multi-chain points (`2.296, L=32` and `2.298, L=32`), $\tau_{\text{int}}$ and $N_{\text{indep}} = n_{\text{conf}}/(2\tau_{\text{int}})$ are computed per chain separately, never on the concatenated series.

---

## 2. Universality Statement ($\nu$ Free)

Fitting $\xi_{2\text{nd}}/L = c_0 + c_1 x + c_2 x^2$ with $x = (\beta - \beta_c) L^{1/\nu}$ across all 15 points (`5` parameters, `10` dof):

- **$\nu = 0.572 \pm 0.065$**, $\chi^2/\text{dof} = 1.24$ ($\chi^2 = 12.45$, `10` dof).
- This is **$0.89\sigma$** from the 3D Ising value $\nu_{\text{Ising}} = 0.629971$ and **$3.7\sigma$** above the first-order value $\nu = 1/3$.

This is the universality statement of the study and does not depend on any definition choice for $\beta_c$.

---

## 3. Critical Coupling Consistency Check ($\nu$ Fixed)

With $\nu$ left free, $\beta_c$ and $\nu$ are strongly correlated on this grid: $\operatorname{corr}(\beta_c, \nu) = 0.782$ in the quadratic fit and $0.875$ in the linear fit. As a result, $\beta_c$ slides along the degeneracy ridge and the fit-form choice moves $\beta_c$ by `0.0017` (from `2.2994 ± 0.0004` quadratic to `2.3011 ± 0.0009` linear), four times the quoted statistical error.

To break the ridge, $\nu$ is fixed to the 3D Ising value $\nu = 0.629971$ and $\beta_c$ is fitted across all 15 points:

| Fit Form | $\beta_c$ | $\chi^2/\text{dof}$ | $\chi^2$ / dof |
| :--- | :--- | :--- | :--- |
| Quadratic ($\nu = 0.629971$) | `2.2996 ± 0.0003` | `1.19` | `13.14 / 11` |
| Linear ($\nu = 0.629971$) | `2.2996 ± 0.0003` | `3.74` | `44.90 / 12` |
| Linear + $L^{-\omega}$ ($\omega = 0.830$, $\nu = 0.629971$) | `2.2993 ± 0.0013` | `4.08` | `44.85 / 11` |

Fixing $\nu$ collapses the three forms to `2.2996`, `2.2996`, and `2.2993`:
$$\beta_c = 2.2996 \pm 0.0003\text{ (stat)} \pm 0.0003\text{ (sys)}, \quad \chi^2/\text{dof} = 1.19.$$

### Caveats
1. **Not a $\beta_c$ determination**: The published value `2.2986(6)` is a $U_4$ Binder-crossing value, whereas this study uses a $\xi_{2\text{nd}}/L$ crossing. The $1.5\sigma$ agreement in quadrature (`2.2996 ± 0.0003 (stat) ± 0.0003 (sys)` vs `2.2986(6)`) is agreement between two different observables, not a confirmation of the published value.
2. **No resolved $U_4$ crossing at $L \le 32$ (bounded negative result)**:
   The same-$\beta$, two-size $U_4$ pairs for $L=24$ and $L=32$ across the unsaturated `2.298`–`2.300` range are:

   | $\beta$ | $U_4(L=24)$ | $U_4(L=32)$ | $U_4(32) - U_4(24)$ |
   | :--- | :--- | :--- | :--- |
   | `2.298` | `0.4238 ± 0.0155` | `0.4250 ± 0.0103` | `+0.0012 ± 0.0186` |
   | `2.300` | `0.4897 ± 0.0069` | `0.5118 ± 0.0149` | `+0.0221 ± 0.0164` |

   $U_4$ does not separate $L=24$ from $L=32$ at either $\beta$ (`0.06σ` at `2.298`, $2\sigma$ bound `±0.037`; `1.35σ` at `2.300`, $2\sigma$ bound `±0.033`), and with $L=24$ box-saturated at `2.305`, $U_4$ cannot resolve a crossing or locate $\beta_c$ at $L \le 32$.
   - *Context ($L=16$ and $\beta = 2.305$)*: $U_4(L=16)$ is `0.4435 ± 0.0095` at `2.298` and `0.4798 ± 0.0051` ($\xi/L = 0.712 \pm 0.009$, $\tau_{\text{int}} = 45.86$, $N_{\text{indep}} = 261.7$, `24,000` configs) at `2.300`. The earlier `16/24` $U_4$ crossing claim is **withdrawn**: because $U_4$ does not separate $L=24$ from $L=32$ in `2.298`–`2.300`, the `16/24` crossing reflects $L=16$ finite-size settling rather than a resolved thermodynamic crossing. At $\beta = 2.305$, $L=24$ (`16,000` configs, $\tau_{\text{int}} = 250.70$, $N_{\text{indep}} = 31.9$, `6` bins) gives $U_4 = 0.5832 \pm 0.0058$ and $\xi/L = 0.971 \pm 0.032$ (box-saturated).
   - **Why $L = 48$ is not affordable**: a `4,000`-configuration `4x48^3` run at $\beta = 2.30$ yielded $\tau_{\text{int}} = 325.58$ and $N_{\text{indep}} = 6.1$ (`runs/2026-12-20-su2_poly_chi4_run-48-230.json`), showing that $L = 48$ cannot be sampled at useful precision near $\beta_c$ within this compute budget.
3. **Correction-to-scaling ansatz**: The $L^{-\omega}$ correction at $\omega = 0.830$ does not improve on the linear form ($\chi^2/\text{dof} = 4.08$ vs $3.74$), so the quadratic form's $\chi^2/\text{dof} = 1.19$ comes from being a polynomial in $1/L$ rather than from a physical correction-to-scaling term. Consequently, the scaling window is too narrow for the ansatz, and a fourth spatial size $L$ is the fix, not a third functional form.

---

## 4. Chain Combination Provenance ($\beta = 2.298, L = 32$)

Two independent `24,000`-configuration chains (`burn_in = 2500`) were run at $\beta = 2.298, L = 32$ and analyzed separately with $\ge 10\tau_{\text{int}}$ bins:

- **Chain 1** (`build/poly_2.298_32_4_24k.bin`):
  $\tau_{\text{int}} = 132.37$, $N_{\text{indep}} = 90.7$ (`18` bins), $U_4 = 0.4379 \pm 0.0151$, $\xi/L = 0.600 \pm 0.018$.
- **Chain 2** (`build/poly_2.298_32_4_24k_b.bin`):
  $\tau_{\text{int}} = 98.70$, $N_{\text{indep}} = 121.6$ (`24` bins), $U_4 = 0.4137 \pm 0.0141$, $\xi/L = 0.571 \pm 0.017$.

The two chains agree at **$1.17\sigma$** on both observables ($U_4$: `0.0242 ± 0.0207`; $\xi/L$: `0.029 ± 0.025`), so combining them via inverse-variance weighted mean is legitimate:
- **Combined** ($\beta = 2.298, L = 32$): $U_4 = 0.4250 \pm 0.0103$, $\xi/L = 0.585 \pm 0.012$ (against $L = 24$ at $U_4 = 0.4238 \pm 0.0155$ and $\xi/L = 0.589 \pm 0.017$).
- **Note on bin margin**: Both bin counts sit at `10` $\tau_{\text{int}}$ (`10.07` and `10.13`), leaving no margin, and $\tau_{\text{int}}$ differs by `34%` between the two chains.

---

## 5. Non-Recordable Fit

The $\nu$-free quadratic FSS fit on $L \in \{24, 32\}$ alone (`10` points, `5` parameters, `5` dof) gives $\nu = 0.525 \pm 0.097$ at $\chi^2/\text{dof} = 1.89$. This fit is over-parameterised and is **not** an alternative determination.

---

## 6. Reproducibility and Provenance

Run `python3 analysis/poly_fss_analysis.py` from the repository root to reproduce the $\nu$-free and $\nu$-fixed FSS fits reported above.

**Provenance.** The fits in `analysis/poly_fss_analysis.py` are reproducible from the `GRID_15` table hardcoded at line 19. The table itself is not reproducible from this repository: it was computed from `build/poly_*.bin` measurements made by `./build/su2_poly_chi4_run` at `48b894e`, whose binary SHA was never recorded, and the `.bin` files are untracked and not present here. Several intermediate steps — the `2.296, L=32` block bootstrap, the `4,400`-config rebinning, and the $L \in \{24, 32\}$ refit — were run inline or through an external script and were never committed. So $\nu$ and $\beta_c$ are reproducible from a recorded table of measurements whose own provenance stops at a commit and a command.
