# 4D SU(2) Strong-Coupling Mass Gap Chain (Lean 4)

This document records the complete, zero-`sorry`, zero-custom-axiom Lean 4 argument for
infinite-volume exponential decay of the connected two-point correlator $S_2$ in 4D SU(2)
Wilson lattice gauge theory at deep strong coupling. Every theorem in all six modules
depends solely on the standard Lean axioms `[propext, Classical.choice, Quot.sound]`,
built against `leanprover/lean4:v4.37.0` and Mathlib `625bded993825da3300647b38d2643b2f72462cd`.

## Statement and Regime

For every $a > 0$ and every coupling $0 < \beta < \beta_0^{\mathrm{OS}}(a) = \frac{1}{20 e^a}$,
define the gap directly from the **actual** fundamental SU(2) character ratio
$u_1(\beta) = I_2(\beta)/I_1(\beta)$:

$$\Delta_{\mathrm{OS}}(\beta, a) = -\log\!\bigl(80 \, u_1(\beta) \, e^a\bigr).$$

Then $\Delta_{\mathrm{OS}}(\beta, a) > 0$, and for any infinite-volume connected two-point
correlator $S_{2,\infty}$ obtained as a limit of finite-volume correlators dominated by the
Kotecký–Preiss (KP) connecting cluster series under a uniform-in-$\Lambda$ KP criterion,

$$|S_{2,\infty}(R)| \le C(x) \, e^{-\Delta_{\mathrm{OS}}(\beta, a)\, R} \qquad (R \ge 0).$$

**Notation note:** In the quoted bound above, the prefactor is written $C(x)$ to distinguish
it from the scalar KP size parameter $a > 0$ in $\beta_0^{\mathrm{OS}}(a)$. Inside the Lean
modules (`KoteckyPreiss.lean`, `ClusterCorrelatorDecay.lean`, `InfiniteVolumeLimit.lean`),
the abstract polymer system's size function is named `P.a : γ → ℝ`, so the theorem signature
reads `P.a x * Real.exp (-m * R)`.

**Honest regime & limits:**
- Because any non-trivial polymer system (`P.w x ≠ 0`) forces `P.a x > 0` strictly under
  `KPCriterion` (`a_pos_of_kp_of_w_ne_zero`), the $a = 0$ threshold and gap are the
  $a \to 0^+$ limits: $\beta_0^{\mathrm{OS}}(0) = \frac{1}{20} = 0.05$.
- $\beta_0^{\mathrm{OS}}(a) = \frac{1}{20 e^a}$ is derived from the global upper bound
  $u_1(\beta) \le \beta/4$, whereas $\Delta_{\mathrm{OS}}(\beta, a)$ uses the **actual ratio**
  $u_1(\beta) = I_2(\beta)/I_1(\beta)$, so
  $\Delta_{\mathrm{OS}}(\beta, a) \ge -\log(20 \beta e^a)$ (strictly larger whenever
  $u_1(\beta) < \beta/4$).
- As $\beta \to \beta_0^{\mathrm{OS}}(a)^-$, $\Delta_{\mathrm{OS}}(\beta, a) \to 0^+$.
  As $\beta \to 0^+$, $\Delta_{\mathrm{OS}}(\beta, a) \to +\infty$.
- **Worked midpoint value ($a \to 0^+$, $\beta = \beta_0^{\mathrm{OS}}(0)/2 = 0.025$):**
  $\Delta_{\mathrm{OS}}(0.025, 0) \ge \log 2 \approx 0.69315$ (numerical quadrature gives
  $80\,u_1(0.025) \approx 0.49999$ and $\Delta_{\mathrm{OS}}(0.025, 0) \approx 0.69317$),
  corresponding to a correlation length $\xi = 1/\Delta_{\mathrm{OS}} \le 1/\log 2 \approx 1.4427 \le 1.45$ lattice spacings.
- **No claim is made at or above $\beta_0^{\mathrm{OS}}(a)$, in the continuum limit, or near
  the SU(2) scaling window.** Both the elementary Mayer threshold
  $\beta_0(0) = \log(81/80) \approx 0.01242$ and the Osterwalder–Seiler threshold
  $\beta_0^{\mathrm{OS}}(0) = 0.05$ lie in deep strong coupling.

## The Argument in Six Steps

1. **Abstract cluster expansion (`KoteckyPreiss.lean`).**
   Over an arbitrary finite polymer system $(\gamma, \mathrm{incompat}, w, P.a)$ with symmetric
   reflexive incompatibility and $P.a \ge 0$ (no lattice, no $\mathrm{SU}(2)$, no Haar measure),
   we prove the Penrose tree-graph inequality (`penrose_ineq`) and deduce that if the
   Kotecký–Preiss criterion
   $$\sum_{y : \mathrm{incompat}\,x\,y} |w(y)| \, e^{P.a(y) + d(y)} \le P.a(x)$$
   holds for every $x$, then the pinned Ursell cluster series converges absolutely and obeys
   `kotecky_preiss_decay_bound`:
   $$\sum_{y : \mathrm{incompat}\,x\,y} |w(y)| \, e^{d(y)} \sum_{n=0}^{\infty} \mathrm{clusterTerm}(P, d, n, y) \le P.a(x).$$

2. **Theory-independent 4D plaquette animal count (`LatticeAnimal.lean`).**
   Using a DFS stack-machine encoding with **no `[Fintype V]` assumption**, any finite set of
   connected subsets of size $n \ge 1$ containing a fixed root in a graph of max degree
   $\Delta$ has cardinality at most $(4\Delta)^{n-1}$ (`card_animals_le_four_mul_deg_pow`).
   In 4D, each plaquette has $4$ boundary links, each shared by at most $5$ other plaquettes,
   giving degree $\Delta \le 20$ (`plaq4DNbrs_card_le`) and at most $80^{n-1}$ link-connected
   plaquette clusters of size $n$ containing a fixed plaquette (`card_plaq4D_animals_le`).
   For any cluster weights $|w(S)| \le r^{|S|}$ with $80 r e^a < 1$, the pinned geometric
   series closes at $\frac{r e^a}{1 - 80 r e^a}$ (`kp_pinned_sum_le_of_plaq_bound`).

3. **Elementary SU(2) Mayer weight bound (`SU2MayerBound.lean`).**
   The SU(2) Haar class density $\frac{2}{\pi}\sin^2\theta$ integrates to $1$ on $[0, \pi]$
   (`su2ClassDensity_integral_eq_one`). Expanding $e^{\beta \cos\theta} = 1 + f_\beta(\theta)$
   with $f_\beta(\theta) = e^{\beta\cos\theta} - 1$ gives the uniform bound
   $|f_\beta(\theta)| \le e^\beta - 1$ (`abs_mayerWeight_le`), so on any probability space
   $\bigl|\int \prod_{p \in S} f_p\,d\mu\bigr| \le (e^\beta - 1)^{|S|}$
   (`abs_integral_prod_mayer_le`). Substituting $r = e^\beta - 1$ into Step 2 closes
   $80 r e^a < 1$ for every $0 \le \beta < \beta_0(a) = \log\!\bigl(1 + \frac{1}{80 e^a}\bigr)$,
   with $\beta_0(0) = \log(81/80) > 0.0124$ (`beta0_zero_gt`). The same module records
   $1 \le c_0(\beta) \le e^\beta$ and $|c_k(\beta)| \le (k+1) c_0(\beta)$.

4. **From $\log Z$ to connected correlator decay (`ClusterCorrelatorDecay.lean`).**
   By exact inclusion–exclusion (`connected_correlator_cancellation`),
   $S_2 = \log Z_{AB} - \log Z_A - \log Z_B + \log Z$ cancels every cluster that fails to
   intersect both observable supports $S_A$ and $S_B$. If every non-vanishing connecting
   cluster $(y, f)$ carries total decay weight $d(y) + \sum_i d(f(i)) \ge m R$, exponential
   tilting (`connectingClusterTerm_le_exp_neg_mul`) combined with Step 1 yields
   `kp_connected_correlator_decay`:
   $$\sum_{y : \mathrm{incompat}\,x\,y} |w(y)| \sum_{n=0}^{\infty} \mathrm{connectingClusterTerm}(P, T, n, y) \le C(x) \, e^{-m R},$$
   bridging directly to `StrongCouplingCluster.strong_coupling_exponential_decay`
   (`kp_implies_strong_coupling_decay`).

5. **Osterwalder–Seiler $I_2/I_1$ sharpening (`OsterwalderSeilerBound.lean`).**
   Replacing $r = e^\beta - 1$ with the fundamental SU(2) character ratio
   $u_1(\beta) = c_1(\beta)/(2 c_0(\beta)) = I_2(\beta)/I_1(\beta)$, two exact
   integration-by-parts identities on $[0, \pi]$ (plus $\theta \mapsto \pi - \theta$ reflection
   on $[0, \pi/2]$) prove the global bound
   $$0 < u_1(\beta) \le \frac{\beta}{4} \qquad (\beta > 0).$$
   This moves the threshold by a factor of $4$ to $\beta_0^{\mathrm{OS}}(a) = \frac{1}{20 e^a}$
   ($\beta_0^{\mathrm{OS}}(0) = 0.05$ exactly). Both threshold and gap are recomputed from
   $u_1(\beta)$: $\Delta_{\mathrm{OS}}(\beta, a) = -\log(80\,u_1(\beta)\,e^a) > 0$ for every
   $0 < \beta < \beta_0^{\mathrm{OS}}(a)$, with $\Delta_{\mathrm{OS}}(\beta, a) \ge -\log(20 \beta e^a)$
   and limiting midpoint bound $\Delta_{\mathrm{OS}}(0.025, 0) \ge \log 2$
   (`osGap_at_half_beta0OS_ge_log_two`).

6. **Infinite-volume lift (`InfiniteVolumeLimit.lean`).**
   Restricting any arbitrary (possibly infinite/countable) polymer system `P : PolymerSystem γ`
   to finite volumes `Λ : Finset γ` (`restrictSystem P Λ`) removes the `[Fintype γ]`
   hypothesis from Step 1. Under `UniformKPCriterion P d`, Step 4 holds on every finite
   volume $\Lambda$ with constants $C(x)$ and $m$ independent of $\Lambda$
   (`finite_volume_decay_uniform`). Passing to the limit along any `NeBot` filter
   (`infinite_volume_decay_of_tendsto`) yields `infinite_volume_kp_correlator_decay` and its
   SU(2) Osterwalder–Seiler corollary `su2_os_infinite_volume_gap_decay`.

## Per-Stage Verification Table

| Stage | Module | Commit | Key Result |
| --- | --- | --- | --- |
| 1. Abstract KP | `lean/LatticeGauge/KoteckyPreiss.lean` | `7856934` | `KPCriterion → kotecky_preiss_decay_bound` |
| 2. 4D Animal Count | `lean/LatticeGauge/LatticeAnimal.lean` | `23785e2` | `≤ 80^(n-1)` plaquettes, `Δ ≤ 20`, no `[Fintype]` |
| 3. SU(2) Mayer Weight | `lean/LatticeGauge/SU2MayerBound.lean` | `73f9e1b` | `r = e^β - 1`, `β₀(0) = log(81/80) ≈ 0.01242` |
| 4. `log Z → S₂` Decay | `lean/LatticeGauge/ClusterCorrelatorDecay.lean` | `ffbcba8` | `\|S₂(R)\| ≤ C(x) e^{-Δ R}` |
| 5. OS `I₂ / I₁` Sharpening | `lean/LatticeGauge/OsterwalderSeilerBound.lean` | `9a0e38a` | `I₂/I₁ ≤ β/4`, `β₀_OS(a) = 1/(20 e^a)`, `osGap(0.025, 0) ≥ log 2` |
| 6. Infinite-Volume Lift | `lean/LatticeGauge/InfiniteVolumeLimit.lean` | `1b8d594` | Lifts `[Fintype γ]` via uniform `Λ` + `Tendsto` |

## Reproducing Verification

```bash
cd lean
lake build LatticeGauge.InfiniteVolumeLimit
```

Each module passed:
- `lake build` exit code `0`,
- `grep -nE "\b(sorry|axiom|admit|opaque|native_decide|unsafe)\b"` returning `0` matches,
- `#print axioms` confirming only `[propext, Classical.choice, Quot.sound]` on all public declarations.
