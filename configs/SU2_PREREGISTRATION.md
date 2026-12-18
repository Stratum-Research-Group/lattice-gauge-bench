# SU(2) Sector Specification & Pre-Registration (`gate03`–`gate07`)

**Status:** Frozen in [`configs/su2.json`](su2.json) prior to writing any `src/su2/` code.  
**Gauge Group:** Pure 4D **$SU(2)$** Wilson plaquette action (`S = beta * sum_p (1 - (1/2) Re Tr U_p)`, `beta = 4 / g^2`).  
**Continuum Benchmark Target:** $R_0 = m(0^{++}) / \sqrt{\sigma} = 3.781(23)$ for **$SU(2)$**, $A_1^{++}$ ($P=+, C=+$), Athenodorou & Teper, *JHEP* **12** (2021) 082, Table 22 *(distinct from $SU(3)$ $3.405(21)$ and $SU(4)$ $3.271(27)$)*.  
**Non-Claim:** Finite-lattice $SU(2)$ benchmarks claim nothing about proving the mathematical continuum Yang–Mills mass gap or $SU(3)$ QCD.

---

## 1. Frozen Rules & CI Hash-Lock Provenance

1. **Single Uniform `3.0 sigma` Multiplier:** Every statistical agreement, ditorelon clearance, two-volume contamination check, and subset-shift check in the $SU(2)$ sector uses **`3.0 sigma`** (`0.0027` two-sided Gaussian false-alarm probability per check, `< 0.5` expected false failures across the suite).
2. **Mandatory Precision Prerequisites (Evaluated First):**
   - $\text{rel SE}(a m_{0^{++}}) \le 2\%$ (`N_ind >= 100`, effective-mass plateau flat within `1.0 sigma` over $\ge 3$ consecutive slices).
   - $\text{rel SE}(a\sqrt{\sigma}) \le 1\%$ (`N_ind >= 100`).
   - Plaquette `N_ind >= 200` and running-plaquette stationarity plateau demonstrated (`tau_int` measured and reported on every ensemble; unmeasured `tau_int` fails the gate immediately).
3. **CI Hash-Lock & Artifact Schema (`runs/su2_gateNN.json`):**
   - Every `runs/su2_gateNN.json` must record: `gate`, `git_commit`, `su2_config_sha256`, `beta`, `volumes`, `sweeps`, `tau_int`, every measured quantity with `se` and `rel_se`, every threshold copied literally from [`configs/su2.json`](su2.json), every clearance/comparison as `{value, sigma, sigma_multiple, limit_sigma}`, and `status` (`PASS` or `STOP` with the exact failing criterion named).
   - `tests/test_su2_prereg_lock.py` (run in `make test`) fails if any `runs/su2_*.json` carries a `su2_config_sha256` differing from [`configs/su2.json`](su2.json), omits `sigma_multiple` or literal thresholds, or contains any waiver/skip flag.

---

## 2. Ordered Gate Sequence (`gate03` $\to$ `gate07`)

### `gate03` — $SU(2)$ Quaternion Update & Ensemble Sanity (`beta = 2.427`)
- **Update:** Direct $SU(2)$ Kennedy–Pendleton quaternion heat bath + exact quaternion reflection over-relaxation (`1 HB + 4 OR` per sweep).
- **Kernel invariants:** $\ge 100{,}000$ updates with $\max |\|q\| - 1| \le 2\times 10^{-6}$, $\max |\Sigma_{\text{fp32}} - \Sigma_{\text{fp64}}| \le 10^{-5}$, OR $|\Delta S_{\text{local}}| \le 10^{-6}$, and frozen-staple $q_0$ Kolmogorov–Smirnov CDF error $\le 0.01$ across $\beta|\Sigma| \in \{0, 1, 5, 15\}$.
- **Ensembles:** $\beta = 2.427$ across spatial $L \in \{8, 10, 12\}$ ($L_t \ge 2L$) plus published anchor box $20^3 \times 16$, measuring plaquette, spatial Polyakov loop, $\tau_{\text{int}}$ of both, and running-plaquette thermalization plateau; $20^3 \times 16$ plaquette within $3.0\sigma$ of `0.6364293(46)`.

### `gate04` — Fixed-Spacing $A_1^{++}$ Spectroscopy Validation (`beta = 2.427`, Excluded from Continuum Fit)
- **Basis:** 3 APE-smearing levels combining (a) contractible spatial Wilson-loop shapes projected to $A_1^{++}$ and (b) $\mathbb{Z}_2$-neutral oppositely-winding spatial Polyakov-loop pairs $\sum_{i \in \{x,y,z\}} \text{Tr}\,P_i(t)\,\text{Tr}\,P_i^\dagger(t)$.
- **Extraction:** Vacuum-subtracted $C_{ij}(t)$, GEVP $C(t)v = \lambda(t,t_0)C(t_0)v$, $m_{\text{eff}}(t) = \ln(\lambda(t)/\lambda(t+1))$ flat within $1\sigma$ across $\ge 3$ time slices on at least two volumes ($14^3\times 16$ and $20^3\times 16$).
- **Pass criteria:** $\text{rel SE}(a m_{0^{++}}) \le 2\%$, $|a m_{0^{++}}(L=20) - 0.8469| \le 3.0\sqrt{\text{SE}_m^2 + 0.0076^2}$ (and $L=14$ vs `0.854(8)`), interacting winding-pair clearance $a E_{\text{pair}}(L) - a m_{0^{++}}(L) \ge 3.0\,\text{SE}_{\text{diff,jk}}$, and two-volume contamination check $|a m(L_2) - a m(L_1)| \le 3.0\,\text{SE}_{\text{comb}}$.

### `gate05` — Torelon Scale Setting (`beta = 2.427`)
- **Orthogonality:** Single-winding spatial Polyakov loops carry odd $\mathbb{Z}_2$ center charge and are strictly orthogonal to $A_1^{++}$ on a periodic torus.
- **Dual fits to $a E_w(L)$ ($16^4$ and $20^3\times 16$):**
  - Primary (Nambu–Goto): $a E_w(L) = (a^2\sigma)L\sqrt{1 - \frac{2\pi}{3(a^2\sigma)L^2}}$
  - Secondary (Lüscher $D=4$): $a E_w(L) = (a^2\sigma)L - \frac{\pi}{3L}$ (difference reported as systematic band; fail if $|\sqrt{\sigma}_{\text{NG}} - \sqrt{\sigma}_{\text{Luscher}}|/\sqrt{\sigma}_{\text{NG}} > 1\%$).
- **Pass criteria:** $\text{rel SE}(a\sqrt{\sigma}) \le 1\%$, within $3.0\sigma$ of published `0.2390(8)` ($L=16$) and `0.24013(41)` ($L=20$), and non-interacting ditorelon clearance $2 a E_w(L) - a m_{0^{++}}(L) \ge 3.0\sqrt{4\text{SE}_{E_w}^2 + \text{SE}_m^2}$.

### `gate06` — Fixed-Spacing Scaling-Window Benchmarks (`beta = 2.509` and `beta = 2.600`)
- Full two-volume $A_1^{++}$ + torelon pipeline (plus $E^{++}$ $m(2^{++})/m(0^{++})$ diagnostic) at $\beta = 2.509$ ($22^3\times 20, 26^3\times 20$) and $\beta = 2.600$ ($30^4, 36^3\times 30$) against published Table 1 targets in [`configs/su2.json`](su2.json).
- **Mandatory CPU Budget Stop Rule:** If $40^4 / 48^3\times 40$ at $\beta = 2.700$ is declined on CPU budget, **stop cleanly at `gate06`** with verified fixed-spacing benchmarks. Never include $\beta = 2.427$ ($m/\sqrt{\sigma} \approx 3.53\text{–}3.57$, $5.5\%$ below continuum outside the scaling window) in a linear continuum fit, where it pulls the intercept to $\sim 3.84$ ($+2.5\sigma$ bias).

### `gate07` — Continuum Closure Check (`beta in {2.509, 2.600, 2.700}`, `dof = 1`)
- Correlated linear fit $y = m(0^{++})/\sqrt{\sigma} = R_0 + c\,(a^2\sigma)$ on $\{2.509, 2.600, 2.700\}$ (`dof = 1`), labeled explicitly as a **closure and window-shift check** ($\beta = 2.427$ reported unweighted out-of-sample).
- **Pass criteria:** residual and $\chi^2/\text{ndf}$ reported, $|R_0 - 3.781| \le 3.0\sqrt{\text{SE}_{R_0}^2 + 0.023^2}$, and correlated Hausman window-shift on dropping `2.509` satisfies $|R_0(\{2.60,2.70\}) - R_0(\{2.509,2.60,2.70\})| \le 3.0\,\text{SE}_{\text{jk}}(\Delta R_0)$.

---

## 3. Why the Two-Volume Check Is a Contamination Null Test (Not a Wrapping Measurement)

Because the cubic vertex $0^{++} \to 0^{++} + 0^{++}$ is allowed in pure $SU(N)$, Lüscher's leading virtual-wrapping mass shift (*Commun. Math. Phys.* **104** (1986) 177, Eq. 1.4; on-shell kinematics $p = (im, \mathbf{0})$, $q_0 = im/2 \implies |\mathbf{q}| = i(\sqrt{3}/2)m$) scales as $e^{-(\sqrt{3}/2)mL}$. At $\beta = 2.427, L = 14$ ($mL \approx 11.96$), $e^{-(\sqrt{3}/2)mL} \approx 3.2\times 10^{-5}$: even for an unmeasured cubic coupling as large as $\lambda/m = 50$, $\Delta m / m < 0.04\%$—25 times smaller than our $1\text{–}2\%$ statistical precision. Thus, the conclusion is insensitive to $\lambda$ over any plausible physical range, and two volumes disagreeing above $3.0\sigma$ diagnoses **excited-state contamination, ditorelon mixing, or an ensemble/code defect**, not Lüscher wrapping.

## Amendment 2026-12-18 (Additive Only)
- **Gate 06 sweep counts**: `2.509_20x22^3` = `32,000` (`16,000 x 2`, burn-in `400`), `2.509_20x26^3` = `32,000` (`16,000 x 2`, burn-in `400`), `2.600_30^4` = `39,000` (`13,000 x 3`, burn-in `500`), `2.600_30x36^3` = `39,000` (`13,000 x 3`, burn-in `500`).
- **Gate 07 $\beta=2.700$ CPU budget**: `max_2700_hours = 48.0` h (6-core wall-clock budget; projected `42.77` h).
- **Note**: `configs/su2.json` remains frozen at SHA-256 `2e07dba58c3d8a42d54a92ac7b5e88e9d6cae9c690c8149edf72f3b3d13bb2dc`; no existing thresholds were modified.
