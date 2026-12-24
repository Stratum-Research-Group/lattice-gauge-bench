<p align="center">
  <img src="assets/lattice_gauge_bench_logo.jpg" alt="Lattice Gauge Bench — Stratum Research Group" width="700" />
</p>

# Lattice Gauge Bench

**Audit-Grade 4D $\mathbb{Z}_2$ and $SU(2)$ Wilson Lattice Gauge Simulation & Spectroscopy Benchmark**  
*Developed and maintained by **Stratum Research Group**.*

[![C17](https://img.shields.io/badge/ISO%20C17--O3%20%7C%20OpenMP-00599C.svg)](Makefile)
[![CUDA](https://img.shields.io/badge/CUDA-make%20cuda-76B900.svg)](src/su2/su2_cuda_run.cu)
[![Lean 4](https://img.shields.io/badge/Lean%204-v4.37.0%20%7C%200%20sorry-purple.svg)](lean/LatticeGauge.lean)
[![SIMD](https://img.shields.io/badge/SIMD-AVX--512%20VPOPCNTDQ-blue.svg)](src/z2/z2_packed.h)
[![Python](https://img.shields.io/badge/Python-3.11%2B%20%7C%20NumPy-3776AB.svg)](analysis/)
[![SU(2) Lock](https://img.shields.io/badge/Pre--Registration-SHA--256%20Locked-success.svg)](configs/su2.json.sha256)
[![Gates 01--05](https://img.shields.io/badge/Gates%2001--05-PASS-brightgreen.svg)](runs/README.md)
[![Organization](https://img.shields.io/badge/Owner-Stratum%20Research%20Group-black.svg)](https://github.com/Stratum-Research-Group/lattice-gauge-bench)

**Lattice Gauge Bench** is an audit-grade 4D Euclidean Wilson lattice gauge theory simulation, scale-setting, and glueball spectroscopy benchmark engineered in strict ISO C17 (`-std=c17 -O3 -Wall -Wextra -Werror -fopenmp`) and Python. Rather than treating Monte Carlo runs as informal exploratory plots, every physical claim is structured around **pre-registered falsifiability gates (`gate01`–`gate07`)**, **deterministic cryptographic RNG parity**, **negative-control `VOID` detectors**, and **SHA-256 hash-locked threshold manifests**.

---

## Table of Contents

- [1. Scope, Epistemic Boundaries & Non-Claims](#1-scope-epistemic-boundaries--non-claims)
- [2. Architectural & Methodological Invariants (Rules G1 – G6)](#2-architectural--methodological-invariants-rules-g1--g6)
- [3. Ordered Falsifiability Gate Pipeline (`gate01` $\to$ `gate07`)](#3-ordered-falsifiability-gate-pipeline-gate01-to-gate07)
- [4. Mathematical & Physical Architecture](#4-mathematical--physical-architecture)
  - [4.1 4D $\mathbb{Z}_2$ Bit-Packed AVX-512 Kernel & Multicanonical REWHAM](#41-4d-mathbbz_2-bit-packed-avx-512-kernel--multicanonical-rewham)
  - [4.2 Pure 4D $SU(2)$ Quaternion Heat-Bath & Over-Relaxation on $S^3$](#42-pure-4d-su2-quaternion-heat-bath--over-relaxation-on-s3)
  - [4.3 Teper Spatial Blocking, APE Smearing & 15-Operator $A_1^{++}$ GEVP](#43-teper-spatial-blocking-ape-smearing--15-operator-a_1-gevp)
  - [4.4 $\mathbb{Z}_2$-Odd Torelon Scale Setting & Two-Volume Contamination Null Test](#44-mathbbz_2-odd-torelon-scale-setting--two-volume-contamination-null-test)
- [5. Verified Empirical Results (`gate01` – `gate05`)](#5-verified-empirical-results-gate01--gate05)
  - [5.1 Phase 1 (`gate01`): Bit-Exact Kernel Equivalence & Detailed Balance](#51-phase-1-gate01-bit-exact-kernel-equivalence--detailed-balance)
  - [5.2 Phase 2 (`gate02`): 4D $\mathbb{Z}_2$ First-Order Critical Coupling $\beta_c(\infty)$](#52-phase-2-gate02-4d-mathbbz_2-first-order-critical-coupling-beta_cinfty)
  - [5.3 Phase 3 (`gate03`): $SU(2)$ Quaternion Invariants & $\beta = 2.427$ Plaquette Anchor](#53-phase-3-gate03-su2-quaternion-invariants--beta--2427-plaquette-anchor)
  - [5.4 Phase 4 & 5 (`gate04`, `gate05`): $0^{++}$ Glueball Mass & Torelon String Tension](#54-phase-4--5-gate04-gate05-0-glueball-mass--torelon-string-tension)
  - [5.5 Phase 6 & 7 (`gate06`, `gate07`): Scaling Window & Continuum Closure Protocol](#55-phase-6--7-gate06-gate07-scaling-window--continuum-closure-protocol)
- [6. Workspace Layout](#6-workspace-layout)
- [7. Installation, Build & CLI Usage Guide](#7-installation-build--cli-usage-guide)
- [8. Testing, Negative Controls & CI Hash-Lock Verification](#8-testing-negative-controls--ci-hash-lock-verification)
- [9. Primary Literature & Benchmark Anchors](#9-primary-literature--benchmark-anchors)
- [10. Ownership & Governance](#10-ownership--governance)

---

## 1. Scope, Epistemic Boundaries & Non-Claims

1. **4D $\mathbb{Z}_2$ Lattice Gauge Sector (`gate01`, `gate02`)**:
   - Bit-exact update equivalence between reference scalar C17, 64-bit bit-packed scalar, and AVX-512 `VPOPCNTDQ` kernels across arbitrary even 4D tori ($L_t \times L_x \times L_y \times L_z$), empirical detailed balance across all 7 local $\Delta S \in \{-12, -8, -4, 0, +4, +8, +12\}$ buckets, and infinite-volume extrapolation of the first-order phase transition against the exact Kramers–Wannier self-dual coupling $\beta_c = \frac{1}{2}\ln(1 + \sqrt{2}) \approx 0.4406867935$.
2. **4D Pure $SU(2)$ Wilson Gauge Sector (`gate03`–`gate07`)**:
   - Parity-segregated Structure-of-Arrays (SoA) unit-quaternion Creutz / Kennedy–Pendleton heat-bath + exact quaternion reflection over-relaxation (`1 HB + 4 OR`), plaquette anchor verification, $\mathbb{Z}_2$-odd spatial Polyakov-loop torelon string tension $a\sqrt{\sigma}$ (Nambu–Goto vs leading $D=4$ Lüscher systematic), $A_1^{++}$ ($0^{++}$) glueball spectroscopy with explicit $\mathbb{Z}_2$-neutral winding-pair GEVP states, and $O(a^2\sigma)$ scaling-window continuum closure against $R_0 = m(0^{++})/\sqrt{\sigma} = 3.781(23)$ ([Athenodorou & Teper, *JHEP* **12** (2021) 082](https://doi.org/10.1007/JHEP12(2021)082)).
3. **Explicit Non-Claims**:
   - Finite-lattice numerical benchmarks on periodic 4-tori do **not** constitute a mathematical proof of a continuum Yang–Mills mass gap, do **not** address the Clay Millennium Prize problem, and simulate pure $SU(2)$ Yang–Mills rather than $N_f > 0$ or $SU(3)$ QCD.

---

## 2. Architectural & Methodological Invariants (Rules G1 – G6)

Lattice Gauge Bench enforces six engineering and statistical invariants across every C17 binary and Python analysis stage:

- **G1. Zero Dead Configuration Keys:**  
  [`configs/gates.json`](configs/gates.json) holds active Phase 1–2 thresholds and is compiled directly into `configs/gates.h` by [`Makefile`](Makefile). [`tests/test_gate02_controls.py`](tests/test_gate02_controls.py) statically asserts that **every single key** in `configs/gates.json` is actively read by executable code—preventing decorative config thresholds that silently go unchecked.
- **G2. Cryptographic Pre-Registration & Zero-Waiver Lock (`SU(2)`):**  
  [`configs/su2.json`](configs/su2.json) is SHA-256 hash-locked (`2e07dba58c3d8a42d54a92ac7b5e88e9d6cae9c690c8149edf72f3b3d13bb2dc` in [`configs/su2.json.sha256`](configs/su2.json.sha256)). [`tests/test_su2_prereg_lock.py`](tests/test_su2_prereg_lock.py) rejects any `runs/su2_gate*.json` artifact whose embedded config digest differs, that omits literal copied thresholds or explicit `sigma_multiple` margins, or that introduces any waiver/override key (`waiver`, `waived`, `skip`, `skipped`, `override_pass`, `ignore_failure`).
- **G3. Counter-Based Coordinate-Keyed Determinism (`SplitMix64`):**  
  Random draws in [`src/lattice/rng.h`](src/lattice/rng.h) are keyed purely by `(seed, sweep, color, link_idx)` via `SplitMix64`. Consequently, scalar reference code, 64-bit bit-packed code, and OpenMP/AVX-512 backends consume the **exact same uniform random numbers per link update**, enabling zero-disagreement (`0 / 1,081,600`) trajectory equivalence regardless of thread scheduling.
- **G4. Negative-Control `VOID` Rejection & Retention of Failed Topologies:**  
  Analysis pipelines actively reject frozen dynamics, synthetic uniform noise, non-tunneling canonical replica-exchange runs, contaminated pure-branch anchors, and disconnected umbrella histograms as `VOID`. When an ensemble fails a topological connectivity gate (such as `runs/muca_L16.json`, where 1D plaquette-sum biasing encounters a 4D droplet $\leftrightarrow$ cylinder seam at $P \approx 0.565$), the `VOID` artifact is **retained in `runs/` and excluded from continuum fits** rather than weakening the gate.
- **G5. Uniform $3.0\sigma$ Statistical Discipline & Mandatory $\tau_{\text{int}}$:**  
  Every statistical agreement, non-interacting ditorelon clearance, interacting winding-pair clearance, two-volume contamination null check, and Hausman window-shift check in the $SU(2)$ sector uses a single uniform **`3.0 sigma`** threshold ($p = 0.0027$ two-sided Gaussian false-alarm rate per check; $< 0.5$ expected false alarms across the entire benchmark). Integrated autocorrelation times $\tau_{\text{int}}$ (Madras–Sokal automatic windowing) are measured and required on every ensemble; an unmeasured $\tau_{\text{int}}$ fails the gate immediately.
- **G6. Coarse-Coupling Exclusion & CPU Budget Stop Rule:**  
  Coarse validation coupling $\beta = 2.427$ ($m(0^{++})/\sqrt{\sigma} \approx 3.55$, sitting $\sim 6\%$ below continuum outside the linear $O(a^2\sigma)$ scaling window) is **strictly excluded** from `continuum_fit_betas = [2.509, 2.600, 2.700]`, where including it would induce a $+2.5\sigma$ upward intercept bias. If $40^4$ and $40 \times 48^3$ ensembles at $\beta = 2.700$ exceed the workstation CPU budget, `gate06` enforces a clean pre-registered stop (`STOP_AT_GATE06_WITH_VERIFIED_FIXED_SPACING_BENCHMARKS_NO_EXTRAPOLATION_THROUGH_2427`).

---

## 3. Ordered Falsifiability Gate Pipeline (`gate01` $\to$ `gate07`)

```mermaid
flowchart TD
    subgraph Z2 ["Phase 1–2: 4D Z2 Gauge Sector (configs/gates.json)"]
        G01["gate01: Z2 Kernel Parity & Detailed Balance<br/><i>Scalar vs Bit-Packed vs AVX-512 VPOPCNTDQ • 7 dS Buckets</i>"]
        G02["gate02: 4D Z2 First-Order Critical Coupling<br/><i>Pure-Branch Anchors • MUCA / REWHAM L=4..12 • 1/L^4 Fit to beta_c</i>"]
    end

    subgraph SU2 ["Phase 3–7: Pre-Registered 4D SU(2) Wilson Sector (configs/su2.json, SHA-256 Locked)"]
        G03["gate03: Quaternion HB + OR (1:4) & Plaquette Anchor<br/><i>||q||=1, FP32/FP64 Staple, OR dS=0, KS CDF • 16x20^3 Anchor at beta=2.427</i>"]
        G04["gate04: Fixed-Spacing A1++ (0++) GEVP Spectroscopy<br/><i>3-Level Teper Blocking + Winding-Pair Basis • 16x14^3 & 16x20^3</i>"]
        G05["gate05: Z2-Odd Torelon Scale Setting (a*sqrt(sigma))<br/><i>Nambu-Goto vs Luscher Systematic <= 1% • Ditorelon Clearance >= 3 sigma</i>"]
        G06["gate06: Scaling-Window Benchmarks (beta = 2.509, 2.600)<br/><i>Two-Volume 0++, 2++, Torelon Pipeline & beta=2.700 CPU Budget Gate</i>"]
        G07["gate07: Continuum Closure & Hausman Shift (dof = 1)<br/><i>Correlated O(a^2*sigma) Linear Fit on {2.509, 2.600, 2.700} -> R0 = 3.781(23)</i>"]
    end

    G01 -->|PASS| G02
    G02 -->|PASS| G03
    G03 -->|PASS| G04
    G03 -->|PASS| G05
    G04 -->|PASS| G06
    G05 -->|PASS| G06
    G06 -->|Budget Approved| G07
```

| Gate | Sector | Target Physics & Falsifiability Checks | Artifact | Current Status |
| :--- | :--- | :--- | :--- | :--- |
| **`gate01`** | 4D $\mathbb{Z}_2$ | $1{,}081{,}600$ updates across $\ge 3$ torus shapes (`mod 64` tail coverage), `0` bit disagreements, empirical detailed balance $|z| \le 3.0$ across all 7 $\Delta S$ buckets | [`runs/gate01.json`](runs/gate01.json) | **`PASS`** (`max |z| = 1.55`) |
| **`gate02`** | 4D $\mathbb{Z}_2$ | Equal-weight multicanonical / REWHAM free-energy transition across $L \in \{6, 8, 10, 12\}$, $L=4$ RE cross-check, $1/L^4$ continuum fit within $5\times 10^{-4}$ of $\frac{1}{2}\ln(1+\sqrt{2})$ | [`runs/gate02_summary.json`](runs/gate02_summary.json) | **`PASS`** ($|\Delta\beta_c| = 4.8\times 10^{-5}$) |
| **`gate03`** | 4D $SU(2)$ | Quaternion norm, FP32/FP64 staple, OR $\Delta S = 0$, frozen-staple KS CDF $\le 0.01$, and hot/cold $16\times 20^3$ plaquette anchor at $\beta = 2.427$ | [`runs/su2_gate03.json`](runs/su2_gate03.json) | **`PASS`** (`0.53 sigma`) |
| **`gate04`** | 4D $SU(2)$ | 15-operator $A_1^{++}$ GEVP ($0^{++}$ mass $\text{rel SE} \le 2\%$), interacting winding-pair clearance $\ge 3\sigma$, and $L=14$ vs $L=20$ two-volume contamination null test | [`runs/su2_gate04.json`](runs/su2_gate04.json) | **`PASS`** (`0.26 sigma` at $L=20$) |
| **`gate05`** | 4D $SU(2)$ | $\mathbb{Z}_2$-odd spatial Polyakov torelon string tension $a\sqrt{\sigma}$ ($\text{rel SE} \le 1\%$), Nambu–Goto vs Lüscher diff $\le 1\%$, ditorelon clearance $\ge 3\sigma$ on $16^4$ & $16\times 20^3$ | [`runs/su2_gate05.json`](runs/su2_gate05.json) | **`PASS`** (`0.39 sigma` at $L=20$) |
| **`gate06`** | 4D $SU(2)$ | Two-volume scaling-window benchmarks at $\beta = 2.509$ ($20\times 22^3, 20\times 26^3$) and $\beta = 2.600$ ($30^4, 30\times 36^3$) + CPU budget evaluation for $\beta = 2.700$ | `runs/su2_gate06.json` | **Runner Ready / In Progress** |
| **`gate07`** | 4D $SU(2)$ | 3-point correlated $O(a^2\sigma)$ linear continuum closure on $\{2.509, 2.600, 2.700\}$ (`dof = 1`) against $R_0 = 3.781(23)$ + drop-`2.509` Hausman shift test | `runs/su2_gate07.json` | **Pre-Registered (Budget-Gated)** |

---

## 4. Mathematical & Physical Architecture

### 4.1 4D $\mathbb{Z}_2$ Bit-Packed AVX-512 Kernel & Multicanonical REWHAM

On a periodic 4D hypercubic lattice $\Lambda = L_t \times L_x \times L_y \times L_z$ with $V = |\Lambda|$ sites, $4V$ link variables $s_{x,\mu} \in \{+1, -1\}$, and $6V$ elementary plaquettes $P_{x,\mu\nu} = s_{x,\mu} s_{x+\hat{\mu},\nu} s_{x+\hat{\nu},\mu} s_{x,\nu}$, the $\mathbb{Z}_2$ Wilson action is:

$$S[s] = -\beta \sum_{x \in \Lambda} \sum_{0 \le \mu < \nu \le 3} P_{x,\mu\nu} = -\beta Q[s]$$

- **Bit-Packed Representation ([`src/z2/z2_packed.c`](src/z2/z2_packed.c))**: Each link $s \in \{+1, -1\}$ is encoded as a single bit $b \in \{0, 1\}$ ($s = 1 - 2b$) packed into 64-bit words. Plaquette signs reduce to 4-way bitwise XORs (`b_1 ^ b_2 ^ b_3 ^ b_4`), and global plaquette sums reduce via hardware AVX-512 `VPOPCNTDQ` (`_mm512_popcnt_epi64`) with explicit tail-masking verified for `n_plaq mod 64 != 0`.
- **Overcoming Supercritical Interface Trapping ([`src/z2/z2_muca.c`](src/z2/z2_muca.c))**: Because 4D $\mathbb{Z}_2$ gauge theory undergoes a strong first-order bulk/confinement transition at $\beta_c = \frac{1}{2}\ln(1+\sqrt{2})$, canonical $\beta$-parallel-tempering freezes on $L \ge 6$ due to topologically non-contractible center-vortex sheets. `z2_muca` implements flat-histogram multicanonical (Wang–Landau / iterative bias refinement) and windowed umbrella Replica-Exchange WHAM (REWHAM) directly in the total plaquette sum $Q$, extracting $\beta_c(L)$ via the exact equal-area bipartite free-energy criterion $w_{\text{dis}}(\beta_c) = w_{\text{ord}}(\beta_c) = \frac{1}{2}$ and extrapolating to $V \to \infty$ via finite-size first-order scaling:

$$\beta_c(L) = \beta_c(\infty) + \frac{c_4}{L^4}$$

### 4.2 Pure 4D $SU(2)$ Quaternion Heat-Bath & Over-Relaxation on $S^3$

Every $SU(2)$ gauge link $U_{x,\mu} \in SU(2)$ is isomorphically represented in [`src/su2/su2_quat.h`](src/su2/su2_quat.h) as a unit quaternion $q = (q_0, q_1, q_2, q_3) \in S^3$ ($\|q\|_2 = 1$):

$$U(q) = q_0 \mathbf{1} + i \sum_{k=1}^{3} q_k \sigma_k, \qquad \frac{1}{2}\operatorname{Re}\operatorname{Tr}(U(a)\,U(b)^\dagger) = a \cdot b$$

Under the pure 4D $SU(2)$ Wilson plaquette action ($\beta = 4 / g^2$):

$$S_W[U] = \beta \sum_{p} \left(1 - \frac{1}{2}\operatorname{Re}\operatorname{Tr} U_p\right)$$

the sum of the 6 staples surrounding link $U_{x,\mu}$ satisfies $\Sigma_{x,\mu} = \kappa\,\tilde{V}$ with scalar magnitude $\kappa = \|\Sigma_{x,\mu}\|_2 \ge 0$ and $\tilde{V} \in SU(2)$, reducing the local conditional Boltzmann weight to $\exp(\beta \kappa \, q \cdot \tilde{v})$.

- **Parity-Segregated SoA Memory Layout**: `SU2Field32` stores `q0, q1, q2, q3` in contiguous checkerboard-parity arrays (`index = (par * 4 + mu) * half_vol + cb_idx`) with precomputed staple gather tables (`cb_staple_idx`), allowing lock-free OpenMP vectorization across half-volumes.
- **Exact Hybrid `1 HB + 4 OR` Sweep**:
  1. *Heat-Bath*: Samples radial coordinate $x_0 \in [-1, 1]$ from $dP(x_0) \propto \sqrt{1 - x_0^2}\,e^{\alpha x_0}\,dx_0$ ($\alpha = \beta\kappa$) using Creutz rejection for $\alpha < 1.5$ and **Kennedy–Pendleton** logarithmic mapping for $\alpha \ge 1.5$, followed by uniform $S^2$ direction sampling and quaternion rotation onto $\tilde{v}$.
  2. *Microcanonical Over-Relaxation*: Reflects $q$ deterministically across the unit staple direction $\tilde{v}$ on $S^3$:
     $$q' = 2(q \cdot \tilde{v})\tilde{v} - q \quad \Longleftrightarrow \quad U' = \tilde{V} U^\dagger \tilde{V}$$
     preserving local action identically ($\Delta S_{\text{local}} = 0$ to machine precision) while suppressing random-walk critical slowing down ($\tau_{\text{int}}(\text{plaq}) \approx 1.4\text{–}1.9$ sweeps).

### 4.3 Teper Spatial Blocking, APE Smearing & 15-Operator $A_1^{++}$ GEVP

To isolate the physical ground-state scalar glueball $A_1^{++}$ ($J^{PC} = 0^{++}$) from ultraviolet link fluctuations and ditorelon wrap-around states, [`src/su2/su2_measure.c`](src/su2/su2_measure.c) and [`analysis/su2_spectroscopy.py`](analysis/su2_spectroscopy.py) construct a 3-level Teper spatial blocking + APE smearing hierarchy ($l \in \{0, 1, 2\}$):

$$U_i^{(s+1)}(t, \mathbf{x}) = \mathcal{P}_{SU(2)}\!\left( U_i^{(s)}(t, \mathbf{x})\,U_i^{(s)}(t, \mathbf{x} + a_s \hat{\imath}) + \alpha_{\text{APE}} \sum_{j \neq i} \Sigma_{ij}^{(s)}(t, \mathbf{x}) \right)$$

On each Euclidean time slice $t \in \{0, \dots, L_t - 1\}$ and blocking level $l$, five zero-momentum cubic-$A_1^{++}$ operators are measured (15 operators total):
1. **12 Contractible Spatial Loops**: $1\times 1$ spatial plaquette, $1\times 2$ planar rectangle, $2\times 2$ planar square, and 6-link 3D chair/hexagon loop averaged over cubic orientations.
2. **3 $\mathbb{Z}_2$-Neutral Winding-Pair Operators**: Oppositely-winding spatial Polyakov-loop pairs $\mathcal{O}_{\text{pair}}^{(l)}(t) = \frac{1}{3}\sum_{i \in \{x,y,z\}} \left(\frac{1}{2}\operatorname{Tr} P_i^{(l)}(t)\right)^2$, explicitly projecting out any $2\times\text{torelon}$ mixing in the $A_1^{++}$ channel.

Vacuum-subtracted cross-correlators $C_{ab}(t) = \langle \tilde{\mathcal{O}}_a(t_0 + t)\,\tilde{\mathcal{O}}_b(t_0) \rangle$ are diagonalized via a regularized Generalized Eigenvalue Problem (GEVP) inside single-elimination jackknife blocks:

$$C(t)\,v_n = \lambda_n(t, t_0)\,C(t_0)\,v_n, \qquad a m_{\text{eff}}^{(n)}(t) = \ln\!\left(\frac{\lambda_n(t, t_0)}{\lambda_n(t + 1, t_0)}\right)$$

### 4.4 $\mathbb{Z}_2$-Odd Torelon Scale Setting & Two-Volume Contamination Null Test

- **Independent Torelon String Tension (`gate05`)**: Single-winding spatial Polyakov loops $P_i(t)$ carry nontrivial $\mathbb{Z}_2$ center charge and are strictly orthogonal to $A_1^{++}$ glueballs on a periodic torus. From the ground-state torelon energy $a E_w(L)$ on spatial box size $L$, the string tension $a\sqrt{\sigma}$ is extracted via the closed-string **Nambu–Goto** spectrum and cross-checked against the leading $D=4$ **Lüscher** universal flux-tube correction:

$$a E_w^{\text{NG}}(L) = (a^2\sigma)L \sqrt{1 - \frac{2\pi}{3(a^2\sigma)L^2}}, \qquad a E_w^{\text{Lüscher}}(L) = (a^2\sigma)L - \frac{\pi}{3L}$$

- **Why the Two-Volume Check Is a Contamination Null Test (`gate04`, `gate06`)**: Because the cubic vertex $0^{++} \to 0^{++} + 0^{++}$ is permitted in pure $SU(N)$, Lüscher's leading virtual-wrapping mass shift ([*Commun. Math. Phys.* **104** (1986) 177](https://doi.org/10.1007/BF01211589), Eq. 1.4) scales as $\exp\!\left(-\frac{\sqrt{3}}{2} m L\right)$. At $m L \ge 11.8$, $\exp\!\left(-\frac{\sqrt{3}}{2} m L\right) \lesssim 3.6 \times 10^{-5}$, making physical finite-volume wrapping $< 0.04\%$—more than $25\times$ smaller than the $1\text{–}2\%$ statistical precision target. Any $>3.0\sigma$ discrepancy between the smaller and larger spatial volumes at fixed $\beta$ therefore diagnoses **excited-state contamination, ditorelon mixing, or an ensemble defect**, rather than physical Lüscher wrapping.

---

## 5. Verified Empirical Results (`gate01` – `gate05`)

All results below are tracked in [`runs/`](runs/) with full reproduction commands and random seeds documented in [`runs/README.md`](runs/README.md).

### 5.1 Phase 1 (`gate01`): Bit-Exact Kernel Equivalence & Detailed Balance

Verified in [`runs/gate01.json`](runs/gate01.json) on AVX-512 hardware (`avx512vpopcntdq`):
- **Trajectory Parity**: `1,081,600` proposed link updates across 3 distinct 4D lattice geometries (`n_words = [16, 81, 120]`, explicitly exercising `n_plaq mod 64 == 32` non-zero tail masking) $\implies$ **`0` bit disagreements** between `z2_scalar`, `z2_packed` (scalar popcount), and `z2_packed` (`avx512vpopcntdq`).
- **Detailed Balance**: Threshold table max relative error `0.000e+00` ($\le 10^{-12}$); empirical acceptance probabilities across $200{,}000$ randomized sweeps per $\beta \in \{0.0, 0.44, 0.50\}$ and all 7 $\Delta S$ buckets achieve $\max |z| = \mathbf{1.5537} \le 3.0$.

### 5.2 Phase 2 (`gate02`): 4D $\mathbb{Z}_2$ First-Order Critical Coupling $\beta_c(\infty)$

Verified across pure-branch hysteresis scans (`runs/branch_L*.csv`), $L=4$ canonical replica-exchange vs MUCA cross-validation ([`runs/muca_L4.json`](runs/muca_L4.json): $\beta_c^{\text{RE}}(4) = 0.43772(144)$ vs $\beta_c^{\text{MUCA}}(4) = 0.43721(31)$, pull $= 0.346\sigma$), and multicanonical / REWHAM volume ladders:

| Lattice $L^4$ | Gate Verdict | $\beta_c(L)$ | Total SE | Latent Heat $\Delta P(L)$ | Branch Pull | $\chi_{\max}/V$ | Barrier Passages | `gap_frac` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`6^4`** | **`PASS`** | `0.439997` | `9.4e-5` | `0.41454(60)` | `0.044 sigma` | `0.2597` | `121` | `0.000` |
| **`8^4`** | **`PASS`** | `0.440467` | `6.6e-5` | `0.41412(38)` | `0.095 sigma` | `0.2579` | `15` | `0.000` |
| **`10^4`** | **`PASS`** | `0.440568` | `3.7e-5` | `0.41492(97)` | `0.230 sigma` | `0.2585` | `40` | `0.000` |
| **`12^4`** | **`PASS`** | `0.440675` | `2.4e-6` | `0.41370(24)` | `0.028 sigma` | `0.2568` | `7` | `0.000` |
| `16^4` | `VOID` *(retained)* | — | — | `0.41404(17)` | `0.071 sigma` | `0.2572` | `6` | `0.019` |

- **3-Volume Continuum Extrapolation ($L \in \{8, 10, 12\}$, `dof = 1`, [`runs/gate02_summary.json`](runs/gate02_summary.json))**:  
  $$\beta_c(\infty) = \mathbf{0.440735(19)} \quad \text{vs} \quad \beta_c^{\text{exact}} = \frac{1}{2}\ln(1+\sqrt{2}) = 0.4406868 \quad (|\Delta| = 4.84\times 10^{-5} \le 5\times 10^{-4},\ \chi^2/\text{dof} = 1.67,\ \mathbf{\text{PASS}})$$
- **4-Volume Continuum Extrapolation ($L \in \{6, 8, 10, 12\}$, `dof = 2`, [`runs/gate02_4vol_summary.json`](runs/gate02_4vol_summary.json))**:  
  $$\beta_c(\infty) = \mathbf{0.440722(7)} \quad (|\Delta| = 3.55\times 10^{-5} \le 5\times 10^{-4},\ \chi^2/\text{dof} = 1.28,\ \mathbf{\text{PASS}})$$

### 5.3 Phase 3 (`gate03`): $SU(2)$ Quaternion Invariants & $\beta = 2.427$ Plaquette Anchor

Verified in [`runs/su2_gate03.json`](runs/su2_gate03.json):
- **Unit-Quaternion Drift (`983,040` FP32 updates)**: $\max |\|q\|_2 - 1| = 1.57 \times 10^{-7} \le 2 \times 10^{-6}$.
- **FP32 vs FP64 Staple Accuracy (`110,592` checks)**: $\max |\Sigma_{\text{fp32}} - \Sigma_{\text{fp64}}| = 7.88 \times 10^{-7} \le 10^{-5}$.
- **Over-Relaxation Microcanonical Exactness (`110,592` updates)**: $\max |\Delta S_{\text{local}}| = 9.15 \times 10^{-7}$ in FP32 ($8.62 \times 10^{-15}$ in FP64) $\le 10^{-6}$.
- **Kennedy–Pendleton Radial Distribution (`4 x 100,000` draws across $\alpha \in \{0, 1, 5, 15\}$)**: $\max D_{\text{KS}} = 0.00342 \le 0.01$.
- **Published Plaquette Anchor ($16 \times 20^3$ at $\beta = 2.427$)**: Combined hot + cold start plaquette $\langle P \rangle = \mathbf{0.6364407(208)}$ vs Athenodorou & Teper `0.6364293(46)` (**`0.53 sigma <= 3.0`**, hot-vs-cold agreement `1.20 sigma`, $N_{\text{ind}} = 282\text{–}364 \ge 200$, $\tau_{\text{int}} = 1.44\text{–}1.78$).

### 5.4 Phase 4 & 5 (`gate04`, `gate05`): $0^{++}$ Glueball Mass & Torelon String Tension

Verified in [`runs/su2_gate04.json`](runs/su2_gate04.json) and [`runs/su2_gate05.json`](runs/su2_gate05.json) at fixed coarse validation coupling $\beta = 2.427$:

| Observable / Check | Lattice Box | Post-Burn-In Sweeps ($N_{\text{ind}}$) | Measured Value | Published Target (JHEP 12 (2021) 082) | Pull / Margin | Gate Limit | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$a m(0^{++})$ (`gate04`)** | $16 \times 14^3$ | $28{,}000$ ($6{,}936$) | `0.8699(140)` (`1.61%`) | `0.854(8)` | `0.99 sigma` | $\le 3.0\sigma$, $\le 2\%$ | **`PASS`** |
| **$a m(0^{++})$ (`gate04`)** | $16 \times 20^3$ | $24{,}000$ ($6{,}119$) | `0.8512(146)` (`1.72%`) | `0.8469(76)` | `0.26 sigma` | $\le 3.0\sigma$, $\le 2\%$ | **`PASS`** |
| **Winding-Pair Clearance** | $16 \times 14^3$ / $20^3$ | — | $a E_{\text{pair}} = 1.400(49)$ / $2.50(29)$ | $> a m(0^{++})$ | `10.6 sigma` / `5.6 sigma` | $\ge 3.0\sigma$ | **`PASS`** |
| **2-Volume Null Test** | $L=20$ vs $L=14$ | — | $|\Delta a m| = 0.0187(202)$ | $0$ | `0.92 sigma` | $\le 3.0\sigma$ | **`PASS`** |
| **$a\sqrt{\sigma}_{\text{NG}}$ (`gate05`)** | $16^4$ | $12{,}800$ ($3{,}310$) | `0.23696(135)` (`0.57%`) | `0.2390(8)` | `1.30 sigma` | $\le 3.0\sigma$, $\le 1\%$ | **`PASS`** |
| **$a\sqrt{\sigma}_{\text{NG}}$ (`gate05`)** | $16 \times 20^3$ | $24{,}000$ ($8{,}283$) | `0.23966(114)` (`0.48%`) | `0.24013(41)` | `0.39 sigma` | $\le 3.0\sigma$, $\le 1\%$ | **`PASS`** |
| **NG vs Lüscher Diff** | $16^4$ / $16 \times 20^3$ | — | `0.14%` / `0.05%` | $\le 1.0\%$ | — | $\le 1.0\%$ | **`PASS`** |
| **Ditorelon $2E_w - m_0$** | $16^4$ / $16 \times 20^3$ | — | $+0.809$ / $+1.339$ | $> 0$ | `32.2 sigma` / `52.6 sigma` | $\ge 3.0\sigma$ | **`PASS`** |

On the shared $16 \times 20^3$ ensemble, the jackknife dimensionless ratio is $m(0^{++})/\sqrt{\sigma} = \mathbf{3.5518(642)}$ (`-6.06%` below the continuum limit `3.781(23)`), empirically confirming the known strong-coupling lattice-artifact knee at $\beta = 2.427$ and validating its pre-registered exclusion from `continuum_fit_betas`.

### 5.5 Phase 6 & 7 (`gate06`, `gate07`): Scaling Window & Continuum Closure Protocol

Full details of the scaling-window specification are frozen in [`configs/SU2_PREREGISTRATION.md`](configs/SU2_PREREGISTRATION.md) and [`configs/su2.json`](configs/su2.json):
- **`gate06` ([`analysis/su2_gate06_runner.py`](analysis/su2_gate06_runner.py))**: Executes two-volume ensembles at $\beta = 2.509$ ($20\times 22^3, 20\times 26^3$) and $\beta = 2.600$ ($30^4, 30\times 36^3$) measuring plaquette, $a\sqrt{\sigma}$, $a m(0^{++})$, and $E^{++}$ ($a m(2^{++})$) diagnostics, and projects empirical workstation CPU hours required for $\beta = 2.700$ ($40^4, 40\times 48^3$).
- **`gate07` ([`analysis/su2_gate07_runner.py`](analysis/su2_gate07_runner.py))**: Executes the $\beta = 2.700$ ensembles and performs the 3-point correlated $O(a^2\sigma)$ linear continuum fit $R(a) = R_0 + c\,(a^2\sigma)$ on $\{2.509, 2.600, 2.700\}$ (`dof = 1`) plus the correlated Hausman window-shift test on dropping $\beta = 2.509$.

### 5.6 Effective-Mass Certificate, CUDA Backend & Strong-Coupling Chain

- **Data-to-Bound `torelon` Certificate ([`docs/effective-mass-bound.md`](docs/effective-mass-bound.md), [`docs/certificate-and-chain-framing.md`](docs/certificate-and-chain-framing.md))**: Lean 4–verified minimum effective mass and multi-state periodic-time cosh inversion (`lean/LatticeGauge/EffectiveMassBound.lean`) composed with exact empirical-Bernstein inversion (`δ = 0.05`, union bound `m = 7`). Clean CUDA `SU2MV002` runs (`fce38ba`, `backend=cuda`, `git_dirty=false`, `.meta` sidecars):
  - **4-level headline (`n_ops=12, B=24`):** `2509_20x22` `m_min ≤ 0.841`, `2509_20x26` `m_min ≤ 1.183`, `2600_30x30` `m_min ≤ 0.772`.
  - **3-level replication (`--max-smear-levels 3`, `n_ops=9, B=18`):** `0.887 / 1.299 / 0.881` vs December `SU2MV001` `0.888 / 1.279 / 0.886` (`-0.21% / +1.59% / -0.58%`).
  - **Scope:** conditional on `EmpBernsteinTail` / unproved mixing gap `γ`; `a1pp_15op` (`38×–72×` loose) and `e2pp` (`1,496×–4,997×` loose) remain vacuous at `N = 13k–16k`.
- **Optional CUDA Backend (`make cuda`, [`src/su2/su2_cuda_run.cu`](src/su2/su2_cuda_run.cu))**: Mirrors CPU/AVX `SU2MV002` output and `.meta` provenance (`backend=cuda`), with `~7e-8` single-sweep arithmetic parity (`4⁴`) and `~166×` end-to-end speedup over CPU `T=12`. CI compiles with `make cuda NVCC=nvcc CUDA_ARCH=sm_80` (`.github/workflows/ci.yml`).
- **`2.600_30^4` Pre-Registration Resolution ([`docs/30x4-span2-preregistration.md`](docs/30x4-span2-preregistration.md), `0743b36`)**: Bracketing `L = 30` with span-4 `L = 28` and `L = 36` under a locked blind `1.0σ` flatness criterion (`t = 3`, identical plaquette `0.670011`) acquitted the span-2 fallback and retired `gate06`'s `3.51σ` flag as a `~1–2%` finite-volume effect at `L = 28–30`.
- **Deep Strong-Coupling Lean 4 Mass-Gap Chain ([`docs/strong-coupling-mass-gap-chain.md`](docs/strong-coupling-mass-gap-chain.md), `32d34db`)**: Six-stage zero-`sorry` Lean 4 proof (standard axioms only) establishing infinite-volume exponential decay of $S_2$ for $0 < \beta < 1/(20 e^a)$ (`β_0^OS(0) = 0.05`, `Δ_OS(0.025, 0) ≥ log 2`). Separate regime from `β = 2.509–2.600` and does not construct the full 4D Haar product measure in one instantiation.

---

## 6. Workspace Layout

```text
lattice-gauge-bench/
├── assets/
│   ├── lattice_gauge_bench_logo.jpg   # Primary Stratum Research Group project identity mark (1376x768)
│   ├── lattice_gauge_bench_logo.png   # Lossless primary project logo
│   └── logos/                         # All 7 rendered Lattice Gauge Bench concept marks (.jpg & .png)
├── configs/
│   ├── gates.json                     # Live Phase 1-2 (gate01, gate02) thresholds -> compiled to configs/gates.h
│   ├── su2.json                       # Frozen Phase 3-7 (gate03-gate07) SU(2) pre-registration contract
│   ├── su2.json.sha256                # Cryptographic SHA-256 lockfile for configs/su2.json
│   └── SU2_PREREGISTRATION.md         # Human-readable SU(2) sector specification & Luscher wrapping derivation
├── src/
│   ├── main.c                         # Unified CLI benchmark entry point (build/lattice-bench)
│   ├── lattice/
│   │   ├── geom.h                     # 4D periodic hypercubic geometry, parity & coordinate indexing
│   │   └── rng.h                      # Deterministic coordinate-keyed SplitMix64 PRNG
│   ├── z2/
│   │   ├── z2_scalar.c / .h           # Reference scalar 4D Z2 Metropolis engine
│   │   ├── z2_packed.c / .h           # 64-bit bit-packed + AVX-512 VPOPCNTDQ Z2 engine & biased updater
│   │   ├── z2_branch.c                # Pure-branch ordered/disordered hysteresis ladder scanner
│   │   ├── z2_scan.c                  # Canonical beta-replica-exchange & single-beta ensemble generator
│   │   └── z2_muca.c                  # Plaquette-biased Wang-Landau / multicanonical & umbrella REWHAM engine
│   └── su2/
│       ├── su2_quat.c / .h            # FP64 & parity-SoA FP32 SU(2) quaternion Creutz/KP heat-bath + OR engine
│       ├── su2_measure.c / .h         # 3-level Teper spatial blocking + APE smearing (A1++, E++, Z2-odd torelon)
│       ├── su2_gate03.c               # Gate 03 quaternion invariant harness & ensemble runner
│       └── su2_run.c                  # Chunked binary production generator for SU(2) spectroscopy ensembles
├── analysis/
│   ├── gate02_analysis.py             # Canonical RE transition analyzer with negative-control VOID detectors
│   ├── muca_analysis.py               # Multicanonical / REWHAM free-energy reweighter & 1/L^4 continuum fitter
│   ├── validate_ensemble.py           # Single-beta stationarity, autocorrelation & error-scaling validator
│   ├── su2_spectroscopy.py            # Binary loader, Madras-Sokal tau_int, regularized GEVP & jackknife engine
│   ├── su2_gate03_analysis.py         # Gate 03 invariant verifier & 16x20^3 plaquette anchor evaluator
│   ├── su2_gate04_05_runner.py        # Gate 04 (0++ GEVP) & Gate 05 (torelon string tension) runner
│   ├── su2_gate06_runner.py           # Gate 06 (beta=2.509, 2.600) runner & beta=2.700 CPU budget gate
│   └── su2_gate07_runner.py           # Gate 07 (beta=2.700) runner & 3-point O(a^2*sigma) continuum closure
├── tests/
│   ├── test_gate01.c                  # C17 kernel equivalence (1.08M updates) & 7-bucket detailed-balance gate
│   ├── test_gate02_controls.py        # Zero-unread-keys check + 12-seed noise/frozen/drift negative controls
│   └── test_su2_prereg_lock.py        # SHA-256 config lock, uniform 3-sigma check & zero-waiver schema validator
├── runs/
│   ├── README.md                      # Complete deterministic reproduction commands, seeds & run manifests
│   ├── gate01.json                    # Verified Phase 1 kernel & detailed-balance receipt
│   ├── gate02_summary.json            # Verified Phase 2 1/L^4 continuum transition receipt
│   ├── su2_gate03.json                # Verified Phase 3 SU(2) kernel & plaquette anchor receipt
│   ├── su2_gate04.json                # Verified Phase 4 SU(2) A1++ (0++) spectroscopy receipt
│   └── su2_gate05.json                # Verified Phase 5 SU(2) torelon scale-setting receipt
├── scripts/
│   └── build_logos.py                 # 4x-supersampled generator for the project identity & 7 concept logos
├── Makefile                           # Strict ISO C17 build, gate header codegen, test & benchmark targets
└── README.md
```

---

## 7. Installation, Build & CLI Usage Guide

### Host Prerequisites
- **OS & Architecture**: x86_64 Linux (AVX-512 `VPOPCNTDQ` required when `gate01.require_avx512 = true`; configurable in [`configs/gates.json`](configs/gates.json))
- **C Toolchain**: `gcc` (or `clang`) supporting ISO C17, OpenMP (`-fopenmp`), and `-march=native`
- **Python Environment**: Python 3.11+ with `numpy` (`python3 -c "import numpy"`)

### 1. Build All Binaries
Compiling `make all` automatically generates `configs/gates.h` from `configs/gates.json` and builds all 7 C17 executables (`lattice-bench`, `test_gate01`, `z2_scan`, `z2_branch`, `z2_muca`, `su2_gate03`, `su2_run`) with `-std=c17 -O3 -Wall -Wextra -Werror -fopenmp`:

```bash
make all
# Optional CUDA backend (build/su2_cuda_run):
make cuda
```

### 2. Run the Fast Verification Gate Suite (`make test`)
Executes `gate01` C17 kernel equivalence & detailed balance (`~30s`), `gate02` Python negative-control & zero-unread-keys checks, and the `SU(2)` SHA-256 pre-registration lock & live artifact schema audit:

```bash
make test
```

### 3. Quick 4D $\mathbb{Z}_2$ Bit-Packed Throughput Benchmark (`make bench`)
```bash
make bench
# Equivalent direct invocation:
./build/lattice-bench --group z2 --backend packed --beta 0.44 --shape 8x8x8x8 --seed 42 --therm 200 --sweeps 100
```

### 4. Reproducing $SU(2)$ Gate Runs
```bash
# Gate 03: Quaternion invariants + beta=2.427 plaquette anchor ensembles
python3 analysis/su2_gate03_analysis.py

# Gate 04 & Gate 05: Fixed-spacing A1++ (0++) spectroscopy & Z2-odd torelon scale setting at beta=2.427
python3 analysis/su2_gate04_05_runner.py --n-meas-14 14000 --n-meas-16 6400 --n-meas-20 12000 --stride 2 --burn-in 400

# Gate 06: Scaling-window ensembles (beta=2.509, 2.600) + empirical CPU budget gate for beta=2.700
python3 analysis/su2_gate06_runner.py
```

For exact random seeds and command lines for every tracked artifact in `runs/`, see [**`runs/README.md`**](runs/README.md).

---

## 8. Testing, Negative Controls & CI Hash-Lock Verification

Lattice Gauge Bench validates its analysis code against adversarial synthetic failure modes on every `make test` invocation:

1. **[`tests/test_gate01.c`](tests/test_gate01.c)**:
   - Verifies analytic threshold tables against $\exp(-\beta \Delta S)$ across all 128 7-bit local `(link, 6-staple)` states.
   - Verifies empirical Metropolis acceptance rates across $200{,}000$ randomized sweeps per $\beta$.
   - Verifies bit-for-bit trajectory agreement across $1{,}081{,}600$ updates spanning shapes with non-zero 64-bit word tails.
2. **[`tests/test_gate02_controls.py`](tests/test_gate02_controls.py)**:
   - Static config coverage audit: fails if any threshold in `configs/gates.json` is unread.
   - Confirms `VOID` classification on frozen dynamics, 12 independent seeds of i.i.d. uniform `[0.48, 0.93]` noise, single-phase monotone drift, narrow $\beta$-ladders, `CONTAMINATED` hysteresis branches, and disconnected bimodal histograms.
3. **[`tests/test_su2_prereg_lock.py`](tests/test_su2_prereg_lock.py)**:
   - Verifies `SHA-256(configs/su2.json)` matches `configs/su2.json.sha256`.
   - Walks every live `runs/su2_gate*.json` receipt and synthetic negative-control fixture to enforce uniform `3.0 sigma` limits, non-empty measured `tau_int` dictionaries, literal copied thresholds, and zero waiver/override flags.

---

## 9. Primary Literature & Benchmark Anchors

- **K. G. Wilson**, *"Confinement of quarks"*, Phys. Rev. D **10**, 2445 (1974).
- **M. Creutz, L. Jacobs, and C. Rebbi**, *"Experiments with a gauge-invariant Ising system"*, Phys. Rev. Lett. **42**, 1390 (1979) — exact 4D $\mathbb{Z}_2$ self-dual coupling $\beta_c = \frac{1}{2}\ln(1 + \sqrt{2})$.
- **M. Creutz**, *"Monte Carlo study of quantized $SU(2)$ gauge theory"*, Phys. Rev. D **21**, 2308 (1980); **A. D. Kennedy and B. J. Pendleton**, *"Improved heatbath method for Monte Carlo calculations in lattice gauge theories"*, Phys. Lett. B **156**, 393 (1985).
- **M. Lüscher**, *"Volume dependence of the energy spectrum in massive quantum field theories. I. Stable particle states"*, Commun. Math. Phys. **104**, 177 (1986).
- **M. Teper**, *"An improved method for lattice glueball calculations"*, Phys. Lett. B **183**, 345 (1987).
- **N. Madras and A. D. Sokal**, *"The pivot algorithm: A highly efficient Monte Carlo method for the self-avoiding walk"*, J. Stat. Phys. **50**, 109 (1988) — automatic windowing estimator for $\tau_{\text{int}}$.
- **A. Athenodorou and M. Teper**, *"SU(N) gauge theories in 3+1 dimensions: glueball spectrum, string tensions and topology"*, JHEP **12** (2021) 082 ([arXiv:2106.00364](https://arxiv.org/abs/2106.00364)) — Tables 1, 22, and 29 anchor values for pure 4D $SU(2)$.

---

## 10. Ownership & Governance

**Lattice Gauge Bench** is designed, owned, and maintained by **Stratum Research Group (SRG)**. Visual identity marks live in [`assets/`](assets/) and are deterministically regenerated via `python3 scripts/build_logos.py`.
