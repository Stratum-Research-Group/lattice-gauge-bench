# lattice-gauge-bench

Audit-grade 4D $\mathbb{Z}_2$ and **$SU(2)$** Wilson lattice gauge simulation benchmark in ISO C17 (`-O3 -Wall -Wextra -Werror -fopenmp`) and Python, structured around pre-registered falsifiability gates and negative controls.

## Scope & Non-Claims

- **Target benchmark**:
  1. **Phase 1–2 (`gate01`, `gate02`)**: 4D $\mathbb{Z}_2$ scalar vs bit-packed / AVX-512 `VPOPCNTDQ` kernel equivalence, empirical detailed balance across all 7 $\Delta S$ buckets, and first-order transition location near the exact self-dual coupling $\beta_c = \frac{1}{2}\ln(1+\sqrt{2}) \approx 0.4406868$ with explicit `VOID` rejection of frozen, noisy, or non-tunneling runs.
  2. **Phase 3–7 (`gate03`–`gate07`, pre-registered in [`configs/SU2_PREREGISTRATION.md`](configs/SU2_PREREGISTRATION.md) — not yet implemented)**: Pure 4D **$SU(2)$** quaternion heat-bath + over-relaxation, plaquette anchor, $\mathbb{Z}_2$-odd torelon string tension $a\sqrt{\sigma}$ (Nambu–Goto vs leading Lüscher systematic), $A_1^{++}$ ($0^{++}$) glueball spectroscopy with explicit neutral winding-pair GEVP states, and scaling-window continuum test against the $SU(2)$ ratio $R_0 = m(0^{++})/\sqrt{\sigma} = 3.781(23)$ (Athenodorou & Teper, JHEP 12 (2021) 082).
- **Not a claim**: Finite-lattice benchmarks do not prove a continuum Yang–Mills mass gap, solve the Clay Millennium problem, or simulate $SU(3)$ QCD.

## Active vs Pre-Registered Configuration

- [`configs/gates.json`](configs/gates.json): **Live** Phase 1–2 (`gate01`, `gate02`) thresholds only; compiled into `configs/gates.h` by `Makefile` and read directly by `tests/` and `analysis/`. Every key in `configs/gates.json` is consumed by active code.
- [`configs/SU2_PREREGISTRATION.md`](configs/SU2_PREREGISTRATION.md) & [`configs/su2.json`](configs/su2.json): Pre-registered $SU(2)$ Phases 3–7 specification (`gate03`–`gate07`, SHA-256 hash-locked by `tests/test_su2_prereg_lock.py`, precision prerequisites, uniform `3.0 sigma` ditorelon/contamination/Hausman rules, Lüscher $e^{-(\sqrt{3}/2)mL}$ sourcing, and exclusion of $\beta = 2.427$ from the primary linear continuum fit), frozen before `src/su2/` is written.

## Quickstart

```bash
make all
make test   # Runs gate01 C17 kernel/detailed-balance gate + gate02 Python negative controls
make bench  # Runs 8^4 Z2 packed benchmark with thermalization
```

See [`runs/README.md`](runs/README.md) for exact run manifests and reproduction commands.
