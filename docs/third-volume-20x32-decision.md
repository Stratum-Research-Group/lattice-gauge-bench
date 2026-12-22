# Third Volume at $\beta = 2.509$ (`20x32^3`): Spec and Decision Not to Run

**Date.** 22 December 2026.

**Decision.** **Do not run.** Both reasons the `20x32^3` run was proposed have been resolved without it, and the only remaining lever—the Lüscher $1/L$ coefficient $c$—is a nuisance parameter on which no quoted number depends.

---

## Proposed Run Spec

- **Lattice:** `Lt = 20`, `L = 32` (`20x32^3`, `Lt` held at `20` so $T = 1/L_t$ is unchanged)
- **Coupling:** $\beta = 2.509$
- **Why `L = 32` instead of `30`:** `src/su2/su2_measure.c` only builds the span-4 Polyakov level when `4 | L` (`22`, `26`, and `30` all fall back to span 2).
- **Costing:** `~14.7h` on `6` cores (`16,000` measurements already bring $\sigma$ to `1.8%`, below the mass error; `32,000` was only for `9σ` discrimination between `0.8528` and `0.9965`).

---

## Why It Was Cancelled

1. **No $a_1^{++}$ volume anomaly:** On `meas_v2` (`t = 0..6`, 2-state GLS), $a_1^{++}$ gives `0.6760 ± 0.0281` at `L = 22` and `0.7040 ± 0.0239` at `L = 26` (`0.76σ` difference).
2. **$\sigma$ is not the limiting systematic:** At $\beta = 2.509$, the torelon pair gives $\sigma = 0.031840 \pm 0.000393$ (`0.6%` on $\sqrt{\sigma}$) against `2.6%` from the mass.
3. **Only remaining lever (`c`):** `14.7h` would only tighten $c$ from `0.263 ± 1.418` to `0.83 ± 0.68` (a `2.1×` improvement on a nuisance parameter).
