# Instinct review bundle, 2026-12-21

Review bundle, not code. Nothing in this folder is imported by any test or Makefile target, and
nothing here changes behaviour. The only item that would change the tree is `su2-sidecar.diff`,
which is a working-tree diff and is deliberately not applied.

Repo state when this was written: `master` at `e70dd24`. Revised 21 December after the first review:
`blocked_covariance_fit.py` is now v3.2 (the stability band excludes rows flagged as not measurements, and the verdict must clear both the median and the tightest statistical error),
`mass-gap-map.py` takes its output path as `argv[1]`, and `blocked-covariance-fit-v3.1-addendum.txt`
records both changes, the test for them, and the answer to the sidecar-wiring finding.

## What is in here

| File | What it is |
| --- | --- |
| `mass-gap-dimension-map.txt` | 367-line literature map of the mass gap by spacetime dimension: the known values at D=2 and D=3, the status of D=4, why D>4 dissolves, and what a 4 x L^3 SU(2) lattice can and cannot reach. Compiled 2026-12-20. |
| `mass-gap-map.py`, `mass-gap-map.png` | The script and figure for the finite-size-scaling part of the map. It plots the 4 x 32^3 numbers at beta = 2.50, 2.40, 2.35, 2.32 (beta_c = 2.2986, 2000 configurations each): reduced temperature, chi, tau and xi, with point size by independent configuration count. |
| `blocked-covariance-fit-v3.txt` | Spec and results note for `analysis/blocked_covariance_fit.py` v3: the one-state option for the torelon, the `ground_state_share` failed-fit flag, the run commands, the values the one-state fit should return, and the open 30x36^3 error problem. |
| `blocked_covariance_fit.py` | The script itself, as it sits in the working tree. It is untracked in the repo at `e70dd24`, so this is the only copy in the repo. |
| `blocked-covariance-fit-v3.1-addendum.txt` | What changed in v3.1, the two real-data cases that motivated it, the test, and why the sidecar-wiring finding is not a gap. |
| `su2-sidecar.diff` | Working-tree diff to `analysis/su2_spectroscopy.py` and `analysis/su2_gate04_05_runner.py` (+111 / -6): the per-config sidecar writer the blocked-covariance fit reads. |

## How far to trust each part

- **Computed from the repo's own artifacts:** the chi, tau, xi and reduced-temperature numbers behind
  `mass-gap-map.py`, and the diagnostic behaviour described in the v3 note (the single-state case
  that a two-state fit splits into a spurious light state at `A0 = 2.7e-21`; the `a*Ew = 0.0000`
  collapse on the torelon).
- **Read from the literature, not re-derived:** every number in the map's tables. Each is sourced in
  the file. Where a quantity is my multiplication of two sourced numbers (for example
  `m(0++) = 1.58(2) g_3^2`), the map says so at the point of use.
- **Heuristic, not exact:** the "independent configurations" sizing in the figure, and any statement
  in the map about what a given box can reach. The map separates proved, settled numerically, and
  open in its status column; treat that column as the load-bearing part.
- **Not in here yet:** five further papers (the 2026 existence assessment, arXiv:2612.00849, Zenodo
  24982431, hexagonmath 2610.00341v7, doi 10.33774/coe-2026-4q17x) are being read in full now. No row
  from any of them is asserted in this bundle.

## What to check first

1. Is the sidecar writer in `su2-sidecar.diff` wired where gate04/05/06 actually write their
   artifacts, and does the per-config file it writes carry every configuration the fit assumes?
2. Does `ground_state_share` (the fraction of `C(t_min)` carried by the fitted ground state, flagged
   as a failed fit below 5%) catch the collapse cases on real data as well as it does on the
   synthetic single-state case?
3. The one-state torelon fit should return `a*Ew` near 0.505 on 30^4 and 0.58 to 0.60 on 30x36^3,
   with `a*sqrt(sigma)` near 0.134 and 0.131. If it does not, the fit is picking a different window
   and the `t_min` scan is the place to see it.
4. The open problem the fit does not fix: the 30x36^3 torelon error is 2.6 to 3.4 times the 30^4
   error on identical statistics while its `a1pp` is better, which is backwards for a bigger box.
   The v3 note lists the three things to check in order.
