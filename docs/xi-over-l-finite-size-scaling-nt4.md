# The $\xi_{2\mathrm{nd}}/L$ finite-size scaling study at $N_t = 4$

This note records a finite-size scaling (FSS) study of the SU(2) deconfinement transition at
$N_t = 4$: the grid, the fit forms, the two results ($\beta_c$ and $\nu$), and the two
caveats that bound what each of them means. It exists because the study was quoted in three
different forms on 22 December 2026, one of which (treating $\beta_c = 2.2996$ as a
confirmation of the published $2.2986(6)$) was wrong for a reason that is easy to repeat: the
two numbers come from different observables.

**Provenance of the numbers.** The ensembles and the fits were produced outside this
repository. Every number below is a recorded output of that run, reported with the definition
it was computed under. The fit script is **not** in this repository, so these fits cannot be
reproduced from source here; the script should be added next to this note when it is located.
Nothing in this note should be read as a claim of reproducibility until that is done.

## The grid and the observable

- Pure SU(2), Wilson action, $N_t = 4$.
- $L \in \{16, 24, 32\}$ and $\beta \in \{2.290, 2.293, 2.296, 2.298, 2.300\}$: 15 points.
- Observable: $\xi_{2\mathrm{nd}}/L$, where $\xi_{2\mathrm{nd}}$ is the second-moment
  correlation length built from $S(0)/S(k_1)$ on $L_{\mathrm{sub}} = 4$ subvolume-averaged
  Polyakov loops. This is a spatial correlation length of the Polyakov-loop field, not a
  Binder cumulant.

## The fit

The scaling variable is $x = (\beta - \beta_c)\, L^{1/\nu}$, and $\xi_{2\mathrm{nd}}/L$ is
fitted with the standard FSS ansatz expanded to first order (linear) or second order
(quadratic) in $x$, with an optional $L^{-\omega}$ correction term. Fifteen points against
four parameters leaves 11 degrees of freedom, which is the dof quoted below.

## Result 1: $\beta_c$ with $\nu$ fixed

With $\nu$ fixed at the 3D Ising value $\nu = 0.629971$:

| quantity | value |
| --- | --- |
| $\beta_c$ | $2.2996 \pm 0.0003\ (\mathrm{stat}) \pm 0.0003\ (\mathrm{sys})$ |
| $\chi^2/\mathrm{dof}$ | $1.19$ on 11 dof |
| linear / quadratic / $L^{-\omega}$ forms | $2.2996$ / $2.2996$ / $2.2993$ |

The systematic is the spread across the three fit forms, $0.0003$. Fixing $\nu$ is what makes
$\beta_c$ a number at all: with $\nu$ free, $\mathrm{corr}(\beta_c, \nu)$ is $0.78$ to $0.88$,
so $\beta_c$ slides along a ridge, and the linear and quadratic forms differ by $0.0017$,
four times the quoted error ($0.00042$ in quadrature), until $\nu$ is fixed. With $\nu$ fixed
the three forms agree to $0.0003$.

The published value is $2.2986(6)$, from a $U_4$ crossing. The difference is $1.5\sigma$ in
quadrature. Section "The two caveats" says exactly how far that agreement reaches.

## Result 2: $\nu$ with $\beta_c$ free

| quantity | value |
| --- | --- |
| $\nu$ | $0.572 \pm 0.065$ |
| $\chi^2/\mathrm{dof}$ | $1.24$ |
| distance from 3D Ising $\nu = 0.629971$ | $0.89\sigma$ |
| distance from first-order $\nu = 1/3$ | $3.7\sigma$ |

This is the recordable universality result, because it does not depend on an observable
definition choice: the transition scales with a correlation-length exponent consistent with
3D Ising and inconsistent with a first-order transition.

## The two caveats that bound what this means

**The comparison to $2.2986(6)$ is between observables, not a confirmation of it.** The
published value comes from a Binder cumulant $U_4$ crossing; the $\beta_c$ here comes from
$\xi_{2\mathrm{nd}}/L$ built on $S(0)/S(k_1)$ with $L_{\mathrm{sub}} = 4$. A $1.5\sigma$
offset between two different observables at the same transition is within expected definition
and window differences, and that is all it is. It is agreement between observables, not a
check of the published number.

**This grid's own $U_4$ has no resolved crossing.** At $\beta = 2.298$ the $U_4$ values are
$0.4435$, $0.4238$ and $0.4250$ for $L = 16, 24$ and $32$. They are non-monotonic in $L$ and
all within $1.3\sigma$ of each other, so there is no $U_4$ crossing in this grid to compare
the published one against. Anyone reading the $1.5\sigma$ agreement as a cross-check should
read this paragraph first.

## What is not recordable, and why

- **The scaling window is not established.** The $L^{-\omega}$ correction with the Ising
  $\omega = 0.830$ does not improve on the linear form at all: $\chi^2/\mathrm{dof}$ $4.08$
  against $3.74$. The standard correction is therefore not what is missing, and the quadratic
  form's $\chi^2/\mathrm{dof}$ of $1.19$ is being earned by being a polynomial in $1/L$
  rather than by the right correction. A scaling window needs a fourth $L$, not a third
  functional form.
- **The linear form alone is rejected** at $\chi^2/\mathrm{dof}$ $3.7$ to $5.9$ depending on
  the form tried, so no $\beta_c$ may be quoted from it.
- **Nothing here is a continuum statement.** $N_t = 4$ is one lattice spacing.

## What would make it a determination

A fourth $L$, so that the scaling window can be tested by dropping the smallest volume rather
than by adding a term to the ansatz, and a $U_4$ computed on the same configurations with
enough resolution to locate a crossing. Until both exist, $\beta_c$ stays a consistency
statement and $\nu$ stays the result.
