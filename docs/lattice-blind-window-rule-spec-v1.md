LATTICE — BLIND WINDOW RULE FOR THE a*m0 EXTRACTION
spec v1, 2 January 2027

0. WHAT THIS FIXES

Four window choices moved the extracted number by 4 to 6 percent: at beta 2.900, at 3.000, and
twice at 2.600. Each of those was a defensible judgement made after seeing the slice table. That
is the problem, not the individual choices: a referee can replay any of them, and none of them can
be defended as "chosen before I looked".

The fix is not a better rule. It is a rule that is written down, fixed in its parameters, and
applied without looking at the fitted value, with the failure case decided in advance. Section 3
is the part that actually matters, because every one of the four drifts happened when the rule
found nothing and a person rescued the point by hand.

1. DEFINITIONS

Slice table for one beta: t, a*m0_eff(t) = arccosh(C(t-1)/(2 C(t))), and sigma(t) from the
jackknife or bootstrap already in use. Windows are [t_min, t_max] with t_max fixed as
N_t - t_min + 1 unless the correlator's noise says otherwise at a fixed sigma threshold.

Admissible window: one where a single-exponential fit converges, chi2/dof <= CHI_MAX, and the
window length is at least LEN_MIN slices. CHI_MAX and LEN_MIN are set in section 2 and are part
of the rule.

The fitted value for a beta is the central value from the rule-selected window, with the window
spread from section 4 as its systematic. The number that enters the R0(0) fit is the central
value; the systematic goes in the table and into the fit as a per-point error contribution.

2. THE THREE CANDIDATE RULES

All three are blind: none of them looks at the fitted a*m0 when choosing the window. They differ
in what they assume about the physics.

R1  GEOMETRIC.  t_min = ceil(f * N_t) for a single fixed f, t_max = N_t - t_min + 1.
    One parameter, f. Suggested f = 0.25.
    Assumes nothing. Cheapest to defend. Fails when the plateau starts earlier or later than the
    fixed fraction on a given beta, which is likely across a factor of two in lattice spacing.
    This is the rule to quote if the only goal is that nobody can accuse you of choosing.

R2  PLATEAU RUN.  t_min = the smallest t such that for every t' with t <= t' <= t + LEN_MIN - 1,
    |m_eff(t') - m_eff(t)| <= K * sigma(t').  Parameters LEN_MIN and K. Suggested LEN_MIN = 3,
    K = 1.0.
    This is the rule already in use ("no window of length >= 3 passes the blind rule on this
    scan"). It is the physically motivated one: it asks for a plateau in the effective mass,
    which is what a single-exponential fit means. Its weakness is that K * sigma tightens as
    statistics improve, so the same beta can pass at one n and fail at another.

R3  EXCITED-STATE AMPLITUDE.  Fit two exponentials on a fixed wide range [t_lo, t_hi] set by R1's
    fraction. t_min = the smallest t where the second exponential's contribution to C(t) is below
    EPS times the first's. Parameter EPS. Suggested EPS = 1e-3.
    The most physical and the most expensive: it needs a stable two-state fit, which the smallest
    beta may not support.

Recommendation: pre-register R2 with LEN_MIN = 3 and K = 1.0, because it is the rule already in
use and the drift came from the failure branch, not from the rule. Add R1 as the cross-check
column in the table, not as an alternative selection. Do not offer R3 until a two-state fit is
stable at every beta.

3. THE FAILURE BRANCH (PRE-REGISTERED)

If no window passes the rule for a beta, the beta is reported as NO PLATEAU and its a*m0 is not
used in the extraction. It is not rescued by widening the tolerance, shortening LEN_MIN, or
hand-picking a window. It stays in the table with its status and the windows that were tried.

If more than one of the six betas comes back NO PLATEAU, the extraction is not reported until the
statistics at those betas are improved, and the reason goes in the paper as a limitation rather
than as a selection.

This is the clause that stops the drift. Any hand rescue after the fact is a deviation from the
pre-registration and has to be stated as one.

4. THE SYSTEMATIC

For each beta, W = the set of admissible windows under the rule. If |W| >= 2:
    sigma_window = (max over W of a*m0) - (min over W of a*m0), divided by 2.
If |W| = 1, sigma_window = 0 by construction, which is not honest; in that case use the spread
of that beta's m_eff over the selected window as a floor, and say so in the table footnote.

sigma_total(beta) = sqrt( sigma_fit^2 + sigma_window^2 ).

sigma_window enters the R0(0) fit as part of each point's error. It is not added in quadrature to
the fit residual after the fit; it is in the point's error before the fit.

5. TABLE FORMAT

One row per beta, one column per rule, plus the status and the systematic. Exactly these columns:

  beta | N_s^3 | n_conf | rule | t_min | t_max | a*m0 | sigma_fit | sigma_window | a*m0_total | R0 | chi2/dof | dof | status

and a second, narrow table with one row per beta and one column per candidate rule, so the
reader sees at a glance whether the rules agree:

  beta | R1 a*m0 | R2 a*m0 | R3 a*m0 | R2 - R1 | status

The R2 - R1 column is the useful one: it is the size of the choice you are no longer making.

6. PRE-REGISTRATION PROCEDURE

Before any scan is run:
  1. Write the rule and its parameters into a file, lattice-window-rule.txt, in the analysis repo.
  2. Commit it on its own, with the message "pre-register window rule".
  3. Record the commit hash and the date in the paper's methods section, in one sentence.
Then run. The commit is what makes "we chose this in advance" checkable rather than asserted.

7. WHAT TO RUN, IN ORDER

  1. Recompute the slice tables for every beta at the current statistics, unchanged.
  2. Apply R2 with LEN_MIN = 3, K = 1.0 to every beta, including the ones that passed before.
  3. Record which betas come back NO PLATEAU. Do not adjust anything yet.
  4. Fill the table of section 5.
  5. Only then refit R0(0), with sigma_window inside each point's error.
  6. Report the R0(0) from the pre-registered run, and the R0(0) with the NO PLATEAU betas
     dropped, as the two numbers the reader gets to compare.

8. WORKED EXAMPLE: BETA 2.600 FROM THE NUMBERS ALREADY IN HAND

These are the values from the scan already run, not a recomputation:

  beta 2.600, 30^4, n = 20,000, full 20-op a1pp
  slice t = 3:  a*m0 = 0.4896 +/- 0.0096
  slice t = 4:  a*m0 = 0.4737 +/- 0.0157   (the only slice below 0.49)
  separation between the two slices: about 1 sigma
  adopted:      a*m0 = 0.49 +/- 0.02  ->  R0 = 3.70 +/- 0.15, spanning 3.54 to 3.85

Under the rule this point is NO PLATEAU: no window of length >= 3 passes, so section 3 applies
and its a*m0 is not used. That is the honest outcome and it is also the informative one, because
the fit says the same thing:

  R0 at beta 2.600 = 3.867 +/- 0.045   chi2/dof = 1.20 / 4
  R0 at beta 2.600 = 3.70  +/- 0.15    chi2/dof = 0.62 / 4
  beta 2.600 dropped                   chi2/dof = 0.13 / 3, remaining five points on a line

So 2.600 carries nearly all the chi2, and the point that spoils the line is the point whose window
cannot be pinned down. Both routes give R0(0) = 3.90 +/- 0.06, which is 1.9 sigma above 3.781
against 2.4 sigma with 2.600 at 3.867. The extrapolated number is robust to the choice; the
individual point is not. That is the result to report: R0(0) = 3.90 +/- 0.06, with beta 2.600
reported as no-plateau and its window spread carried as the reason.

9. WHAT IS NOT IN THIS SPEC

The scan tables for beta 2.900 and 3.000 are not in hand, so their rows are defined here and not
filled. Run section 7 steps 1 to 4 and the table fills itself. If the 4 to 6 percent drift at
those betas also came from the failure branch, the R2 - R1 column will show it; if it came from
the rule itself, R1 and R2 will disagree by that much and the choice of rule becomes the question
instead.

