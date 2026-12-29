# D+U probability error before assignment

A diagnostic, not a selector. All comparisons use the same R138
calls, HMM inputs and interspecies pairs in each mode. The outcome
is common founder for Seq and speciation for Phy, not membership
precision or the final call set. The Brier score is mean squared
error relative to a binary label; smaller is better. Average within
a view, within an independent history, then across histories. Do
not weight by the number of pairs or pool modes.

| Panel | Mode | D-only | Mixed | Mixed + profile |
|---|---|---:|---:|---:|
| D | Seq | .02283 | .02747 | .02738 |
| U | Seq | .11097 | .05276 | .04560 |
| D | Phy | .01960 | .02114 | .02125 |
| U | Phy | .04092 | .01869 | .01714 |

D-only uses original out-of-fold D scores or a model fitted on
all eight D histories for the U transfer. Mixed fits on six
D and six U histories, evaluating only the other two of each.
These comparison arms differ both in composition and training
set size. The two mixed versions have identical training folds.
On U, adding J021 profiles to the mixed model reduces Brier score
by .00715 (95% paired interval .00549 to .00897) for Seq and
.00155 (.00049 to .00278) for Phy. On D the corresponding intervals
include zero. The two mixed approaches improve transfer to U at
some cost to performance on D. U is part of development. These
intervals describe paired histories with fitted models fixed;
they do not correct for selection or training set uncertainty.

The signed bias is prediction minus outcome. The per-history mean
fraction differs from the pooled fraction positive/n. In the
accompanying table d_brier_mixed compares mixed with D-only;
d_brier_profile compares profile with mixed. Negative favors the
newer strategy. All, called and uncalled are overlapping summaries;
the latter two condition on the initial R138 call. _better counts
histories with strictly smaller Brier score. Reproduce with
mixed_calibration.py J024-calibration after J022.
