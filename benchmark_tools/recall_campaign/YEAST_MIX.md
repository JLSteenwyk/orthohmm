# R1026. Which calls account for the yeast precision change?

Post hoc arithmetic on the fixed YGOB predictions. No new score,
sampling exercise, model, promotion, training set or held-out data.
R1013..16 have been examined. In particular, the screen and exact
identity do not nest: 14 exact gene matches are screen-negative, and
one of the ten matching pillars has no screen hit. The Phy precision
change in the negative stratum is positive and in the positive
stratum slightly negative. Pooled precision fell by more than in
either stratum. The half allocation of errors (445.5 new FP to the
negative stratum) does not give a count of distinct erroneous calls
touching a negative pillar. Test both issues, in both modes, without
changing the interpretation of the main scoring endpoints.

## R1027. Whole pairs and endpoint types

Use the frozen R1014 overlap sets and R1015 membership inputs. Use
group co-membership including within-species pairs. Ignore unscored
genes. Analyze the full scored universe and the same explicit
whole-pillar exclusion as R1015. Keep only pairs with both genes
retained. Categorize each endpoint by whether its reference pillar
has a positive screen and whether that pillar is a singleton. A
singleton cannot supply a true within-pillar pair. Do not call
every negative pillar novel or every singleton a loss.

Count pairs in the control only (removed), both (retained) and
recovery only (added). Preserve both TP and FP for the ten
unordered combinations of the four classes in each scope and
mode, including zeros. Count each distinct pair once even when
both endpoints have the same property. Verify the intersection
in both directions. Output compact counts without identifiers.
A separate Slurm job, one CPU, 12 GiB, up to an hour, 200 GiB
free; projected additional storage below 1 MiB.

## R1028. Endpoint reconciliation and pooled precision

Independently reconstruct TP and twice FP per class from the
anonymous R1015 pillar records, including their common refinement.
Reconcile both endpoints of every error class and all TP totals
for each transition. Require the original full and restricted
scores and transitions, including the half allocations in the two
full-screen strata. Count how many distinct FP span the two
screen categories, touch either side or involve singletons.
Do not assume the sets of such errors are disjoint.

For each study scope, let w be a stratum's share of all scored
predictions (including its original FP allocations), and p the
precision of those predictions. Calculate the difference in
pooled precision using the two screen strata:

    sum(w1*p1 - w0*p0)
      = sum((w1+w0)/2 * (p1-p0)) + sum((p1+p0)/2 * (w1-w0))

Here 0 is control and 1 is recovery. The first term holds the
shares at their midpoint; the second holds stratum precision at its
midpoint. Require exact rational equality, compare both terms and
their sum to the recorded rates where applicable, reject undefined
denominators. This symmetric product identity is descriptive, not
a causal attribution, confidence interval or alternative benchmark.
The strata differ in family size, coverage and number of positive
pairs. No inference or score definition changes, no re-selection.
Report all terms, including those unfavorable or contrary to
expectation. Reproduce from the compact export alone.
