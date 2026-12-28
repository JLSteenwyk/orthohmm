# R973. How many errors separate a gain from a loss?

Descriptive sensitivity after selection. R720b decomposes the observed
changes, R919 and R941 omit groups of observations. Those checks do
not say how many additional wrong calls would cost the measured
advantage on the *original* five endpoints. Question for R138 vs the
canonical control R002 only, separately for Seq and Phy. Do not change
any prediction, reference, control, tolerance, holdout or test result.
This is not a relabeling exercise or a model of annotation quality.

## R974. One-for-one errors

Keep the labels, number of predictions, weighting, pair product and
eligible positives fixed. Within a scoring unit replace a newly added
true prediction with an incorrect prediction. Its TP, FP and FN counts
change by (-1, +1, +1). No change to the common calls or to any
removal. Limit the number of replacements in each unit to its measured
added TP. The wrong prediction is **scored**, not a missing label
counted as a negative. This is arithmetic on counts: it ignores the
availability of such a false prediction, and compatibility with
other pairs or with a full partition or tree. A count is not
necessarily attainable by an inference program.

Use R493_deltas, R720a_moves and R668_scores. Check the observed
integer counts and endpoints. For each precision and recall score
separately, compute the minimum number of such replacements to fall
strictly below the control with (i) the most damaging placements
first and (ii) the least damaging placements first. Equality does
not count as a loss. Give the scores immediately before and after
the crossing, or the score after exhausting all replacements if
no crossing exists. Include the effect of one replacement. Keep
the two axes separate: the extremal placements may differ. For
scale give the F1 response at the same placement, not an F1 bound.
Where contributions tie on the target axis, use increasing unit
index. No changes to reporting or statistical significance tests.

Each placement has a fixed decrement before rounding. OrthoBench:
weight by 1/(reference size - 1) and pool. Three Kingdoms and VGNC:
counts pooled with unit weight. SwissTrees: mean over 18 smoothed
unit fractions. TreeFam-A: one smoothed fraction. Keep the original
eight-decimal rounding on each macro rate; never round the individual
fractions first. Find the crossing by reapplying the ordinary score
functions. Verify independently in R975.

## R975. Check both sides

Rebuild the per-unit control and recovery values using independent
counts (R668, R492 and R720a). With rational arithmetic, bound the
total decrement for a fixed count using the capacity and weight of
each unit, rather than the scorer or search logic in R974. Verify
the one-call, last nonlosing and first losing values or exhaustion.
Include tests of exact equality, inconsistent movement counts,
variable weights, ties, small tree units and an unbreakable gain.
Do not use this sensitivity to choose a recovery policy. Local table
analysis only; no new inference or allocation.
