# R1003. Which point comparisons depend on the choice of families?

R493 provides paired changes and marginal intervals. R695 uses
matched sets of families to vary the aggregate and rank. R942 varies
at most two units per endpoint. None of those summaries determines
how often gains in mean F1 and rank coincide with preserving every
precision and F1 point estimate under R695 family resampling.
Re-use exactly that panel. This is a retrospective assessment of a
selected method, not a new significance test, hypothesis choice,
claim of noninferiority or estimate for an unseen organism.

## R1004. Matched comparisons

Use R695's 20,000 draws (SeedSequence 61126, spawned in its order),
the same families across all methods, both modes and both panels.
Retain the original family sizes, smoothing, weights and scorer
precision. SwissTrees averages two smoothed rates and reports each
rate to eight decimal places before computing F1. Keep VGNC and
TreeFam-A fixed. They have no family intervals here. Keep the two
ten-configuration rankings separate, substituting BOTH OrthoHMM2
configurations, not a twelve-entry ranking. Compare canonical
control with recovery, never the manuscript's historical order.
Hold inference fixed and do not resample individual pairs.

Count strict decreases, equalities and strict improvements in
precision, recall and F1 per endpoint. Record the 2.5th, 50th and
97.5th percentiles where resampled. In each draw require the
following for each mode separately, then for both at once:

- nondecreasing precision AND F1 on every one of the five endpoints;
- Three Kingdoms precision of one;
- recall higher by at least 0.02 on at least two endpoints,
  including at least one of OrthoBench, VGNC and SwissTrees;
- strictly higher mean F1 and strictly lower mean rank.

Also count the stricter descriptive case which requires no recall
decrease on any of the five benchmarks, and retain the joint patterns
of each endpoint's losses. This is only the family-resampled part
of the R000 point comparison, not the independent evidence, cost,
historical cross-check or release criteria. Do not change criteria
if a result is sensitive. Include ties as specified in each rule.

## R1005. Checks

Confirm the original point scores and R695 aggregate and rank
contrast summaries first. Rebuild the family sample arrays from
the seed and raw table indexes independently. Recalculate all
per-endpoint signs and the combined flags using independent rate,
midrank and reduction code. Check exact draw classification for
every draw. Investigate any discrepancies in floating point
ordering; do not select a tolerance after observing losses.
Preserve both directions of the contrast and all assignments,
including ties, via counts and reproducible draw hashes. Treat
these frequencies as conditional, NOT probabilities of replicating
a result or confidence limits corrected for selection. These are
compact-table calculations on one CPU; no new scientific jobs or
re-use of validation outcomes for selection.
