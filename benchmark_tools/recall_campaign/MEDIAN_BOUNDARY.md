# R963. When several proteins tie for the third representative

Post-selection mechanism test. R780..784 and R888 revealed changes
on gene renaming even with identical primary hits. R896 is in progress.
Previously R062 and R086 used all remaining genes with earlier
proposals. The effect of expanding only an ambiguous median-length
boundary in the final method is not given by those comparisons.
No changes to R138, the holdouts, deployment checks, timing panels
or defaults. No use of simulation truth to select a labeling rule.

## R964. Is the extra search local?

Use R138's final sequence partition before family recovery on all
three real input sets. Only families of two or more genes missing
at least one input species are eligible. Keep the upper median
length and rank by absolute distance to it. Denote by b the third
distance (or last distance if fewer exist). Describe each family
by the counts strictly inside b, tied at b, chosen at b, species
missing and total members. A family is ambiguous if not everyone
at b fits. Compare these fixed rules:

- **original**: current first three, breaking ties by identifier.
- **inclusive** (primary): take everyone up to and including b.
- **interior**: in ambiguous families only, drop the boundary.
  It is possible for no query to remain. This is a negative control.
- **opposite**: keep the limit of three but reverse identifier order
  on ties. This is a perturbation, not a preferred label.
- **all**: use every gene of each eligible family. No singletons.

Both inclusive and interior have label-independent query *sets*
conditional on the same inferred families and lengths. Neither
can guarantee invariance of the rest of the pipeline. Verify every
set by an independent per-family implementation, including the
current code. Measure genes, families, uncovered taxon requests
(one possible hit per request), lengths, largest affected families
and representation of species. Reconcile the two existing searches
(R053 and R061) against this design; the latter's singletons are
never eligible. Compare exact hit sets and scores, not just counts.
Do not use reference labels to create or select requests.

## R965. Check the extra evidence against the actual search

For each input run the frozen secondary search on **only** the
additional inclusive requests, using its original indexing, penalties,
significance, matrix and taxon masks. Check every accepted hit already
present in the primary search for score equality. Require every other
directed hit and normalized score to match R061 restricted to these
queries, with no duplicated direction or hit in an occupied species.
Count nominated and accepted hits separately, including rediscoveries.
Verify inputs, search digests, queries and attribution. Record costs
but do not extrapolate this to full CLI time. No change to R053 or
R061. Do not score endpoints on inconsistent evidence.

## R966. Project the resulting calls

Use exactly the R530 upstream evidence, conditional roots, recovery
and Seq core separation. Only the extra HMM hits admitted by each
query set change. R053 and R061 contain *novel*, not all, hits.
No removal of primary hits. Preserve hit order within species for
each query and check repeated keys. Verify original against R135
and R530 on membership, native calls and scored counts. Keep all
five rules, both modes, all endpoints including unfavorable changes.
Check changes in raw membership and all native calls, outcome for
each eligible positive and negative and count contributions per
scoring unit before aggregation. Record estimates of fragmentation
and group mixing where applicable. A narrower search can indirectly
increase calls, so compare additions and losses separately.

## R967. Interpretation

Compare each outcome against R138, the canonical and historical
baseline and the fixed comparison panel. Require the original
R169 point criteria including no loss of precision or F1 *on any
endpoint* and at least +0.002 five-score mean F1 over R138. Only
inclusive is the primary hypothesis. Keep scores, ties, marginal
precision, recall, F1, ranks and cost evidence separate. Use 20,000
paired draws of reference units on OrthoBench, SwissTrees and
Three Kingdoms (seed 61967, fresh stream per endpoint); no invented
families on VGNC or pooled TreeFam-A. No hypothesis tests or promotion.
Even a favorable result would need a fresh protocol, independent
data, extra computation and a study of other order effects.

One physical Slurm CPU per input for R964/R966, 16 GiB, 90 min;
R965 up to four CPUs, 16 GiB, 2 h. Maintain 200 GiB free; expect
<1 GiB extra. R967 consumes compact tables only. Keep failures.
Do not edit R895..897 files, public code or completed freezes.
