# QfO: group and pair products (R882–R885)

Post-lock diagnostics only. R882 and R883 read the canonical control,
the R138 candidate and OrthoFinder 3.1.5. Diagnostic products do not
replace the five registered scores, ranks, simulations or transfer
tests. No label enters prediction.

## Single-tool readback

Use the same corrected QfO input and reference mapping as R827. For
each tool or arm define three binary indicators on cross-species
pairs. Their sum after weighting by 1, 2 and 4 is a path mask:

1. Seq (1): both proteins in the same group at the benchmarked
   sequence-only endpoint. For OrthoFinder, use the MCL checkpoint
   from the full run, not a separate timing run.
2. Group (2): both proteins in the same final *reported* group in the
   full run. For OrthoHMM2, read orthohmm_orthogroups.txt. For
   OrthoFinder, read Orthogroups/Orthogroups.txt, not the checkpoint
   or the distinct root HOG table. Use all cross-species pairs as a
   hypothetical output for this diagnostic only.
3. Native (4): an actual Phy ortholog call. Do not require membership
   first. Check whether calls cross group boundaries from the files.

Only native pairs are used in the main QfO Phy scores. R882 stores
counts of all seven nonempty paths, with the original positive
denominators including ineligible pairs. VGNC errors are only eligible
negatives, not all unlisted pairs. R883 derives the scores and two
ordered contrasts, Seq to Group and Group to Native. The contrasts
sum to the total but are neither independent nor causal effects of
separate algorithmic stages. For SwissTrees, resample the same 18
trees for both members of each contrast, 100,000 times, percentiles
2.5 and 97.5, seed 8830027. Recompute smoothed mean axes before F1.
Provide no independent-family interval on pooled TreeFam-A or VGNC.

## Matched decisions

Define R884 and R885 after examining R883. Compare each positive label
across all three arms with one joint path table. Retain an explicit
within-species flag and the all-zero paths. Include every scored
negative prediction of any arm or product in a separate table, not
the unobserved-negative universe. For every unit check the marginals
against all seven R882 masks and the positive totals against R828.
Do not infer the identity of missed positives from marginal differences.

For each direction of the recovery Phy versus OrthoFinder-Phy
comparison, identify the calls unique to that method that are
(a) outside the final reported groups of the other method or
(b) inside those groups but absent from its native pairs. Report
positive and negative counts separately. For positives, report
recall-point contributions and paired tree intervals on SwissTrees,
using R883 weights and draws. The difference of unrounded recall
contributions should agree with the reported difference up to the
scorer rounding of the two axes. Separate how recovery changes
these categories from how recovery compares with OrthoFinder.
Compare all three pairs of arms; do not turn intersections into
an inference procedure or use the information for model selection.
