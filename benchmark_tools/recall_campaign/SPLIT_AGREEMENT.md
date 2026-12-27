# R909. How far can agreement between copy policies go?

Retrospective scope analysis on exposed QfO. Record before R813-R815
results. The R800 and R801 results (without recovery) and all R138
comparisons are known. This is not a new validation panel or a
substitute for a deployable method. No new parameters, selection on
exposed transfers, or use of the reserve seeds. Clock times for
comparisons of calls are not end-to-end times.

## Question and comparison

The large-copy intervention can reconnect homologs but admits
false positives. Do those extra relationships supported by multiple
tree reconciliations, or independently of the recovery step, offer
sufficient evidence to close the gap? The runs are deliberately
dependent, not independent votes. They share primary hits, most
candidate trees and two inferred guides.

Use each of the eight native pair sets (observed, no_medium,
no_large, neither; matched recovery off/on) in R816. Use only
the actual base and full outputs, not synthetic root- or join-only
stages. Do not pool eligible negatives between benchmarks. Check
R816 per-cell digests, label and full-pair counts, SwissTrees unit
counts and zero-change controls. The original R138 QfO result is
the observed full call set. Nothing reported there can be removed.

## R910 joint table

Each pair in the union is assigned an 8-bit support mask:
base then full bits for observed, no_medium, no_large and neither
(low to high). Report unrestricted counts and hashes, and raw
true/false counts per scoring unit (1 VGNC, 18 SwissTrees, 1 pooled
TreeFam-A), retaining reference denominators including ineligible
positives. Every mask must account exactly for its contribution to
each individual cell and to every observed-to-alternative change
within a recovery setting. Verify original versus recovery transitions
too. Unlabelled pairs are not evidence of specificity. No raw
sequences or identifiers in the output.

## R911 attainable scores and in-sample limits

Consider additions absent from R138 but predicted by at least one
of the *other three full* runs. Predeclare six simple diagnostics:
require at least one, two or all three of these, with or without
the additional requirement that at least one supporting run also
reported this pair without recovery. Report marginal precision and
net scores on each QfO endpoint, including the result of adding
nothing. These do not assume that the resulting pairs form a
partition or can be jointly supported by a gene tree.

A finer table partitions all eligible additions into 14 classes:
the nonempty subset of three full runs (seven possibilities) crossed
with binary corroboration by a corresponding base call. For an
*upper limit*, enumerate all 16,384 subsets of these 14 classes.
The same decision applies to all pairs in a class on all endpoints.
An empty class can make decision functions equivalent. Count both
functions and distinct scored profiles. Include non-monotone rules
to avoid understating the limit. Use the original VGNC ratios and
QfO per-unit adjusted ratios, averaging precision and recall separately
and rounding to eight decimals as in the reference scorer before F1.
Keep the actual OrthoBench and Three Kingdoms values fixed, i.e.,
make the optimistic assumption that the intervention is free and
has no effects there. R138 already satisfied both sets of original
guards, so require no loss of precision or F1 relative to R138 at
any endpoint. Report the best empirical mean, smallest mean rank,
and number of distinct profiles reaching each of +0.002 absolute
mean F1, 85%, the best comparator and rank <=3 (and joint 85% and
rank <=3), with and without the guards. Do not export or recommend
an outcome-chosen policy or name a new setting.

Finally allow perfect per-pair discrimination, adding all and
only previously missed positives (a) among those alternative full
calls or (b) in any of the seven other cells, including relationships
lost by turning on recovery. Keep original errors. Treat eligible
references independently if necessary. These are *oracle limits*
on the given calls, not predictions or bounds for other approaches.
Also show how many of the remaining misses fall outside either pool.
R912 independently checks the limits using class totals and a
second enumeration order; keep the compact inputs portable.

No uncertainty interval on optimized maxima. No inference on
replication, label completeness or costs of a real implementation.
Even a point solution would need a fresh protocol, applicable input
rule for every dataset and held-out validation. No software release
or generalization claim follows. This exposure cannot select a change
to R138. Require complete R816 and R817 before R910. Run the reader
with one Slurm core, at most 24 GiB, 90 minutes, at least 220 GiB
free at launch and <1 GiB extra storage. If receipt, count or
classification checks fail, preserve the failure, investigate and
retry in a fresh directory. No partial-grid conclusions. No new
alignment or tree inference, and no primary timing comparison.
