# R1032. How much does the definition of a match matter?

Post-selection sensitivity analysis. The reported OrthoBench result
in R493 is a weighted *pair* score on 12 proteomes. The OrthoFinder
paper (Emms et al. 2026, [article](https://doi.org/10.1038/s41592-026-03126-6),
[correction to Figure 2](https://doi.org/10.1038/s41592-026-03238-z))
uses a series of other measures. Its workbook lists 15 species,
including three absent here. The published DB, Align_ST and Linear
runs are not the local Seq and Phy configurations. DB estimates gene
trees. Align_ST uses a supplied species tree. The publication also
uses a different QfO release. Do not pool any of those results with
the local runs or present the local ranking as a reproduction of
their Figure 2. No new inference, no tuned threshold, no change to
the selection rules, main metrics, method rankings or confirmation
data. R827 counts, the published scores and the 385 multiply assigned
proteins in the local Broccoli output are already known.

## Questions

1. Do the local gains persist if the units are genes assigned to
   the same groups, rather than pairs? What explains a difference
   in recall? Report the contributions from self matches and the
   treatment of missing genes. Fragmentation can change without
   eliminating a split altogether.
2. Could simply omitting singleton records from a partition affect
   these measurements without changing a single predicted pair?
3. As a separate check, how well do gene-based calculations on
   the three published OrthoFinder3 sheets agree with the rounded
   summaries in Supplementary Table 1.1? Do not mix prediction
   sources, infer comparability from similar scores or choose a
   convention by its agreement with the paper.

## R1033. Readback

Use the 70 disjoint high-confidence reference sets and all twelve
local files from R827 (ten entries and two controls). Require the
registered proteomes, predictions, labels, overlap counts, group
counts and family count digests. Check the accession mapping used
for OrthoFinder. Preserve the uncertainty mask specific to each
reference family, not a global subtraction. Do not choose one
assignment for a multiply assigned gene. A method that reports
overlapping groups remains in the main pair benchmark, but does
not qualify for a partition analysis. Record each exclusion.
For eligible partitions record only anonymous cell counts and
input bindings. Also count the native singletons. No supplement
contains protein names from the workbook.

Separately read the three OF3 sheets in Supplementary Data 1
(SHA-256 0493e077312cb333aa1de13646a9792128fbe40f7d0c70a448e058d1ea5e20c2)
and the seven named measures, not ranks, from Supplementary
Table 1.1 in the original Supplementary Information (SHA-256
be9fe29b88cd237554769cd3f6c6e4fb029215359dddf75b5f150c78abaa47f5).
Sources: publisher's supplementary files at the article above.
Check the twelve shared species against their proteomes and report
other species separately. Do not infer that the remaining proteins
or the inputs to inference must be identical. Check for duplicates,
ambiguous IDs and spreadsheet cell truncation. If a sheet cannot
be interpreted, retain its inventory and withhold its contrasts.
Do not redistribute the workbook, PDF or full article table.

## R1034. Metrics on the anonymous counts

Use Supplementary Information section 1 as a guide. These are local,
explicit interpretations, not the authors' code. For reference i
of size n, let a be the count in a predicted group of eligible size
b, m the sum of a over such groups, t the sum of a squared and N the
total number of reference genes.

- Missing references: percent with m=0. Missing genes: 100 times
  sum(n-m)/N. RefOG fusion: percent of references sharing at least
  one predicted group with another reference. RefOG fission:
  percent with more than one intersecting prediction. Do not
  count a missing gene as a separate predicted group.
- Within each family, use sum(a*a/b)/m for gene precision and
  t/(m*n) for gene recall. Both are zero if m=0. Weight these
  and normalized Shannon entropy by n/N. Entropy uses group
  probabilities a/n plus one missing class (n-m)/n and divisor
  log(n). Do not convert a completely missing family into
  apparent success because its entropy is zero.
- Compare with pair recall (t-m)/(n*(n-1)) in the same family.
  Bridge the two definitions with t/(n*n). The increase to the
  bridge includes the self comparisons. The remaining difference
  arises from averaging over assigned genes instead of all genes.
  Both changes are nonnegative. Require exact rational equality
  before rounding. Recompute the R827 weighted pair precision, recall
  and F1 using TP=(t-m)/2, FP=sum(a*(b-a)) and weight 1/(n-1).
- Local summaries: use every reported group and again omit all
  records of native size one, including unlabeled singletons. Do
  not turn missing genes into singletons. Check identical pair
  counts in both readings. The original reference masks apply to
  b. For the article sheets keep all records as supplied. Record
  all four combinations of including or excluding the three
  extra species in b, and using or omitting the reference-specific
  masks in b. None is a new inference run. No main ranking based
  on the overlap measures. Do not attempt to infer the authors'
  F1 or tie rules from the rounded columns.

## R1035. Independent checks

Verify the changes from the compact data using a separate calculation
per gene and per pair. Check both representations against R827 and
the two source inventories. Report differences relative to control
and full OrthoFinder on local data, not across sources. For the three
published sheets compare each of seven measurements to the printed
precision (0.001 in published units, allowing one half of the last
place). Quantify disagreement and flag unresolved differences;
never use agreement as a condition for retaining an eligible method.
No claims about statistical significance or generality. These
calculations do not measure uncertainty about the published methods.

R1033 uses one physical core and 8 GiB via Slurm, with a one-hour
limit, at least 200 GiB available before launch and under 15 MiB of
added storage. Only small derived tables and readers enter git.
R1034 and R1035 use a single process on compact records. Do not run
additional inference or delay matched comparisons.
