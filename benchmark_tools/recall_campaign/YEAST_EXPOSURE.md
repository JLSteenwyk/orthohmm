# R1012. Is the yeast transfer result driven by repeated proteins?

## Scope

Post-selection sensitivity analysis only. The YGOB results (R158,
R180), the older sequence screen and the earlier comparison by
screen stratum have been seen. Hold the four OrthoHMM2 and two
OrthoFinder 3.1.5 predictions fixed and use the YGOB group score,
including within-species pairs, never native ortholog pairs. No new
method, setting, score for selection, rank or independent validation
set. Do not change the reference panel. Do not consume reserved seeds.
The primary question is whether the sign of the recovery difference
in recall, precision and F1 in each mode survives exclusion of exact
sequence overlap. Also describe differences within a fixed screen
for more distant matches. No causal interpretation.

The archived panel prepared in September used 976,504 QfO proteins.
Its 78 file names match R696, but the later correction changed
`UP000008143_8364.fasta`, yielding 984,137 proteins. All other
development inputs and the 16 YGOB inputs match. The old exact
sequence audit also included taxa not retained in the 16-species
transfer set. Do not quote those historical counts as exposure in
R158. Preserve both screens. No earlier prediction is reclassified.

## R1013. Inventory and diagnostic screen

Use all 12 OrthoBench, 12 Three Kingdoms and 78 corrected QfO
proteomes against the 16 YGOB proteomes (R696). Verify file hashes
and the exact difference above. Count full-string amino-acid matches,
ignoring case and a single terminal translation stop, preserving
internal and ambiguous residues as in audit_ygob_overlap.py.
Identifiers are not evidence of overlap. Count each YGOB gene once
per study and once for the union. Distinguish unscored genes,
reference genes, pillars, target records and distinct sequences.

Apply the same historical screen to R696 only as a homology-overlap
diagnostic, never to infer or modify orthology. Use the exact
September query files, script and DIAMOND 2.1.11 binary; same
order, very-sensitive, E <= 1e-5, identity >= 30%, query and
subject coverage >= 50%, one target and one HSP, no optimization.
Record changes in both directions at query and pillar level. A
matching pillar has one or more qualifying hits. Differences between
screens need not be caused by the changed records alone (different
thread count, database size and heuristic search).

## R1014. Independent verification

Read FASTA records independently, check exact matches by sequence
content rather than digest, and verify hit identities, allowed
target IDs, thresholds and the assignment of reference pillars in
each screen. Check target mapping for all rows, original summary,
current query inventory and exact membership, not just the numbers.
No reference counts or predictions enter the search. Keep the
original hits even if no class changes.

## R1015. Fixed predictions

Report raw pillar sufficient statistics for six arms. Verify R158
and R180 full scores and R827 products. Use two fixed exclusion
diagnostics and two fixed strata, in addition to full:

1. Remove any scored pair with at least one gene identical to a
   development protein. Recompute counts on retained genes. Keep
   singleton pillars; ignore empty ones.
2. Remove all scored pairs touching any pillar containing a match.
   Thus both ends of every retained true or false pair are from
   pillars with no exact matches. These are deletions from scoring,
   not changes to the inference input or training procedure.
3. Screen-positive and screen-negative **pillars** under R1013.
   Use the full original allocation of false positives: a
   cross-pillar error contributes one half to each endpoint, even
   across strata, as in YGOB_OVERLAP_STRATA_PROTOCOL_20260928.md.
   These two strata must reproduce the full totals by addition.
   Never combine subgroup percentages by an unweighted mean.
   Record how many pillars have no positive pairs.

For both modes record all six transitions between control and
recovery: retained TP, retained FP, new TP, new FP, lost TP,
removed FP. Attribute by endpoint as above. Check every per-pillar
total by independent sufficient statistics. Preserve a compact
lossless count record without gene names, sequences or pillar IDs.

## R1016. Analysis and restrictions

Check sums, exposure subsets, score identities, full historical
counts and all transitions. Report every result. Use paired pillar
resampling (20,000 draws, PCG64, seed 61125, matching R158) within
each set; report descriptive 2.5 and 97.5 percentiles of micro-score
changes. Reproduce R158 full intervals first. Contrast recovery
against same-mode control and same-mode OrthoFinder, with no
selection by score. No hypothesis testing. Distinguish marginal
precision in added calls from precision of all calls. A missing
denominator is uninformative, never superiority. No claim of family
independence: exact identity is narrow, a negative similarity screen
need not mean an absence of homologs, and reference pillars are
not necessarily independent. Do not infer resolved orthology from
co-membership.

Use separate Slurm tasks. R1013: two physical CPU cores, 48 GiB,
five hours. R1014 through R1016: one CPU and <=16 GiB each, one hour.
Allow 5 GiB additional storage including database and private derived
files. Require at least 210 GiB free for the screen and 200 GiB for
readbacks. Retain the monitoring record, raw data and derived
products outside Git. No use for matched timing claims.
