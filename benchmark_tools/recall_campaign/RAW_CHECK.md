# R826. Direct, independent checks from reference files

Recalculate the 60 scored outcomes from the 12 evaluated arms
(two control, two recovery and eight comparator configurations)
on the five shared benchmarks. Add four pillar scores for YGOB.
All results are already known. This is analytical reproduction
and portability work, not new inference, held-out confirmation,
parameter selection or a replacement of official QfO scoring.

Use only research copies of the source predictions, R696 input
proteomes and the input references in R826_sources. In particular,
do not take QfO positives from the raw output of a pre-existing
QfO scorer. Read protein mappings, ordered VGNC annotations and
the original S and D relation tables in the frozen QfO 2020
ReconciledTrees files directly. Check the full label inventory
separately against archived native records. Preserve within-taxon
positives in denominators. Only score cross-taxon calls in QfO.
Use the official accession mapping to index the input proteins,
including aliases; require a bijection on this input panel.

Keep the scoring reader portable. No imports of OrthoHMM, the
campaign's existing scoring functions, the reference loader or
any project data by absolute path. Use the standard library,
NumPy and the portable input/receipt reader. Verify input and
prediction digests. For each group method, count pair sets from
individual groups with no transitive closure, preserving overlap
and accounting for unassigned proteins. Score OrthoHMM2 QfO Phy
from the native pair table and Seq from co-memberships. Score
other QfO methods from their matched two-column filtered pair
inputs. Do not replace OrthoBench membership scores with native
pairs. Apply the original low-certainty masks, family penalties
and weighting. Three Kingdoms and YGOB use labelled proteins only.
Do not score unlabelled pairs as negative.

Reconcile the native TP, FP and FN counts exactly. Check every
OrthoBench, SwissTrees and Three Kingdoms family datum against
R668 and R694b, by assigned family index, before verifying
precision, recall and F1 (absolute tolerance 1e-12 vs R668/R158,
1e-11 vs the historical reported comparator rows, as in R668).
Retain QfO reporting precision (eight places for the smoothed
axes before harmonic averaging). Test label identity as well as
counts. No change to scoring conventions or acceptance rules to
make a check pass. Preserve failures and distinguish reference,
parser, rounding and prediction differences. Include tests with
overlap, exclusions, unscored proteins, duplicate labels, shared
taxa, duplicate predictions and malformed relations.

Use isolated Slurm jobs, with one CPU per cohort, up to 24 GiB
per job and a 220 GiB free-space floor. The 294 GiB free at
registration is adequate for these read-only probes: no copying
predictions, no more than 1 GiB for new results. Do not export
sequences, raw labels, raw predictions or local archive paths.
Receipts, checksums, scripts, commands and aggregate results only.
