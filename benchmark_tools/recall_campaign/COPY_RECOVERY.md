# R811. Do the QfO copy splits and recovery affect the same calls?

Post-selection mechanism study on **exposed** QfO data. This follows
R791 and R796. Three shared-48 histories, R789b eligibility, R795
demand, the observed control and the selected recovery results are
known. The altered QfO downstream trials are not yet known. This is
not another validation set, a candidate search or a plan to change
R138. Do not optimize here or use the remaining reserve seeds.

## Matched contrasts

Hold the primary graph fixed. Evaluate all four R796 interventions
(observed, no_medium, no_large, neither) at both recovery settings.
The disabled-copy settings apply only to research input partitions;
these are not application flags. R661, R797, R798 and R799 supply the
no-recovery cells. For recovery, use R138 (967f2b39) for all four.
Do not apply old joins to a new partition or reuse old secondary hits.
The original pre-refinement labels, raw sequences, gene IDs, primary
hits and search settings must match. Use the verified R789 refined
partition to reselect representatives for each cell, redo the second
HMM search, recompute evidence and reapply the recovery operator to
the corresponding reconciled roots. Preserve satellite constraints.
Rebuild species inference, rooting, reconciliation, assignment and
final outputs. Reuse only verified unrooted gene trees for the *same*
families and method from the matched cell. Require identical raw tree
inventory, markers, guide, and within-tree pair decisions between
settings. No new sequence alignments for these gene trees. Marker
alignments are still required. The original R139 memberships, recovery
evidence and pair outputs are positive controls.

Score all complete arms locally on VGNC, SwissTrees and TreeFam-A
with the existing evaluation definitions. Require agreement with the
previous R668 control and recovery and with R800 readbacks where
applicable. The official R802-805 submissions concern only the
no-recovery factorial; do not present these extensions as additional
official submissions. Census unlabelled calls separately from scored
positive and negative labels. For each copy setting verify that
native pairs are retained, report recovery yield and precision of
additions, and show which original recovery additions are already
assigned by the matching no-recovery inference. Compare the
four-cell contrasts in COPY_QFO.md within each setting; report the
interaction with recovery (difference in contrasts, enabled minus
disabled). Report precision, recall and F1 separately. Use the same
18 SwissTrees units and weight their smoothed precision and recall
before taking the harmonic mean. Resample jointly by tree (20,000
draws, seed 61811). Do not construct intervals from single pooled
TreeFam-A, or bootstrap individual pairs as independent genes.

## Conditions

Use a separate Slurm chain, 4 physical cores, 32 GiB and at most
three hours per inference. No concurrent recovery interventions.
First check the positive control. Run readback only on complete
matched cells. If a cell or receipt fails, archive it, diagnose and
retry transient or research plumbing failures with unchanged
scientific settings in a new directory. If incomplete, omit
contrasts requiring the absent observations. Stop the extension if
the positive control cannot be verified. Record all failures. No
relaxation of equality checks. Only a complete R796 and R811 grid
supports three-way interactions.

At 13:20 UTC 301 GiB free. R661 occupies 1.9 GiB. Budget 20 GiB for
additional results including large cases, with a 220 GiB floor.
Recheck disk before each launch. All computational costs include
checkpoint reuse, so none enter the end-to-end timing panels. A
guide swap, if needed, would be a separate analysis. These contrasts
include all guide changes induced by the copy interventions.
