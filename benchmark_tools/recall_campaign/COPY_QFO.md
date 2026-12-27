# R796. Full QfO native follow-through of two refinement decisions

A post hoc **component diagnosis on development data**, not model
selection or a new confirmation test. The R789b eligibility results,
the R795 resource audit, a subset of stress simulations and the
actual control, opt-in and OrthoFinder-Phy calls were already known.
No new parameter setting is a candidate for promotion. Does the
difference in co-membership after refinement persist through gene tree
estimation and reconciliation? What else changes?

## Factorial interventions

Keep the e5c44d89 canonical control (no recovery), identical primary
search, graph, upstream groups, satellite expansion rules, aligner,
tree builder, rooting, species tree inference, event policy and
output definitions. R789 supplied four partitions of all 984,137
proteins on this graph. Use all, with no reference or size selection:

1. Both copy splits enabled. Use the already verified R661 control
   which reproduced the expanded native product exactly.
2. Medium split disabled (R797, no_medium).
3. Large split disabled (R798, no_large).
4. Both disabled (R799, neither).

Require R795 identities for every input, constraint, model, cache
key and eligible gene set. Reuse only matching unrooted trees:
first the frozen expanded run, then R660, then R797/R798 for R799.
Compute fresh MAFFT and FastTree output for the rest. Recompute
markers, species tree, rooting, reconciliation and all native calls
for each intervention. No clipped tree sizes or skipped families.
Check guides against each other, not against unknown species truth.
R795 projects that the medium intervention retains the marker panel;
the large intervention changes it. These are **total downstream
effects**, not isolated changes to the gene trees. If viable, a
separate fixed-guide check can distinguish guide and family effects.

## Outcomes

Score only complete native outputs using the existing VGNC, SwissTrees
and TreeFam-A routines and accession mapping. Verify original control
readback against R668. Account for every pair added and lost relative
to the intact control. Distinguish true and labelled false pairs and
their eligibility in both candidate populations. Validate totals
against R789b. Keep smoothed family metrics separate from raw
counts. Do not impute precision among unannotated pairs or give
family intervals for a pooled reference. Compare descriptively
to the existing intact R138 and OrthoFinder-Phy results; neither is
a cell in the e5c factorial study. No estimate of recovery under
changed eligibility follows from reusing these calls.

For each metric report the mean of the two matched effects of
disabling each split (holding the other first on, then off) and
the interaction (both disabled minus the single interventions
plus intact). Check additivity of the two order-averaged effects
to the observed change. Reproduce all original denominators.
Prefer exact paired SwissTrees resampling units and report the
sample size; small effects in this study are not validation.

## Resource and failure rules

One active ablation job at a time, local Slurm, at most 12 physical
cores, 48 GiB per job; cap the three initial attempts at 3, 10 and
3 hours, respectively. Before the first launch 307 GiB were free.
Reserve 220 GiB before each launch. Expect under 20 GiB total new
output (about 100 million residues for new alignments plus tree,
marker and pair files); monitor. Do not interrupt unrelated work.
Do not extrapolate partial timings. Preserve each failure. Retry
research launcher or transcription errors in fresh paths. If the
full large comparison exceeds the processing budget, report the
failure as such and omit the interaction. Never substitute results
from the completed subset of trees. For a partial factorial, only
the individual completed contrasts against intact are available.
All measurements include cache reuse and are not timings for the
manuscript. Keep this study separate from R702/R791 and R138.
