# R866. What accuracy is compatible with a disjoint partition?

Post-selection diagnostic only. Previously used QfO development labels.
Do not change inference, labels, ranking or selection. R138 stays locked.
This asks about the output representation in isolation, not whether
sequence evidence is adequate or which tool is better.

## Definitions fixed before counting

Use the same R826/R828 reference files, FASTA ownership, species
restrictions, eligibility tests, smoothing and denominators as R827.
Each SwissTrees family is one unit; TreeFam-A is one pool. For VGNC
use its own two-sided eligibility rule, not all unlabelled pairs.
Never combine the three tasks. Check within-species positives but
keep them in recall denominators. Only cross-species positive edges
can force calls. Within-species or unlabelled pairs can connect genes
in one group without incurring a scored FP.

A disjoint assignment (including singletons) reports every cross-species
pair within a group. Its **reported pairs are not themselves required
to be transitive** because of that species filter. But if a path of
positive pairs is retained, all genes on it must be in a common group.
Any eligible negative between the ends is then forced. The partition
into connected components of all cross-species positives gives the
*minimum* number of errors of this type at maximal attainable recall.
These are contradictions with the representation, not contradictions
with orthology or proof that any reference relationship is wrong.

1. R867: count that minimum and the number of positives in components
   containing at least one such negative. Record the overlap between
   positive and negative eligibility, if present. For each unit save
   the identity of the labels and compact summaries of witnesses.
   Treat a doubly classified edge as its own two-label conflict.
2. For smaller recall, each path of two positive edges closed by a
   negative supplies a constraint: at least one of these three labels
   is misclassified. Accumulate a deterministic packing with integer
   capacities per positive and per negative. Use ratios of positive
   to negative capacity 1:1 and powers of two down to 1:64 and up to
   64:1. Include the length-one conflicts. Each packed count B implies
   a*FN_cross + b*FP >= B for capacities a,b, even when genes occur in
   many conflicts. Use nonnegative integer arithmetic. Save hashes
   and verify by replaying the certificates, not just their totals.
   These packings need not be optimal. Do not add the inequalities
   across different capacity choices as if they were independent.
3. R868: for both controls, both recovery outputs and all eight other
   panels check the R827 counts for the two tree endpoints. Determine
   whether closing just each tool's recovered *true* pair paths per
   unit would imply a scored negative that it avoided, or a missed
   positive. This is a sufficient, not necessary, indication that a
   single disjoint partition could not give those exact decisions.
   Require zero such exceptions for the two OrthoHMM2-Seq arms. Do not
   presume that other methods use disjoint sets. No inequality for
   partitions should be interpreted as an upper bound on native pairs.
4. R869: derive optimistic F1 limits, and recall limits at each frozen
   OrthoHMM2-Seq precision, for a disjoint output. Include the floor
   from species exclusions, and the observed recovery/controls for
   context. Use full precision before scorer rounding. Apply the same
   pseudocounts, rounding and order of averaging as the panel, or
   bound rounding upwards explicitly. For macro scores allow distinct
   partitions by family. Keep a trivial upper bound if the conflict
   count is zero. Report unavoidable losses separately from empirical
   losses. Do not claim the upper bounds are attainable.
5. R870: independently verify the identities, support and capacity
   usage from the original labels and witness records. Use small fully
   enumerated partitions with species exclusions as negative and
   positive tests. Retain only compact tables in git. Keep full
   witnesses and labels private to the research archive.

Use Slurm on the shared host, preserving a 220 GiB floor and allowing
at most 2 GiB of extra disk. No additional scientific inference. The
reference-aware calculations cannot be used as production predictions,
to evaluate new hyperparameters, or as a way to alter a benchmark.
