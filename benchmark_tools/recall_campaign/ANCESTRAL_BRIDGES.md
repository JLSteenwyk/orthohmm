# R921. Joining intact groups across speciation nodes on a single guide

Post-selection, label-blind proposal on development data only. R138
is frozen, including the claims based on independent tests. This
is neither a new validation nor part of R811 / R913 selection. R800
and the synthetic large-split contrast are known. R822/R823 total
pair counts, but not their changed-guide accuracy or R814 outputs,
were known when defining this experiment. No parameters or selection
from R814, R824, R910, R914 or the broad stress panel. Never open the
R169 reserve here.

## Hypothesis

Deferring a large-copy split can expose real co-orthologs but also
calls between old paralogs. Test a more local change: retain every
group and pair already delivered by Phy with recovery. Borrow only
complete speciation events from the broader tree, **on the existing
guide**. Require directed HMM evidence for each old group involved.
Thus an alternative tree need not reproduce every unrelated decision.
No switch to another species tree. No alternative search engine.

Differences from prior work: R286 examines a single nested graft;
R553 considered a different partition into global contexts; R591
added partial contacts subject to graph compatibility. R913 replaces
complete blocks under two inferred guides. Here the objects are
sibling clades in one specific larger tree, restricted to entire
output groups, without substituting the donor's internal decisions.

## Fixed design

Use only the production large-copy branch (inactive below its existing
dataset threshold, including OrthoBench and Three Kingdoms). Else
return the exact old output. A is R138. B starts from the same primary
HMM graph with **only** the large-copy split disabled, normal candidate
expansion, alignment and tree inference, the guide from A, ordinary
reconciliation and detachment, **no recovery**. Use only changed B
candidate leaf sets. Hold unchanged trees out even if rerooting alone
would change calls. Verify archived A (R812 = R139) and B (R822) before
use. Do not switch to the inferred B guide or use any predictions from
the input references while constructing or ranking events.

1. Within each changed B candidate and B final group retain only genes
   in A final groups lying wholly inside that intersection. Each A group
   is therefore used in at most one projected tree. Keep its original
   internal decisions even if B disagrees. All excluded genes stay in A.
2. Restrict each internal B event to the retained leaves in that group.
   Require exactly two nonempty daughters, each composed exclusively
   of whole A groups. An A group divided across daughters or extending
   above the node invalidates the event. Require disjoint daughter
   species, every cross-pair in delivered B and no prior A cross-pair.
   No arbitrary resolution of multifurcations. No reclassification
   of events after pruning. For a qualifying event join the participating
   groups and add *every* cross-daughter pair. Do not infer within-
   daughter pairs from co-membership. Nested events are allowed; every
   new pair has exactly one least common ancestor in the donor.
3. Primary rule: require B's high-confidence speciation, no mapping
   conflict, and at least one significant **primary** HMM hit leaving
   and one entering every participating A group across the event.
   Endpoints need not be the same gene: in-paralogs can differ in
   rate. This is block-level reciprocity, not a best-hit requirement.
   The unmodified A primary search, not the asymmetric secondary
   proposals or any benchmark evidence, supplies the hits.
4. Diagnostic nested controls only: require reciprocity at each
   protein (stricter); require any incident hit for each group,
   any cross-event hit, or no HMM filter (weaker); also relax high
   confidence to include original uncertain, non-overlap events
   without an HMM filter. Lock all decisions together. No promotion
   from a control or interpolation between them.

A valid event merges old groups by connecting the two daughter sets.
A rejected child does not invalidate a complete retained parent: no
new calls occur inside that child. The support tree and A need not
resolve internal relationships the same way. This is a derivation of
pair calls and a coarser membership, **not** a new reconciled tree.
Neither group membership nor missing calls are treated as truth.

## Measurement and decision

- R922: one CPU, up to 24 GiB, 2 h, 200 GiB floor, <0.5 GiB additional
  files. Hash both input products and events. Validate the full label-
  blind output before scoring; confirm all prior relationships survive
  and every new one is present in the supporting tree. Keep counts of
  tested and accepted events, groups and coverage, product identities,
  TP/FP and unscored additions, marginal precision, original P/R/F1,
  losses, FNR and eligible FPR. Archive integer unit counts. Record
  analysis cost separately from original timing; overlapping products
  are not an end-to-end comparison.
- R923: reconstruct scores, examine each regression, apply R000 and
  R169 including unrounded P and F1 relative to both baselines and
  R138 at **every** endpoint and at least +0.002 mean F1 relative
  to R138. Compare ranks and frontiers. For SwissTrees use 20,000
  paired draws of 18 families (seed 61921); not pairs or pooled
  VGNC/TreeFam-A. For each rule also give its optimistic ceiling from
  adding just its true contributions, no errors; this need not be
  tree-consistent. Check A's exact full-panel metrics and native QfO
  count totals. R924: independent calculation of the bounds, signs,
  best-case gain and minimum additional positive counts for the
  precision constraint. Preserve negative outcomes.
- Discard as a proposed change if the primary rule fails. If it
  survives, require cost analysis, validation on genuinely unexamined
  broad inputs, a feasible single-guide implementation and fresh CLI
  equivalence before any promotion. Do not select or revise thresholds
  from exposed stress data. A numerical improvement confined to QfO
  would not demonstrate generalization.
