# R925. Can one guide and one recovery search suffice?

Prospective test on exposed development panels, **not** confirmation.
R915 synthetic scores, R800/R805 control scores, altered guide pair
totals and R795 sizes were known. R914 and R922 have not been run.
Do not select a variant or a cutoff from those results. No use of
R169 reserve data. R913 and R921 retain their independent protocols.

## Hypothesis and inputs

Running two complete Phy pipelines is expensive and can mix guides.
Consider one defined alternative. A = unchanged Phy with recovery.
Build the alternative candidate partition by deferring only the
large-copy split, from the very same HMM graph. Donor B = reconcile
its candidates with **A's inferred species tree** and normal
detachment, without a second recovery pass or guide estimation. For
QfO these are R812 and R822. For the 16 exposed 50/51-taxon inputs use
R704 recovery and R792 no_large control after verifying identical
guides, candidate hashes, outputs and R793 linkages. These rules
are applied to all eligible inputs; stop if identities differ. No
donor action where the standard large-copy operator cannot apply.

## One rule and two ways to calculate it

1. Form components through A candidates, A final groups and B
   candidates. B final groups cannot cross B candidate boundaries;
   require this. Restrict changes to components containing **at least
   one different candidate leaf set**. Test all included groups,
   pairs and singletons, not just labelled pairs.
2. Within such a component accept B exactly when every old group is
   contained in a donor group, all old pairs survive, some pair is
   added and for *each* addition both endpoints previously lacked
   any ortholog in the opposite species. Co-orthologs may be added
   simultaneously. No score cutoff, arbitrary switch between guides,
   or per-pair rescue. This is the candidate/vacant predicate of R913
   on a different single-guide donor with a restriction to components
   touched by the changed partition.
3. Before opening donor results, exclude complete components where an
   A group spans B candidates (retention impossible). Also exclude
   components without *any* pair of genes in a B candidate with both
   slots vacant in A. Bypassed B families are computable directly;
   if they force a change into an occupied slot, exclude the entire
   component. No rejection by lack of alignment or support is assumed
   for families still needing trees. Do not filter by family size,
   predicted scores, reference species, label coverage or taxonomic
   range. In survivors reuse matching raw trees, never assume that
   root decisions are unchanged just because raw trees match.
4. Reproduce the result by direct replacement with no filters
   (except the changed-component scope). Separately simulate bypass
   of excluded components **before** examining donor predictions in
   the decision: retain A's labels and calls in all excluded blocks.
   Verify identical accepted components, canonical partitions and
   pair sets, not just scores. Count gene trees and total residues
   needed versus doing all new alignments and versus the current
   production inference. Include the size of the largest family,
   number of trees larger than the largest in A, and sum of within-
   tree pair opportunities. Do not translate these proxies into time
   savings. Separate reuse from A from the additional archival reuse
   from R660, which is unavailable in a normal one-guide deployment.

## Necessary condition for the separate R921 primary rule

A different pre-screen applies to R921. Only old groups wholly in
the same B candidate can participate. Within each such candidate link
two complete A groups directionally if their taxa are disjoint and
at least one cross-group significant primary hit exists in that
direction. Repeatedly remove vertices with no incoming or no outgoing
edge. Every R921 accepted speciation involves only surviving groups:
each participating group must have both directions to the opposite
daughter, including at least one partner for each. These witnesses
protect each other under deletion. This condition is necessary, not
sufficient. Skip unchanged candidates and candidates lacking this
core. Recompute the accepted R921-block-level additions from the
surviving donor events, preserving within-node checks. Require the
same R922 added count, membership and pair hashes. Do not apply that
screen to the whole-component rule, which has no HMM-edge gate.

## Verification and decision

- R926: QfO, archived R812 and R822; use R922 hashes for the
  independent check of the separate core. Verify the R795 workloads
  including which families could use R660, R798 alignment census and
  R138 positive control. Check actual runtime records separately
  (changing concurrency and archived work means no runtime ratio).
- R927: 16 full-input synthetic comparisons; same single-guide donor
  and identical component rule. No changes after looking at errors.
- R928: original rates and identities, all TP/FP changes, unlabelled
  calls, coverage and split/merge and cost indicators where defined;
  QfO leave the existing scoring and pre-specified precision and
  R169 guards intact. SwissTrees paired multinomial draws over 18
  families (20,000, seed 61925); no intervals on VGNC/pooled
  TreeFam-A. For artificial cases use 20,000 matched history
  resamples (61926); 50 and 51 are nested sizes, not replication.
  Do not report proximity to a targeted ceiling as a performance win.
- Require **this** rule to pass all point checks against R002,
  historical and R138 including +0.002 mean F1 over R138. No promotion
  from the synthetic results or cost savings alone. A point passer
  still needs an efficient CLI implementation, prospective independent
  broad-history checks and matched timings. Reject if point guards
  fail; leave R138 unchanged. No retuning on any transfer set.
- R926/R927 one thread each, 24/10 GiB RAM, two hours, 200 GiB free
  at launch, at most 0.25 GiB retained results. No new alignments.
  This is a workload audit, not an end-to-end speed experiment.
