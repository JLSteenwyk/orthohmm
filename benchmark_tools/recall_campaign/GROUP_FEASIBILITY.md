# R872. Does the label space allow a better score at all?

R867/R869 exposed a difference between maximal TP and the precision
of a disjoint grouping, particularly on the QfO tree endpoints. An
upper bound alone cannot demonstrate feasibility. Construct witnesses
using the *development reference labels themselves*, never as a
scientific prediction or test of inference. This post hoc diagnostic
conditions on full knowledge of every label. It is not a result for
any software, a strategy to add to OrthoHMM2, a comparison with
held-out data, or a way to rank the methods. Do not save reference
groupings as a prediction file.

Use the union of cross-species positive pairs in VGNC, SwissTrees
and TreeFam-A. A component is the transitive closure, regardless of
which proteins have scored negative edges. Singleton assignments cover
the remaining proteins. Compute all VGNC eligible negatives within
each component, and all within-component cross-species negative labels
of each tree unit. Keep the respective denominators, tagging repeated
or oppositely scored pairs across references. Score the same joint
assignment at all three endpoints. Do not split any component by
hand; these deliberately simple witnesses need not maximize F1.

1. Keep all positive components together.
2. Keep only components with no internal scored negatives.
3. Keep components with at least four labeled positives per scored
   negative (80% raw ratio or higher, set post hoc from R869 but
   before the joint count). Do not search over thresholds. Count one
   record per pair per scoring unit. All members of rejected components
   are separate in this witness.
4. For each of the above, also consider preserving the *true* calls
   of the frozen OrthoHMM2-Seq recovery output, not the false ones.
   Within every rejected component connect only the scored positives
   found by that arm. This uses labels too. It asks how much the true
   decisions alone constrain a possible assignment.

Check full coverage, all cross-species TP counts, all implied errors,
within-species exclusions, signatures and P/R/F1 with the R827 standalone
reader. The full and protected assignments in (1) must be identical.
As a control, the protected, conflict-free rule may remove previously
wrong labels but must not lose a previous true call. Compare with
canonical and recovery Seq without replacing any benchmark output.
Report lower witnesses and upper limits separately. The upper limit
uses independent units; a simultaneous feasible witness is a bound in
the opposite direction. No implicit claim of attainability by HMMs.
Store counts and digests only, not identifiers. One Slurm CPU,
220 GiB disk reserve, less than 100 MiB additional storage.
