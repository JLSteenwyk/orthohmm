# R999. What follows from reciprocal HMM evidence?

The R995 tiered graph admitted more positives than R938 but still
lost precision on VGNC and TreeFam-A. Its independent R996 check
must pass before launch. This is further development on exposed
inputs, not a confirmation test. Do not revisit R138 or its
reserve. R949 required a direct hit on each pair before pruning.
R953 admitted a full component after checking witness coverage.
R625 completed *all* existing pairs under a loss/duplication model
on the guide, including old conflicts. Instead, start with
individually supported statements and propagate **only necessary
consequences** inside a fixed verified graph. Does the resulting
subset keep enough true positives to warrant further work?

## R1000. Local completion

A: unchanged R138 Phy calls. H: A plus **all** tiered additions of
R995. Bounds and propagation apply to subsets of the latter, not
to all possible output pairs. No new contacts outside H. As in R938
and R995, the additional donor only applies with the large-copy
branch active. Keep the entire original procedure and species tree,
including original calls that might disagree with this guide. No
effect on OrthoBench, Three Kingdoms, Seq or any untriggered case.

1. Initial additional edges are those in H with uncontradicted
   reciprocal support (R949 clear). Keep those edges provisional
   rather than requiring every final pair to have its own direct hit.
2. Inspect paths with at least one additional edge. A path of two
   present edges x-y-z without x-z where the guide does not support
   x,z | y requires x-z. An induced four-vertex path for which
   exactly one of its three missing edges is in H requires that
   edge. Include all such forced edges simultaneously. Iterate to
   stability. Never complete an old conflict using old evidence alone.
   The test for a uniquely available chord is against H, not just
   against the evolving set. Each premise requires present edges and
   at most one missing edge available in H, so induction shows each
   conclusion holds in any admissible subset of H retaining the
   seeds. There could be other logical consequences. In particular,
   do not guess among two or more available chords.
3. Primary **supported**: accept a connected component (by A and
   the provisional calls) only if no new path violation remains and
   no addition contradicts reciprocal evidence (R949 direct, not
   clear). Otherwise withhold all additions to that component. Do
   not withhold the old calls. This avoids splitting a joint proof.
   Merge old groups only along retained pairs. A final connected
   component is not necessarily a single original tree. Never use
   groups to infer additional pairs by co-membership.

Controls, not fallback candidates: omit the reciprocal veto at
step 3 (structural); start with R949 one instead of clear (third)
or R949 quartet (dispersed), both with the veto. Always apply all
topological checks. Retain the full clear seed set and its forced
completion *before* step 3 as diagnostic sets only (seeds and
closure). The closure before step 3 bounds any subset produced
by this propagation from a subset of these seeds: steps are
monotone in the starting set with H fixed. Correct-only additions
from that closure give an optimistic, label-informed limit.
It need not be attainable by any combination of seeds. This is
not a bound on other donor graphs or other inference methods.

Store calls, per-seed-class rounds, support origins and product
hashes; open the QfO scoring labels only after deriving the sets.
Do not export gene identifiers in compact files. If any required
source is inconsistent or does not pass its own independent audit,
do not interpret this test.

## R1001. Verification

Use an independent explicit walk implementation on the complete
input in reverse edge order. Test all six edge positions (three
path edges and three possible chords) in small graphs. Check the
necessary-edge claim by enumerating all feasible subsets on four
vertices, including ties, co-orthologs and cases with no valid
closer. Verify the lower graph is free of induced four-vertex
paths within affected components. Compare individual rounds, both
vetoes, final graphs, group assignments, native pairs and scoring
units. Check the topology of affected components and all new
triples independently of the main bit tests. Count all eligible
assessments by seed vs propagated origin for the three seed sources
and their surviving subsets. Include overlaps with R995 and zeros.
Reconcile TP, FP and evaluated coverage with native assessments.
Do not interpret unscored pairs as incorrect or correct.

## R1002. Assessment

Use R940 scoring and full precision, 20,000 paired SwissTrees
family resamples (61999), none on VGNC or pooled TreeFam-A.
Use all R000/R169 criteria unchanged. In particular, do not pursue
a change that reduces any precision or F1 against R138 or either
control, or gains less than 0.002 five-endpoint mean F1 vs R138.
Only the primary supported rule can qualify. A pass would still
require feasible cost, implementation and independent confirmation.
No selection on test or transfer samples. Do not replace R138
with any diagnostic or ideal scenario.

Each full-data analysis: 1 Slurm CPU, 24 GiB, two hours, >200 GiB
available at launch; cap each output at 512 MiB. The compact
calculation is local. Retain all attempts, avoid timing claims and
do not silently remove challenging cases.
