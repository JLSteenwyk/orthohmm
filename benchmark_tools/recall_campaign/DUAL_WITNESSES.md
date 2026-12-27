# R948. Can two lines of evidence resolve vacant donor contacts?

Prospective development test. At registration R922 and R930 were
scored, R934 constructed, R935 and R938 queued and unscored. Do not
condition this test on their scores or on the broad stress tests.
No change to R138 or the R169 reserve. Independent here refers to
a second derivation, not statistical independence: the gene tree
and the vote graph both depend on the HMM search.

## R949. Offer only a witnessed pair

R930 joined entire disjoint groups. A correct match could imply a
false group join, and some direct matches were incorrect. R938
starts with a donor tree but allows new relationships unsupported
by a reciprocal match. A weak proposal can rule out other offers
in a simultaneous removal round. Require both kinds of evidence
*before* challenging calls against their neighbours. Neither
filtering the finished R938 graph nor intersecting the selected
groups from those trials implements this test.

Use the same A and B as R937: R138 (R812) and R822 with the same
primary evidence and inferred guide, large-copy split off, normal
candidate expansion and phylogenetic reconciliation, without
recovery in B. Only where the large split can apply. OrthoBench
and Three Kingdoms remain unchanged by construction. Start with
changed B candidates only. Consider individual B-only pair calls
if both slots in A are vacant, including pairs within an old
group, across overlapping species sets or from large groups.
No competition for a whole group and no size filter. Every
proposed pair must be a reciprocal untied best cross-species
hit in the combined HMM evidence (R930 and R934).

A witness is a third gene matched reciprocally to both endpoints.
A conflict is a species in which both endpoints have a reciprocal
match but to different genes. Under the primary rule require no
conflict for this pair and two witnesses, themselves reciprocal,
that attach to different vertices on the path between the two
endpoint species in the unweighted guide. This is evidence for
a match, not a claim that all witnesses are orthologs. Withdraw
new edges introducing induced four-vertex paths or unsupported
induced triples as in R937, simultaneously and to a fixed point.
Keep every original pair and group membership. Merge groups only
as required by accepted calls, never close the Cartesian product.

Measure the same four direct conditions both before and after
compatibility pruning: reciprocal only (direct), no conflict
(clear), no conflict plus one witness (one), and the full rule
(quartet). Only pruned quartet is primary. Every other arm is a
diagnostic. Before pruning the sets are nested. After pruning
do not assume this. Count losses and gains relative to unfiltered
pruning (R938 vacant) for each pruned arm. This comparator may
not influence decisions. Check identities before comparisons.
Generate all sets and digests before opening annotations.
Use the frozen readers and existing scoring, group counts,
endpoint coverage, marginal TP/FP, losses and family records.
Estimate analysis cost separately from CLI time, include the
expense of building B in any argument about deployment.

## R950. Verification

Recreate the slot set, independently build the directed ranking
and match all selected contacts using a separate, direct graph
definition and guide topology. Check input, guide and method
digests, retained inclusion and the resultant partitions, induced
path and triple tests for pruned arms. Compare each prediction
with endpoint-specific calls and every separate family count.
Reconcile retained and gained calls with R938 after receipt, not
while making choices. Test small graphs and relabeling. Reject
partial, contradictory, mismatched or oversized computations.

## R951. Fixed comparison

Use the R940 reader and guards, including R000, R169, no precision
or F1 losses compared with both controls and R138 on any endpoint,
at least +0.002 mean F1 over five vs R138. Report 20,000 paired
resamples of the 18 SwissTrees families (61948), not pairs for
VGNC or pooled TreeFam-A. Include optimistic, not necessarily
realizable limits retaining only true additions at each stage.
Do not switch to a control based on the results. A point passer
would still require a feasible implementation, tests on genuinely
new inputs, cost comparisons and new prospective confirmation.
Do not use exposed stress cases for choosing rules.

R949, R950 one local physical CPU each, 24 GiB, 2 h, threshold
200 GiB free, <0.5 GiB additional. Preserve failed jobs and
all rosters. No part of this changes the R541 or R614 checks.
