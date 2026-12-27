# R937. Can local donor calls be added without new topology conflicts?

Record before computing R938. R922's intact event products have been
scored, the R913 QfO and R925 QfO comparisons have not. R138 is not
open for selection. Do not use the reserve or change a rule based
on any transfer result. Development, not an independent test.

## Hypothesis

When the large-copy split cuts through a gene family, some supported
relationships in a broader gene tree may be usable even when the
rest of a split group is not. R921 required entire earlier groups
on either side of an event. R593 inserted one module at a time.
R625..642 could add implied relationships without a direct event,
within initially compatible components. Here the alternative
reconciled gene trees justify individual additions, including
simultaneous additions within a group or involving part of a group.
Never complete an unobserved relationship. Instead withdraw proposals
creating contradictions, without discarding the rest of a component.

## R938. Fixed, deterministic operator

A = R138 Phy (R812). B = R822 as for R921: same primary HMM graph
and **same inferred species tree as A**, large split disabled,
standard candidate expansion, tree inference, reconciliation and
detachment, no recovery pass. Inactive if the original large-copy
branch cannot apply, including OrthoBench and Three Kingdoms. All
old calls and memberships retained; only merge groups linked by
new calls, and do not infer additional pairs from those merges.

Eligible additions are pairs delivered by B but absent in A, in
a B candidate with a different leaf set from its A counterpart.
No added pair from B's unchanged candidates. Remove candidates
where either gene already has an A partner in the other species
(the vacancy test). Co-orthologs can be proposed simultaneously.
For the primary rule ("vacant"), initialize the graph with A plus
these proposals. In each round remove **simultaneously** each
remaining proposal that appears in either:

- an induced four-vertex path, in any of its three edge positions;
- an induced three-vertex path x-y-z where the guide does not
  support x,z | y: the common ancestor of x and z must be strictly
  below that with y. Two copies in one species satisfy this check.

Use the entire current graph including all previously accepted A
calls in these tests. Recheck after deletions until stable. Never
delete an A call. Every new induced triple contains at least one
new edge. Existing incompatible triples are not a reason to reject
unrelated discoveries. A is already free of induced four-vertex
paths; the result must also be. This concerns the **pair relation**,
not an assertion that one gene tree reproduces the original A
groups, event labels, or every pre-existing guide disagreement.
No claim of a uniquely optimal compatible graph. Never break ties
using names, input order, label identity or reference scores.

Diagnostic controls, not alternate selection candidates: "unique"
also rejects a proposal if either slot has multiple partners among
all otherwise eligible B-only proposals (before the vacancy test);
"open" omits vacancy; "path_only" retains vacancy but tests only
four-vertex paths. "raw" and "slots" provide the unpruned original
and vacancy-filtered additions, purely for coverage. Do not assume
nested outcomes after iterative rejection. Save proposed and
retained key sets externally, per-round removal counts including
overlap, output checksums, coverage, group and singleton counts,
pairs inside and between old groups, all score changes with
family contributions and unassessed additions. Check A and B
receipts before design, finish *all* selections before opening
references. Test against exhaustive small graphs and permutations.

## R939. Independent check

Reconstruct the inputs and the eligibility/vacancy conditions.
Compare the recorded outputs with the independently reconstructed
partitions from old and new pairs. Verify graph or complement
decomposability down to individual tips for every affected
component after pruning. Use the actual rooted guide to verify
the final new triples under each applicable rule. Reproduce all
full endpoint scores, paired family contributions and fingerprints.
Exercise a second path test on small graphs to verify the algorithm
does not merely abstain on every case.

## R940. Decision

Use R923's point criteria and all controls. Primary rule only. Require
R000 and R169, including no loss of precision or F1 at any endpoint vs
R002, historical or R138 and a mean gain >=0.002 vs R138. Recap
changes, marginal precision, rates, ranks and frontiers. Include
a separate ideal scenario retaining all true additions but no
new errors; this does not need to be a legal graph. Use 20,000
paired SwissTrees family resamples (61937); no pair resampling
on VGNC or pooled TreeFam-A. Reject if the primary fails, never
switch to an ablation. A point passer would still require a feasible
implementation including donor alignment and tree costs and genuinely
new validation. No revision to the frozen claims based on this
experiment or to the reserve protocol.

R938/R939: one Slurm CPU, 24 GiB, up to two hours each, minimum
200 GiB available, <0.5 GiB new output. Full QfO only with verification
of the inactive inputs. Fail on inconsistent or oversized evidence;
never drop hard cases. Archive and retry plumbing errors without
changing methods. These stages use saved trees; wall times do not
count toward fresh CLI timings.
