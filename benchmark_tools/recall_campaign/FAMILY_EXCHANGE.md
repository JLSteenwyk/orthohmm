# R913. Can whole-family substitution retain every current decision?

New, fixed post-selection development experiment. At registration the
R791 simulated ablation, four R800 QfO **without** recovery cells,
R812 original and the first guide replays were known. The R814
no_large run **with** recovery has not been launched. R910-912 is
a separate, predeclared descriptive analysis of pair agreement. No
selection on those results, R791, R811, or prior transfer tests. No
change to the deployment checks, R138, or the computational baseline.

**Hypothesis.** For a difficult duplication, calling orthologs on a
larger gene tree might repair over-splitting. However, simply accepting
every extra pair can mix incompatible trees, remove an existing
relationship elsewhere in the family, or assign an additional copy of
the same taxon. Test replacement of complete components, not pair
union or agreement counts. Refusing additions to occupied taxon slots
might prevent the latter errors at the expense of true co-orthologs.

## Design fixed before seeing the contrast

Compare two native Phy products with recovery, A = unchanged R138,
B = identical primary evidence, large-copy split alone disabled,
medium split intact. No alternative thresholds. Only consider inputs
on which the existing large-copy operator can fire. Else the solution
is identically A, by construction. Include only these two products;
do not consult protein names, benchmarks, labels, tree sizes, the
medium intervention or guide swap in making the decision.

1. Connect genes sharing an expanded candidate family **or** final
   group, in either A or B. In each connected block, keep A unless
   (i) at least one pair is added, (ii) every old pair remains and
   (iii) every old final group is fully contained in a B final group.
   This includes all old groups, including singletons. Decisions use
   **every called pair**, not just those with labels. Reject the
   whole block if any requirement fails. If accepted, replace the
   groups and native calls by B for the entire block. No cross-block
   pair is possible. A block can include multiple candidate trees
   because recovery joins them.
2. Primary test: also require, for every added pair (x,y), no call
   in A between x and the species of y, or y and the species of x
   (both slots must be vacant). This can add co-orthologs together.
   Predefined ablations: omit the vacancy condition ("all"); or
   strengthen it to require exactly one partner per endpoint in
   the other species in B ("unique"). The latter implies vacancy.
3. Repeat all three at a finer grain by connecting final groups only.
   This deliberately permits splitting evidence from the same tree.
   It is a diagnostic relaxation, not an implementable tree swap.
   Even the candidate-level test mixes guides and needs both runs.
   It assesses the effect on pair calls and final groups, not joint
   compatibility with a single guide or the cost of a new CLI.

Require exact containment, disjoint partitions, canonical call sets
and unique <= vacant <= all added calls at each grain. The candidate
result must be a subset of the corresponding final-grain result.
Record assignment and pair digests, block and group counts and
failure reasons. No new trees, parameters or labeling of unknowns.

## Outcomes

R914: fixed rules, QfO, use only verified R812 and R814 after R817;
R915: all sixteen original matched 50/51-species artificial inputs
from R704 and R792, as exposed stress checks, not validation. Score
full simulated inputs; two sample sizes are nested, not replicates.
Do not infer eligibility from co-membership. Count every addition;
measure change in original precision, recall, F1, TP/FP and marginal
precision using the original scorers. Keep unscored calls separate.
Record groups, singleton fraction, membership consequences, sensitivity
to the vacancy guard, and how many alternatives an error-free decoder
could use **if** allowed to retain only the true additions among the
"all" substitutions. This optimistic limit preserves earlier errors.
It need not yield a valid partition. No new labels guide routing.

R916: check the tables against R816 and R793. Require R138 identity
on OrthoBench and Three Kingdoms for the unchanged branch (fewer
than 50 species); use actual QfO outcomes, native score definitions,
R169 gates including no losses in precision or F1 relative to R138
and at least +0.002 mean F1 over five, and the R000 historical and
current checks. Only the primary method is a hypothesis for further
study; no selection by the ablations, optimistic limit or stress
histories. Report 20,000 paired resamples of 18 SwissTrees units and
of eight simulated histories within each size (default_rng seeds
61913 and 61914 respectively). No pair bootstrap for VGNC or pooled
TreeFam-A. No significance claims or change to R138. If promising,
require a single-guide implementation, an efficient way to avoid
two complete runs, new prospective tests on genuinely new broad
data and full CLI validation before any proposed promotion. R169
reserve remains sealed. Document failures rather than refitting.

Run one allocation per analysis, one CPU, <=24 GiB RAM, <=2 h, use
existing output in place. Budget <0.25 GiB extra with a 200 GiB
free-space threshold, sequentially if necessary. Preserve all failed
attempts. Time for the routing and verification is not inference time.
