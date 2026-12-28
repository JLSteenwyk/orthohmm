# R952. Propagating witnesses without breaking a surviving component

Register after R938 (primary: +337/18 VGNC and +270/41 TreeFam-A
true/false) but before R949 outcomes. R938 still requires independent
R939 verification. This is an exposed follow-up, not selection on new
data, a relaxation or a validation. All R169 exclusions apply.

## R953. Components, not entire donor families or individual contacts

Requiring a direct, unambiguous HMM match on each new relationship
can exclude co-orthologs *by construction*. Instead, ask whether
individual matches span the old fragments that the broader tree
links. Retain each coherent component in full or not at all. Unlike
R913, the donor need not replace or preserve the older output by
itself. Unlike R949, no contact is pruned because a different
proposal lacks sequence support; this gate comes **after** the
unmodified R938 pruning and uses its primary output only.

A is R138. E consists of the R938 vacant additions after pruning
on the guide of A (R937). Same original applicability condition,
hence inactive on OrthoBench and Three Kingdoms. Verify all inputs,
including the R938 and R939 readbacks and R949 and R950 *sets*.
Use the verified unpruned individual direct, clear, one and quartet
HMM conditions from R949. Do not read treatment scores to decide
what to report. All inference remains independent of annotations.

Use undirected connected components of **called pairs**, including
isolated vertices, not co-membership. If K is one component of A+E
with additions, it contains several, or sometimes just one, old
component of A. The primary filter (span_clear) requires at least one
new edge in K with a reciprocal unique HMM match and no contradictory
vote (clear). Also require these *clear* edges to connect all its old
components, contracting each to one vertex. If accepted, use every
addition of K; otherwise use none. A component retained intact has
the checked topology of A+E. A rejected component returns to A.
Retain all earlier groups and merge only those linked by new calls.
Count all calls even if only a small fraction can be scored.

Controls: the identical connectedness rule for each of the other
three direct conditions, and at least one match somewhere in the
component without requiring connectedness for all four. Record
product and support digests, additions, memberships, assessed
and unassessed counts, TP/FP, movement, false-negative and eligible
false-positive rates and per-reference-unit contributions. Complete
all selections before loading references. Check the partitions and
the selections in a second implementation using a different order
and an independent connectedness algorithm. Include relabelings
and empty components in tests. Compare all eight methods with R138,
controls and R938. Distinguish genuine gains through co-orthologs
from unmeasured side effects. No inference from missing scores.

## R954. How much could such gates possibly help?

After selections, allocate TP and FP contributions and unassessed
counts of E to each K in each separate scoring unit. Bind the
sums and all eight recombinations to the counters of R938 and R953.
Compute the **maximum** five-benchmark F1 increase under precision
and F1 nondecrease over R138 at all endpoints for a hypothetical
oracle selecting components. Do not export any recommended subset.
A component is selected for every endpoint or none; all old calls
remain. Use the actual definitions, including the 18-family mean,
pseudo-counts, rounding and fixed inactive endpoints.

One new VGNC FP would require at least 1,702 TP at this precision
(22,117/13, rounded upward). Even all available E positives cannot
pay for it. Verify this by counts; discard those *components* in
the optimistic calculation only. SwissTrees has no new FP under E;
verify this too. Include remaining components with no errors first:
they can only improve or preserve the objectives. For the rest, do
exact subset addition of VGNC TP, the 18 SwissTrees TP and pooled
TreeFam-A TP and FP. At fixed other counts keep only the largest
TreeFam-A TP. Stop before exhausting memory, never return a partial
optimum. Recompute independently by reverse-order enumeration or
a separate formulation on the compact contributions. Contrast with
retaining every error-free component, the cost of requiring all
old as well as new **group** members to move together instead of
pair components, and perfectly picking individual true additions
(no graph guarantee). Also report incidence concentration of errors
and true positives in mixed components. No uncertainty or general
performance claim for outcome-chosen hypothetical values.

## R955. Decision

As in R948, R000 and R169: primary span_clear only, no decrease
in P or F1 on any endpoint relative to either control or R138,
mean F1 improvement at least 0.002 over R138. Show paired intervals
on SwissTrees (20,000 resamples, 61952), never by individual pairs.
Do not choose the best diagnostic. Even passing would require a
cost study, an efficient implementation and prospective confirmation
on genuinely untouched data; no decision on the stress histories
or changes to R138 or any other registered analysis. Reject where
the rule fails. Never choose an oracle by its observed performance.

R953 local shared Slurm, 1 CPU, 24 GiB, two hours, at least 200 GiB
available, less than 512 MiB new output. Retain inputs and receipts
without modification. R954/R955 compact tables only. Distinguish
analysis CPU costs from the much greater expense of two inferences.
