# R933. Can two-copy assignments be repaired without gene trees?

Independent of the guide quartet outcomes. R138 and all transfer
panels stay locked. This is development on the original three
inputs only, not an accuracy claim. The hypothesis concerns Seq;
there is no species tree, alignment, gene tree or external search.

R201 and R262 split within a single group, R314 avoided applying
joins to split sources, and R616 used partial maps to rank joins.
A two-copy history may instead require *exchanging members of two
existing groups*. A high number of reciprocal hits between these
groups need not justify merging them. Can their relative assignments
be reconstructed from whole taxon-pair matchings that give consistent
answers even after loss of any one replicated taxon?

## R934 design, no reference input

1. Use the exact frozen recovery Seq memberships and the same union
   of primary and nonredundant secondary significant HMM scores as
   R832. Compute reciprocal unique best hits to each other species
   with the order-independent routine tested for R930. Match its
   graph fingerprint as a separate check; do not use any guide or
   phylogenetic predictions.
2. Consider the union of two groups if any reciprocal edge connects
   them. Also consider single groups separately for diagnostic splits.
   In either case require at most two proteins per species and at
   least three species with two proteins. No selection by species,
   protein names, size of reference sets, input identity or labels.
3. In each doublet, assign the two proteins to opposite tracks. Require
   the two members of every internal reciprocal HMM match to share a
   track. Reject contradictions, including matches between singly
   sampled species. Unobserved matches imply no disagreement.
   On the graph of doublets connect taxa with *both* reciprocal
   matches. Require connectivity after deleting any one doublet
   vertex, including its edges (a connected graph without a cut
   vertex). Each singleton taxon needs direct reciprocal support
   to at least two different doublet taxa. Every surviving case
   has precisely two tracks up to global exchange. The intersection
   of the assignments on common genes remains unique after any one
   doublet is omitted; the eligibility rule itself is not rerun
   on the smaller input.
4. **exchange**, primary: propose only two-group cases. Score a
   proposal by how many cross-group reciprocal pairs become
   co-members. Keep only positive, mutually unique maxima among
   these proposals. Apply all disjoint choices simultaneously
   and exactly once. Replace both groups by the two tracks, not
   their union. No arbitrary orientation or gene order tie breaks.
5. Controls: **split** use only the within-group two-track cases;
   **both** use exchange then split only untouched old groups;
   **one** exchange but allow one reciprocal hit to connect two
   doublets (retain redundancy and vetoes); **connected** exchange
   using one hit and connectedness without the deletion requirement
   and allow one anchor per singleton, keeping the contradiction
   veto. No selection among controls. Save graph and decision counts,
   track members for admissible cases, blocked choices and product
   digests, including the unchanged branch.

## R935 labels after fixed choices

Reassemble matches and disjoint products from the saved tracks.
Verify reciprocal consistency, identities of the leader graph
against R930 and equality to the original products/scores before
intervention. Evaluate the five endpoints with the existing Seq
membership semantics. Save family units, all TP/FP changes, coverage,
singleton and split/merge consequences. Distinguish scoring incidences
from unassessed changes. For a separate optimistic scope calculation
ignore competition and contradictions entirely: admit all truth
gains between groups with a nominated two-group context satisfying
step 2, and delete all old errors within a group participating in at
least one such context. Never remove a true call or add an error in
this calculation. Thus even the most permissive exchange cannot
exceed the bound, which need not correspond to an actual partition.
Separately report this limit with eligible single-group splits added.
Do not treat a limit as a tested classifier.

## R936 evaluation

Use the standard panel and fixed controls, paired 20,000 family
draws on OrthoBench, SwissTrees and Three Kingdoms (61933 through
61935 respectively), no pair resampling for VGNC or pooled TreeFam-A.
Absolute and incremental rates, margins, joint and per-endpoint
fronts, ranks and means. Require R000, no loss in precision or F1 at
any endpoint vs R138, R002 or historical, and at least +0.002 mean
F1 above R138 as for R169. Additionally require no recall loss at
any individual endpoint relative to R138 and positive mean recall
gain. Do not let a pure split satisfy a recall improvement criterion.
Reject if the exchange rule misses. A passer requires new prospective
tests, matched costs and fresh executable validation, not promotion
or selection based on exposed data. Never tune on the reserve seeds.

R934 and R935: one CPU per input, 16 GiB, two hours per step,
200 GiB free at launch, less than 2 GiB additional in total. Collect
only compact summaries in git; no output replaces a prior product.
Analysis cost is not end-to-end runtime.
