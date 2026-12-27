# R903. What distinguishes the two graph predictions?

Post hoc analysis of the development-exposed HMM and DIAMOND comparison.
No inference, tuning, selection or validation on new labels. Both original
search and graph summary results were known. The original frozen protocols
are SEARCH_SENSITIVITY_CALIBRATION_PROTOCOL_20260926.md and
MATCHED_SEARCH_GRAPH_PROTOCOL_20260926.md in ../results.

## Question

At similar mean family homology recall, the established difference in
orthology F1 after clustering is much larger than the difference in
direct-hit overlap. Is the divergence result attributable arithmetically
to predictions with direct support, paths built entirely from shared
matches, or paths depending on matches specific to one search? This
cannot identify the effect of exchanging search scores. No relationship
in a predicted cluster must have a direct hit.

## Population and fixed checks

Retain the 15-cutoff calibration across all 35 earlier cells; do not
choose again using downstream scores. Recalculate family-mean directed
recall on the 35 reporting datasets using the HMM threshold and the
published DIAMOND E <= 1e-40 cutoff. Retain every pairing, including
lower precision or recall. Require all original gene IDs, proteomes,
reference files, search and graph products and list order from the
verified receipts. Hash before and after, independently check all eight
sets of stage counts and the original per-cell scores. Use unordered
cross-species pairs only for the final comparisons. Include within-taxon
edges when finding paths. Treat the two arms symmetrically and use the
same truth, even for genes not present in any graph edge.

## R904. Partition of discordant predictions

For every pair predicted in only one arm, record its reference status
and direct support (both arms, that arm alone, the other alone, neither).
Use final multipass edges before the last refinement. In each arm let E
be those undirected edges; let H be its unordered nonself retained
hits, including within-species hits. Primes denote the other arm.
Classify a pair by the first set in which a path exists:

1. E intersect E' intersect H intersect H' (same edge path).
2. E intersect H intersect H' (both searches have every hit; at least
   one edge is absent from E' on every such path).
3. E intersect H (a search-specific hit is needed within this subgraph).
4. E (a path requires an edge not supported by an observed hit in this
   arm, e.g. an extra assignment).
5. No path in E (the later refinement can change the partition).

Also record connectivity in E'. The existence of a path in a fixed
graph is not a reclustering experiment. These classes are exhaustive
and mutually exclusive. A direct hit need not be a thresholded edge.
Do not classify pair labels as independent replicates. Retain per-cell
counts, identities of source files and digests of the actual sets.

## R905. Conservation checks and publication scores

Partition the existing F1, precision and recall differences (HMM
minus DIAMOND) by those discordances. For each dataset let Q denote
predicted pairs, T true calls, N the fixed number of true pairs.
A bar denotes the mean of the two arm values. For a signed change d
within one class the additive contributions are:

- recall: dT / N
- precision: (dT - mean(precision) dQ) / mean(Q)
- F1: (2 dT - mean(F1) dQ) / (N + mean(Q))

These follow by differencing each ratio times its denominator, not
by pooling raw counts. Check exact balances and include zero cells.
Average within condition over five reporting seeds and give all seven
conditions equal weight overall. Do not drop unfavorable conditions.
Check the original 20,000 PCG64 paired seed-block contrasts for each
condition and overall including all eight adjusted F1 intervals.
No extra significance tests. Effects by class are descriptive only.
No projection to real taxa, the optimized workflow or the independent
simulations. Use one Slurm CPU (8 GiB) for the raw reader, allow
0.5 GiB at a launch floor of 220 GiB. Do not repeat inference, search,
or post-filter DIAMOND hits at any other threshold.
