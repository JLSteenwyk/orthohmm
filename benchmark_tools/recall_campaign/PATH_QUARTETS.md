# R929. Do reciprocal quartets on separate guide branches rescue split families?

Protocol locked before generating these observations. The single
cutoff limit R844 and R235/236 (third-species support for tree
events) are known. Those experiments did not require a complete
four-way set of mutual HMM preferences on distinct parts of the
guide for a direct join across *all* final groups. R138 remains the
frozen method. No transfer test, label-driven retuning or change of
acceptance rules; keep the R169 reserve sealed. Use all three
development inputs, not a procedure specific to the large-copy split.

## Hypothesis

Very similar sister proteomes can provide many consistent votes for
a wrong ortholog. Ask whether joining two groups requires an HMM
witness on each of two distinct branches along the species path,
and whether the two witnesses also agree with one another. A third
species with two distinct reciprocal partners might indicate that
the copies are older than the split under consideration. These are
heuristics, not proofs of vertical descent or independent samples.

## Exact rules

1. Keep all memberships and native pair calls of R138 Phy. Take
   the union of both searches' significant directed scores as in
   R842 (remove repeated directions, reject disagreements). Use
   only unique across-species maxima, not identifiers to break ties.
   Two proteins are neighbors if each picks the other as the unique
   leader in its species. Retain the species tree inferred by Phy.
2. Consider each **different** pair of final groups containing
   neighbors x and y. Both groups must have disjoint species sets
   from one another. Cap the combined size at 200 as for recovery.
   Every other species with reciprocal neighbors to both x and y
   is a witness. A shared neighbor is agreement. Different neighbors
   are a conflict. Missing or ambiguous matches give no votes.
3. A direct edge has a path quartet if x, y and two agreeing
   witnesses are **all six** pairwise neighbors, and the two witness
   species attach at **different vertices** of the unrooted x-y
   path in the inferred guide. Determine the attachment by the
   difference of unit-edge distances to the endpoints. No distance
   cutoff, no branch length use. Several witnesses at one vertex
   count as one location. Unresolved branching at one vertex does
   not qualify. Rerooting and sibling permutation must not change
   path eligibility.
4. Primary rule **path**: exclude a group pair if *any* reciprocal
   edge between the groups has a conflict. Score remaining group
   pairs by their number of direct edges with path quartets. Select
   only positive, mutually unique maximum group matches. No tie
   breaking, no repeated rescoring, no chains. Join each selected
   group pair, adding the complete cross product of its members as
   cross-family pairs just as for intact recovery. Never change calls
   within a group or interpret the new pairs as joint-tree calls.
5. Fixed controls: **plain** count reciprocal edges alone (no veto);
   **clean** plain with group conflict veto; **two** count edges
   with any two shared witnesses with group veto; **clique** require
   all six edges but allow the same attachment, with group veto;
   **unvetoed** count path quartets without group veto. No selecting
   controls. Edge eligibility is nested where applicable; final joins
   need not be because competition is recomputed. For each rule
   report directly supporting and induced contributions separately.
   Direct means an edge counted for that rule, not merely any HMM hit.

## Verification and decision

- R930. One physical core per input, <=16 GiB, <=2 h, free space at
  launch >=200 GiB. Reuse R222, R003, R053 and R832. Compare with
  R842 evidence identities. Verify gene, guide and species names.
  Archive all selected matches, supporting direct pairs, branch
  counts, fingerprints of inputs and outputs, and aggregate evidence.
  Validate the no-op against R668 and R492. No reference data enter
  the graph or decisions. Check the rule directly on small exhaustive
  examples including polytomies, ties, missing hits and competing
  clusters. Reject ambiguous top group scores in either direction.
- R931. Independently regenerate the matching and products from the
  saved graph summaries, compare hashes and verify all direct/induced
  contribution identities against integer scoring units. Re-evaluate
  original scores, unweighted TP/FP/FN, marginal precision, fraction
  unassessed per endpoint, coverage, fragmentation and mixing. No
  within-species additions. For OrthoBench count scoring incidences
  separately from unique pairs; for scored pairs use the existing
  weights and exclusions. At most 2 GiB extra across R930/931.
- R932. Compute full-precision signed effects, absolute and overall
  comparisons, mean F1, mean rank and fronts. Check each endpoint
  against R138, R002 and historical. Use the original F1 definitions.
  20,000 paired family draws on OrthoBench and SwissTrees (seeds
  61929 and 61930). For Three Kingdoms use the existing family
  protocol if applicable, otherwise counts only. No reference-family
  intervals for VGNC or pooled TreeFam-A. Report even small losses.
- Apply R000 and R169 including at least +0.002 mean F1 relative
  to R138 and no point precision or F1 loss against any of the
  three anchors at any endpoint. Discard on failure. A surviving
  primary hypothesis needs independent stress, transfer, CLI
  parity and cost verification before considering any change. No
  selection solely on aggregate, ablations, or omission of unscored
  calls. Diagnostic CPU time and RAM are not end-to-end timings.
