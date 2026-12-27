# Which conclusions depend on the evaluated taxa?

Post-selection stress test, defined before computing any two-taxon
contrast. Do not change the method, scorer, or panel in response.
Partial motivation: the R162 projections showed sign changes in Phy
precision when omitting certain individual species. Do these change
the direction of F1 gains? Does the comparison with OrthoFinder-Phy
depend on the same taxa?

1. R919: Re-parse the R668 inputs for both OrthoHMM2 modes (R002,
   R138) and OrthoFinder-Phy. Require original prediction identities,
   rates and counts. Cross-tabulate positives and TP/FP by reference
   unit and unordered pair of species indices, allowing equal indices.
   Retain reference-specific repeated labels. Pool only where the
   original score is pooled (VGNC, Three Kingdoms). Incident means
   **either** end regardless of membership, evidence or prediction.
   The species list for each endpoint is exactly R162's single-deletion
   list. Do not restrict to taxa having new calls.
2. R920: Delete incident contributions in every possible single and
   double omission per endpoint, including labels within one taxon.
   Redo weighting in the original order with original RefOG sizes,
   SwissTrees family list and smoothing, TreeFam-A pooled smoothing
   and VGNC eligibility unchanged. No resampling or reconstruction of
   negative labels. Preserve positive denominators other than the
   deleted rows. Refuse to score empty pooled denominators. Retain
   smoothed units even if a deletion leaves no labels in that unit.
   Reproduce full R668 and every one-taxon R162 control and recovery
   estimate. For each metric report the range and sign counts for the
   contrasts recovery minus control (both modes) and Phy recovery
   minus OrthoFinder-Phy. Report precision losses accompanied by F1
   losses, minimum to maximum remaining reference-positive count, and
   exact extreme deletion sets. Keep all inputs necessary to reproduce
   these summaries independently of the raw prediction files.

All contrasts use the same retained opportunities within each subset.
These are overlapping, deliberately exhaustive perturbations, not new
inference runs, holdouts, independent replicates, or confidence bounds.
They do not predict robustness to adding or removing taxa from inference.
Fragility in small panels (notably four VGNC taxa) may simply reflect
few false calls. Report any reversal, however small. No pass/fail gate,
new rank aggregate, or declaration of generalization based on these tests.
