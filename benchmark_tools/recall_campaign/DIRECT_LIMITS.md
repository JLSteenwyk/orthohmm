# R841. Can the evidence already present distinguish orthologs?

This diagnostic follows R840, after locking R138. It does not propose
an inference rule, change a gate, or select a new configuration. Only
the five development endpoints are used. The 87.27% Phy scenario in
R840 ignores the scores of the uncalled known errors. Quantify how
much of that potential remains if an addition must follow an observed
score order without using the label to break ties.

## Fixed population

Use the union of the original significant directed scores and R053
additional significant directed scores from the representative search,
validated in R832. Exclude self hits. Define four rankings on pairs:

1. Larger of the available normalized directional HMM scores.
2. Smaller of the two normalized scores, requiring both directions.
3. Larger relative score (ratio to that query's best nonself match in
   the partner's species, considering the entire union of both searches).
4. Smaller relative score, requiring both directions.

Consider **all** ties inseparable, using exact stored scores or their
binary64 ratio. A pair with no applicable direction is never added.
Keep every frozen Phy TP and FP. Only add previously uncalled,
scorable pairs. For OrthoBench use false-positive incidences in each
affected reference group, excluding low-certainty assignments. Keep
within-species pairs scorable for membership endpoints only. Respect
the two-sided VGNC eligibility requirement, the signed QfO reference
and Three Kingdoms BUSCO restrictions. Pairs outside evaluation are
not treated as negatives. Verify counts of eligible positives against
R839, existing calls against R668/R834b and components against R678.
Separately report the subset outside the joint candidate/membership
partition (R678 closure). Include both that subset alone and the
whole population, not a hybrid chosen per family.

## Assessment

For each order, walk all complete prefixes including the no-op. Compute
original weighted or smoothed P, R and F1 for each prefix. Summarize
the all-hit endpoint, the largest F1 without a precision constraint,
and the largest F1 retaining *recovery* precision on each endpoint.
The never-add option is always feasible. Check full-precision
admissibility with exact count arithmetic for the unsmoothed scores
and the existing 8-decimal scoring convention for the tree endpoints.
Do not drop weak or contradictory cells.

Allow an unrealistically favorable choice of cutoff per endpoint for
a diagnostic upper estimate. Also report the stricter result for a
common order and common cutoff across all five endpoints. Distinguish
within-endpoint order choice from a shared order. Check the selected
counts and recompute the compact summaries independently. Do not
export chosen thresholds as defaults or combine these results with
predictive screens. This is an in-sample capacity calculation. It
ignores the transitivity of orthogroups and constraints on trees.
It cannot bound an inference model using additional information,
which might remove existing errors or induce many indirect changes.

Records: R842 directed evidence inventory; R843 full prefix scans;
R844 aggregate readback. Use one local allocated CPU per study and
retain only aggregate tables in git. Preserve score-level evidence
and checksums under the local research work directory. Estimated
working storage under 1 GiB; free-space floor 220 GiB.
