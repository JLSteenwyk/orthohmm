# R702. Does recovery generalize across the broad-panel boundary?

Post-selection evaluation of existing revisions. Registered before
generating data. This is a stress test, not a new selection set,
operating policy, typical-case forecast or runtime benchmark.

## Motivation

R699-R701 confirm that the small final and 16-taxon simulations
never used the rejoining of copies isolated during refinement.
This channel accounts for 2,393 of 2,449 added VGNC positives,
whereas 21 of 54 such added memberships in YGOB were incorrect.
R484 did exercise this channel (4,346 added TP, 42 FP), but its
24 and 44 taxa are below the default 50-taxon threshold selecting
the broad refinement path. Earlier high-turnover runs often lacked
markers. The larger-panel branch changes merge rules as well as
eligibility of large-copy splitting. The production code is shared
by the two modes. These data may challenge R138; they cannot tune
the method, justify changing a threshold or reopen selection.

## Frozen design

- Eight new independent species histories, RNG seeds 73265301-08.
  No regeneration for a hard history, uninformative regime, inactive
  channel or missing markers. No use of R169 replacements or the
  reserved order experiments. Use the existing R464 double-founder
  simulator, 51 taxa, WAG, the accelerated rate setting 0.85 only.
  Keep the 24 single, 12 clade-burst and 24 two-founder loci with
  original gain/loss, stem lengths and variable site counts. Check
  serialized-event LCA against founder/copy identities for all
  loci. Produce a single set of artificial sequences per seed.
- Randomly order taxa once (sorted labels, Python Random(seed+61128)
  shuffle). First 48, 49, 50, 51 form a nested panel. Changing the
  input size never changes a retained sequence or its header. Keep
  all shared taxa, including those involved in duplications; prune
  the labels, never transfer labels from method output. Verify byte
  identity of all common proteomes and truth by restriction.
- Run the production Seq and Phy CLI with and without optional
  recovery on each input. Use exact e5c44d89 and R138 (967f2b39)
  builds, CPU only, fixed R000 settings, fresh directories, four
  physical cores per run. Balance order and require identical
  primary search fingerprints for matched arms. Record failures
  and full denominators. Do not substitute an inferred guide with
  the generating tree or credit absent outputs with pair accuracy.
- Run independent OrthoFinder v3.1.5 Seq and Phy controls as in
  R650 (four physical cores, DIAMOND, separate initial partition
  vs full pipeline). This is an extra stress comparison. No re-use
  across inputs or arms. Include native pairs in Phy; in Seq use
  cross-species co-memberships. Do not interpret OF clusters as a
  substitute for Phy calls. Record raw coverage as well as scores.
- Estimate <16 GiB scratch, one CPU per generation or evaluation,
  at most two 4-CPU OrthoHMM jobs and one 4-CPU comparator job
  concurrently. Use non-overlapping slots on the shared host. No
  timing claims. The R541 deployment series has priority.

## Analysis fixed in advance

1. Compute full-sample and shared-48 native pair TP, FP, FN, TN,
   precision, recall, F1, FPR, FNR, coverage and the counts of
   retained, added, removed and lost pairs. For the shared set,
   restrict **both** truth and predictions to the 48 common taxa.
   Count one vote per seed and per context, not per pair. Primary
   contrast: recovery minus control at each size on the shared 48,
   with special attention to Phy, isolated-copy evidence and losses
   in precision. Also report recovery minus the same-mode comparator.
2. For every method, compare successive inputs on the shared 48.
   Estimate the 49 to 50 step minus the average of the 48 to 49
   and 50 to 51 steps. Also compute the corresponding difference
   for recovery effects vs control. This compares nearby increments,
   not a randomized intervention on a single code path. Adding a
   taxon can also change hits, alignments, trees and reconciliation.
   Do not call this an identified causal effect of any one switch.
3. Within Phy, trace all added pairs to within-source calls, intact
   complementary joins and isolated-copy joins. Report raw PPV per
   channel, label fractions and direct primary support. Do not
   infer efficacy in an inactive stratum. Inspect duplicated-founder
   and short-stem errors separately; distinguish a source error from
   false transfer across sources. Check group fragmentation, merging,
   singleton and call burdens, separately from pairwise truth.
4. Use 20,000 paired seed resamples, RNG 61129, central 95% intervals.
   Preserve dependence across nested sizes and modes. Report complete
   case denominators; if missing, also show per-attempt recall/F1
   with a failure counted as abstention. No zero precision imputation.
   Inactive channels and narrow intervals from repeated identical
   outcomes do not demonstrate noninferiority.
5. Report every measured loss and flag dF1 below -0.005 within a
   context. No promotion: the five main development endpoints, earlier
   held-out and transfer results, and the primary ranking definition
   are unchanged. Do not fit a new method against these outcomes.
   Compare to existing R466 stress and R699 evidence rather than
   pooling unrelated designs.
