# R780. Does input representation affect the frozen results?

Post-selection robustness and implementation audit, not an additional
confirmation set or a method screen. Use all 80 existing R150/R152
cases as regenerated and checked in R725, **no new simulations**.
No selection, exclusions, parameter changes, promotion or reinterpretation
of R000 based on this test. Do not use any reserve histories.

## Why

Canonical assembly removes dependence on worker completion order.
R779 is a test of delivery of fixed arrays, not of unchanged biological
content in a different representation. Sequence order could affect
ties in candidate shortlists. Sorted gene identifiers in the simulation
contain a family label. They could affect graph node order even without
explicit annotation use. File order can affect guides or other choices.
Measure these effects for the same installed software with recovery
off and on. Do not interpret a difference between representations as
a change in species sampling or protein evolution.

## Trials

- Application f9409c9d from isolated R724, including its stock Leiden
  extension, MAFFT and FastTree. Generate commands with standalone_check
  for control and recovery, in both Seq and Phy. Test the control against
  R149/R151, recovery against R150/R152. This compares implementations
  on identical inputs, not different software as biological replicates.
- Use a separate empty output for each CLI execution. No scientific
  caching. Standard four-CPU reference per case, arm and mode and
  repeat on one CPU (identical inputs). Keep the four threads per
  worker request, clipped by the CLI CPU budget; set numerical thread
  limits to the actual budget. Require identical scientific files,
  not just equal scores, for these two runs. Log every discrepancy.
- Also run at four CPUs on: (i) records reversed within each FASTA,
  (ii) gene IDs replaced by G and the first 16 hex digits of
  SHA256("R780:gene:" + original), (iii) file stems replaced by S
  and the analogous "R780:taxon:" construction. These are **separate**
  one-factor changes. Record each name map, verify bijectivity, original
  sequence content, intended record order and gene-to-species incidence.
  Do not pass any mapping or truth file as input to the application.
- 80 cases x 2 modes x 2 arms x 5 representations = 1,600 trials.
  Slurm on the local host, four physical cores per job, at most two
  jobs concurrently in this panel. Process histories by index, matching
  indices across the 70 and ten panels for batching only. Distinct seeds
  remain distinct units. Require 200 GiB free before additional trials.
  Record elapsed, CPU and peak-process memory. This is **not** a
  performance comparison with any of the timing panels. Preserve failures
  and successful runs separately.

## Readback and criteria

1. Check program inventory and input digests. Map calls and groups
   back to the original labels before scoring. Use cross-species
   within-group pairs for Seq and the native pair file for Phy.
   Require agreement of the four-CPU reference on groups, calls and
   TP/FP/FN with the previous score files. Check raw output identity
   separately. Changes in serialization are not biological differences.
2. Compare primary directed hits with scores, edges with weights,
   candidate families where applicable, final memberships and pair
   sets after removing identifier and row-order differences. Distinguish
   pair-set changes from P/R/F1 changes and precision from recall. Classify
   losses and additions against exact simulation truth. Do not drop a
   run for changing results. Show attempted, complete, and paired
   denominators and any software failures. A failure is not a precision
   of zero.
3. For each condition, summarize recovery minus control across
   representations; also estimate the change in that contrast relative
   to the same case's unchanged four-CPU input. Average conditions
   equally within each seed before summaries over seeds. Do not pool
   the ten- and five-history studies. Use the same 20,000 paired
   resamples of seeds for all modes and representations within a study
   (NumPy default_rng, 61780, 61781 for the two panels, central 95%).
   Show the largest absolute shifts per case and flag any lost
   precision or decline in F1 greater than 0.5 percentage points.
   The latter is a descriptive warning, not a relaxed acceptance rule.
4. Interpret exact CPU reruns separately from input permutations. A
   result for a fixed permutation or unchanged case set does not prove
   invariance to every order, platform or software build. Retain the
   earlier biological assessments, including all precision losses.
