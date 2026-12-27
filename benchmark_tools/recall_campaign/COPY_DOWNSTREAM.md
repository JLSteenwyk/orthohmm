# R791. From high-copy eligibility to reconciled pairs

This is an explanatory ablation on already evaluated histories. It
follows R785-R790. No selection, new default, independent confirmation
claim or use of reserved seeds. R704, R786, R788b and the first five
R706 histories are known. The additional co-memberships are mostly
non-orthologous in aggregate. Does downstream inference reject them?
The aim is to test one specific component, not optimize on this panel.

## Fixed design

- All eight histories in R702 at 50 and 51 taxa, where the broad
  branch applies naturally. Both modes and both recovery states.
  Retain R704 outputs for intact control and recovery. For the
  ablation set only `copy_split_min_size=0` in the indexed refinement
  operator. This is a research perturbation not a CLI setting. Keep
  the medium split and all other rules unchanged. Use the same
  unmodified e5c44d89 and 967f2b39 programs as R704 for each arm.
- Restore only the exact primary hit checkpoint from each R704 arm.
  Verify the input and graph hashes and refined partition against
  R786, including candidate, seed and merge products for Phy. Rebuild
  the secondary search if enabled. Use fresh MAFFT, FastTree,
  species tree inference, rooting and reconciliation. Do not pass
  labels into the inference process. Include an intact replay of the
  first case for both methods and modes. It must reproduce the R704
  scientific products before interpreting altered calls.
- Pair with the same history and arm. Report P, R, F1, calls,
  fragmentation and merging on both all taxa and the common 48.
  Decompose gained/lost TP and FP by the unchanged/added/removed/neither
  eligibility strata on common genes. Require agreement with R788b
  original-control and recovery intersections, R706 and R786.
  Distinguish a new candidate pair from a new predicted pair. Check
  the changed species guides, family sizes, tree counts and marker
  counts. No single component of this downstream response identifies
  an isolated gene tree, guide tree or reconciliation effect.
- Report differences as ablation minus intact within arm, and the
  interaction (difference of these contrasts, recovery minus control).
  At each size and scope separately average the paired changes across
  histories and give central 95% descriptive resampling intervals
  (20,000 common index draws, NumPy default_rng 61791). Never pool
  nested sizes as replicates. Show every failed case. Do not treat an
  abstention as evidence of better precision. Keep the R702 conventions
  for attempt summaries. If any arm fails, paired summaries are
  conditional on common successes with explicit denominators.
- Slurm, 4 physical cores, <=12 GiB per job, one active ablation job,
  fresh directories, 200 GiB free floor. Estimate <3 GiB increment
  using the original 298 MB for all 16 commands in R704-p0. Record
  resource use as checkpoint analysis only, not end-to-end timing.
  No extrapolation to the real QfO data: disabling this guard there
  can yield a candidate family of 3,399 genes (observed maximum 234).
