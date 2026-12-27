# OrthoHMM2 recall: compact evidence check

Run from the top of the extracted directory. The only third-party
requirement is NumPy. The reference environment is CPython 3.10.13
with NumPy 2.2.6. No access to the raw studies or software builds is
needed. GNU sha256sum is optional. The audit does not write tables.

```sh
sha256sum -c SHA256SUMS --quiet
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B benchmark_tools/recall_campaign/portable_audit.py
```

Look in `benchmark_tools/recall_campaign/`:

- **Which method?** R138 (commit 967f2b39) adds the optional
  `--family_recovery` stage to Seq or Phy, with no change of defaults.
  Compare the complete recovery and control panels. The earlier
  historical panel is a separate reference, not the control. R135
  is the selected research projection and R222 links it to the
  eight independent production runs. R492 contains direct score
  readbacks. R493 gives changes, means, ranks and Pareto membership.
  R648 tests the original point gates and lists unmet targets.
- **What changed?** R649 links overlapping evidence to prediction
  stages; R531 examines all 16 module combinations per mode. R678
  and R679 check conditional upper bounds, not new predictions.
  R701 reconstructs the support for reported Phy pairs. Reference
  labels cover only a subset of additional QfO calls. Unlabelled
  calls are neither confirmed positives nor false positives.
  R710b gives within-pillar transfer counts for the same channels.
- **How robust?** R166 and R654 use simulation seeds as units.
  R672 traces raw misses. R669 resamples reference families on
  three endpoints; R670 describes overlaps among 10 configurations.
  R695 checks the stability of the aggregate comparisons in 20,000
  matched draws and 343 single-unit omissions. This varies family
  composition for OrthoBench, SwissTrees and Three Kingdoms while
  holding VGNC and TreeFam-A fixed. The intervals are conditional,
  not uncertainty estimates for the entire benchmark population.
  R158 and R510 test transfer to yeast and partial synteny data.
  The check verifies point estimates for these external studies,
  not their raw inputs or all confidence limits.
- **Where did time go?** R712 links diagnostic evidence to inclusive
  timers from R711. A timer can appear on multiple rows. Do not
  sum across rows.
  Worker duration is distinct from CPU time and elapsed time. The
  second search and family-stage fraction within one command is not
  the paired overhead measured in R179.
- **What did it cost?** R179 compares recovery and control within
  each fresh timing block. R613 gives separate historical comparisons
  against OrthoFinder 3.1.5. Do not treat the two timing panels as
  one randomized experiment. R713 checks drift for the unchanged
  baseline between those panels. R658 checks installation
  repeatability only, not timings.
- **Which files?** R696 lists the matched inputs and scientific
  product fingerprints. R697 links them to the original scores and
  timings. With the actual proteomes use `standalone_check.py --help`
  from that directory to print a fresh-run recipe or compare new
  output files. This separate step is not performed by the audit.

This is a curated **derived-data** packet. It verifies reported
arithmetic, stage and overlap accounting, selected resampling
analyses, identities recorded in receipts, and resource contrasts.
It cannot show that the archived FASTA, predictions or host logs
were correct or recreate them. Independent reproduction from source
requires the full research branch, the frozen application, benchmark
inputs and reference panels. Plain counts do not necessarily
reproduce weighted, smoothed or macro-averaged benchmark scores.
Precision did not decrease on the five development endpoints but
declined in some transfer and stress tests. Neither a generalized
noninferiority claim nor a change of defaults follows.
