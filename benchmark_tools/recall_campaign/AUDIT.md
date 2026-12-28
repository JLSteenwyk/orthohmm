# OrthoHMM2 recall: compact evidence check

Run from the top of the extracted directory. The only third-party
requirement for the arithmetic check is NumPy. The reference environment is
CPython 3.10.13 with NumPy 2.2.6. No access to the raw studies or
software builds is needed. GNU sha256sum is optional. The audit does not write tables.

```sh
sha256sum -c SHA256SUMS --quiet
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B benchmark_tools/recall_campaign/portable_audit.py
```

To rebuild the figures and data tables, see
`manuscript/orthohmm2_recovery/README.md` in this export. This separate
step requires additional Python packages and licensed Arial fonts. The
release includes the layout code, historical tables and reviewed family
example. It excludes the private manuscript, raw datasets and fonts.

Look in `benchmark_tools/recall_campaign/`:

- **Where to start?** Read the short study overview in README.md,
  then REPORT.md for the results and limitations.
  The audit regenerates its summary tables in memory and checks
  the rendered cells. REPRODUCE.md covers full-scale analyses; its
  references to the research branch extend beyond this packet.
- **Can the labels be checked independently?** R826-R829 identify
  the input reference files, raw readbacks and comparisons.
  The audit checks the 64 logged results and all 4,116 eligible
  family count vectors, including 70 OrthoBench, 18 SwissTrees
  and 255 BUSCO units in each of 12 configurations. The additional
  four YGOB rows are aggregate checks. R828 tests the identity of
  official QfO reference relationships, not just their counts.
  This packet can verify the arithmetic of these reports without
  raw data. To run the direct score reader on matched prediction
  files and references, follow REPRODUCE.md section 5. Reference,
  input and prediction files are not included.
- **Which method?** R138 (commit 967f2b39) adds the optional
  `--family_recovery` stage to Seq or Phy, with no change of defaults.
  Compare the complete recovery and control panels. The earlier
  historical panel is a separate reference, not the control. R135
  is the selected research projection and R222 links it to the
  eight independent production runs. R492 contains direct score
  readbacks. R493 gives changes, means, ranks and Pareto membership.
  R648 tests the original point gates and lists unmet targets.
- **Did the later build reproduce the scientific files?** R977 verifies
  the eight completed comparisons and the study schedule against R222
  and R696. It checks the compact receipts, not the raw scientific files.
  Include the two QfO Seq failures (R708, R767) when interpreting success.
- **Did startup costs persist?** R978 checks the nine fresh CLI
  observations on four proteomes, including their order and scientific
  outputs against R179. It recomputes all 17 sets of paired ratios,
  including the two recovery stages, from the R615 records. No
  OrthoFinder measurement enters this comparison.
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
  R942 combines up to two such omissions per endpoint; R943
  verifies both scenarios from family counts, against the R695
  single omissions and an independent count of joint contrasts.
  R1004 measures how often all endpoint safeguards hold in
  the same draws. R1005 reconstructs every change of sign, rank
  decision and joint condition from the family tables and seed.
  These are conditional comparisons of fixed outputs.
  R158 and R510 test transfer to yeast and partial synteny data.
  The check verifies point estimates for these external studies,
  not their raw inputs or all confidence limits.
- **Could larger families or stronger reciprocal evidence help?**
  R928 checks the one-guide alternative, the screen's workload
  and paired comparisons on exposed nested histories. R932
  distinguishes errors in direct matches from those induced by
  joining two families, with and without additional witnesses.
- **Why does recall differ from full OrthoFinder?** R729 locates
  the two Phy methods' shared and exclusive calls on positives
  with respect to the original OrthoHMM2 pipeline. R730 separates
  raw counts from changes on the weighted recall scale. The
  total rows must reproduce both control and comparator contrasts
  and the recorded intervals on the three resampled references.
- **Where did precision fall?** R902_contrasts compares recovery
  against the same execution mode without it. Interval endpoints
  apply to paired changes, not absolute scores. Missing intervals
  are not zeros. Rows share seeds, scopes and inputs; do not pool
  them. R902 preserves all estimates and corrects the historical R719
  YGOB Phy product label to membership (R158, R662 and R827).
  R720a records family-level changes; R720b breaks changes
  in precision and recall into contributions from added and lost
  calls. Its union columns assume retaining every control call, a
  diagnostic calculation rather than an executable method. R721
  examines composition of scored functional subsets. FAS samples
  are unmatched. GO, EC and FAS are not F1 benchmarks.
- **Which subsets?** R732 links the OrthoBench labels and two
  examples to their records. R733 repeats the weighted comparison
  after each single-family omission and reports exact family wins,
  losses and ties. R734 records the scored subsets of each of the
  ten QfO submissions. R735 checks the counts and score arithmetic
  against the external and recovery panels. The overlap unit is
  one pair scored on the same metric, relative to recovery Phy.
  Attribution is conditional on those subsets. Only R734 reads
  raw function scores, not the portable export. Its binding field
  distinguishes execution receipts from later checksums and
  retrospective file readback.
- **Which positive pairs are difficult?** R737_census reports
  all and cross-species observations; the matched table adds
  counts across units with the same (a_n,b_n) denominators per
  unit. R738_contrasts compares a = stratum with b = reference.
  "raw" pools cross-species positives; the two matched rows
  separately average within labels and species pairs. In these rows
  a_n and b_n are the TOTAL observations contributing to that
  contrast; a_only and b_only count unmatched units, not pairs.
  The gain is recovery minus control and vs_peer refers to
  OrthoFinder-Phy. All gaps are a minus b on the fraction scale.
  Control graph strata are not independent traits. R739 checks
  sequence lengths, and R740 calculates optimistic F1 limits for
  adding selected cross-species positives without introducing
  errors, not a new method. The compact audit also checks the
  R304 simulated truncation contrasts and R310 leader opportunity
  calculations. R310 unrecovered includes all remaining FN, not
  just eligible ones.
- **Can another target or cutoff suffice?** R834b tallies misses by
  available search direction. R839-R840 retain only certified
  assignment counts, not individual search slots. R842-R844 check
  the score limits under DIRECT_LIMITS.md. The portable reader
  recomputes all selected score prefixes from the per-unit additions
  and verifies the precision constraints; it does not rerun the
  maximum matching or prove prefix optimality without the full
  evidence. See second_slots.py, direct_contacts.py and direct_prefix.py
  in the research branch for the original algorithms.
- **What can disjoint groups represent?** GROUP_CONSTRAINTS.md
  specifies a post-selection calculation, not a prediction rule.
  R867_units counts eligible labels and negatives inside a connected
  component. R870_verified records capacity checks against original
  labels for the certificates summarized in R867_profiles. Use the
  research driver group_witnesses.py for that source-dependent step.
  The ZIP checks the compact totals, reconstructs the R869 limits and
  compares per-unit forced and observed decisions (R868/R871). It
  does not redistribute gene IDs or independently regenerate witnesses.
  Under GROUP_FEASIBILITY.md, R874 uses labels to construct examples,
  R875 rechecks every unit count, protection rule and limit. These are
  neither method scores nor extra arms used to rank tools.
  R876 varies which other endpoints' true calls are preserved;
  R877 reports the increment and interaction of requiring both.
  The VGNC, SwissTrees and TreeFam-A obligation masks use bits
  1, 2 and 4. Counts on mixed paths are not additive.
- **Where did time go in profile setup?** R864_inventory checks 11
  matrices per file. R865 rechecks the input, matrix and order grids,
  then separately links historical kernel CPU to each R711 instrumented
  parent. Do not add this subset to pipeline times or compare across
  the two timing windows.
- **Which alternatives?** R645 lists the source screens and
  objective envelopes; R646 distinguishes post-selection exploratory
  projections from a production choice. R906..908 check the actual
  cost of higher recall and F1 with and without each point guard.
  The independent reader uses all 136 complete score files, not the
  11 conditional projections. The original R645/R646 workflow needs
  both score and screen files from the full research branch.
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

## Expansion and guide controls

The audit recomputes contrasts using compact counts. It does not
realign marker or family sequences. Allow several minutes for the
100,000 paired draws on each endpoint with family-level references.

- R659-R665 identify the original and expanded input families,
  species guides and exchanged guides. Native means the actual list
  of ortholog pairs, not the within-group closure. R756 records
  independently reconstructed pair keys by hash and scores the
  two policy controls. R757 recomputes family and guide terms using
  the same policy; the first and last terms account for the actual
  root and satellite rules. Only the delivered arms are predictions.
- R747a and R747b link the native and accession-mapped files by
  ordered gene inventory, distinct pair counts and the sorted encoded
  pair set. The audit checks these receipts and all three official
  R666b point scores against R662. It does not run Nextflow. R748
  reports the combined family and policy contribution and the guide
  contribution. R757 splits out the policy changes; the family and
  guide terms in these two decompositions are not interchangeable.
- R758 stores one row per unique vector of paired family counts with
  its multiplicity. S/J are the seed and provisional expanded groups.
  A/B use original families and C/D use expanded families, with
  original guides for A/C and expanded guides for B/D. Lowercase
  a-d are the matched root policy. RS/RP are opt-in recovery and
  OS/OP are OrthoFinder 3.1.5, sequence-only and full, respectively.
  The audit checks point scores before resampling families with
  replacement. Sampling a profile with probability proportional to
  its count is equivalent to sampling individual reference units.
  R759 uses PCG64 seed 61130. Limits labelled adjusted cover 48
  quantities within an endpoint, not model selection or all studies.
  SwissTrees intervals use unrounded smoothed axes; its point scores
  use the published eight-decimal convention. No family interval
  for the pooled TreeFam-A labels or VGNC.
- R760 marker and clade masks index the same ordered tips on both
  trees. R761 intersects the tip sets, removes duplicate or trivial
  splits, and recalculates shared clades and unrooted splits.
  In R762-R763 the coverage of a relationship is the smaller count
  across both tips and both guides. Union, turnover and gain refer
  to all cross-species predictions (use each study just once; values
  repeat across its endpoints). Positive and false-positive counts
  use each reference's distinct scoring rule. A change in a
  pair-weighted count is not a macro score or phylogenetic support.
- R773 follows the union of native calls in original Phy, expanded
  Phy and expanded Phy with recovery. Original calls are classified
  by root containment. The other two use R700's actual evidence
  classes. Directions count primary significant hits only. For
  the three arms respectively, add 1, 2 and 4 to the mask for
  a scored observation. No record is imputed for a missing score.
  R774 contrasts the first two arms and then the last two. Within
  each, use the mean of scored pairs also submitted by the other
  method. For each subset exclusive to one submission, multiply
  its difference from this mean by its share of that arm's scored
  sample. Subtract terms for lost subsets. Add the difference of
  the two retained means (not zero for the FAS subsamples).
  Terms add to the change in raw means, not rounded displayed
  differences. This accounting does not test causality.
- R776 links the additional directed hits in R053 to their R327
  copy and to the second search in R769b. R777 groups additions
  by a direct significant HMM hit in the primary search, a direct
  hit in the second search only, or neither. This is pair-level
  evidence, not the evidence that linked the families. The audit
  checks counts and receipt identities against R711 and both
  denominators against R700/R774. It does not regenerate hits.

- R1020 compares R1019 against R699/R700. Collapsing single-copy
  and tree-based high-confidence pairs must reproduce **all**
  TP, FP and unlabelled counts by transition after summing over
  primary-match directions. The two arms must retain the same
  single-copy calls. Validate the three QfO denominators separately.
  Do not sum across overlapping references. The portable check
  starts from counts; reconstruction from nodes needs the trees'
  recorded events, reported groups and candidate assignments
  ([protocol](PAIR_ORIGINS.md)).

## Optional: regenerate 80 synthetic test cases

This is separate from the compact audit. Start in the extracted
directory with a fresh, whitespace-free output location. Use a
dedicated CPython 3.10.13 environment for generation. The source
revision, simulator inputs and package versions are recorded by
the generator. In addition to the six packages in the original
manifests, ETE3 imports `six`; install the version used in the
original environment explicitly.

```sh
git clone https://github.com/AADavin/Zombi.git Zombi_publication_candidate
git -C Zombi_publication_candidate switch --detach 8db13ee4ba007f46c17f38586d31e5aa617c1647
python -m pip install Pyvolve==1.1.0 biopython==1.86 ete3==3.1.3 six==1.16.0 networkx==2.8.8 numpy==2.2.6 scipy==1.15.3
TOOLS=benchmark_tools/recall_campaign
export PYTHONHASHSEED=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B "$TOOLS/simulate_check.py" final replay70 --generate Zombi_publication_candidate --workers 2
python -B "$TOOLS/simulate_check.py" additional_large replay10 --generate Zombi_publication_candidate --workers 2
```

The generator refuses to overwrite a panel. Omit `--generate` and its
argument to check an existing one **at its generation location**.
Compare every FASTA byte and the full canonical JSON labels against
R714. For direct histories, verify the family-length file against
its size and digest, then express only its absolute location as a
relative filename before hashing. The original path-dependent hashes
remain in confirmation_design. The recipe materializes a common
template but launches only the listed 40 + 10 runs. The 30 derived
conditions share parent histories; these are not 80 independent
evolutionary replicates.

Example: after generation, switch to the frozen application environment
(R138, Python 3.10.13, MAFFT 7.525, FastTree 2.2.0 double precision; see
the research branch's REPRODUCE.md for dependencies). From the same
working directory, with four cores and unused output paths:

```sh
TOOLS=benchmark_tools/recall_campaign
export OMP_NUM_THREADS=4 NUMBA_NUM_THREADS=4 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir replayPhy
python -m orthohmm replay70/prepared/divergent_turnover_73261205/input -o replayPhy -c 4 \
  --threads_per_worker 4 --accuracy_profile high_sensitivity --clustering leiden \
  --cpm_resolution 0.1 --search_result_order canonical --stop infer --phylogeny reconcile \
  --species_tree_mode infer --aligner mafft --tree_builder FastTree \
  --phylogeny_candidates satellite_v2 --phylogeny_root_rule species_overlap \
  --phylogeny_pair_rule positive_paralogy --species_tree_rooting min_variance \
  --family_recovery --metrics_json replayPhy_metrics.json
python -B "$TOOLS/synthetic_pairs.py" final replay70 73261205 divergent_turnover recovery phy replayPhy
```

The Phy target is 1,527 TP, 0 FP, 1,455 FN. For Seq omit the options
from `--phylogeny` through `--species_tree_rooting min_variance`
but retain `--family_recovery`, change output paths and use `seq`
for the check. The Seq target is 1,391 TP, 146 FP, 1,591 FN.
These checks use the regenerated labels and species assignments;
they also compare the SHA-256 of the sorted set of unordered
cross-species gene pairs with R716b. Seq projects all cross-species
pairs in an orthogroup. Phy uses native pairs, not group closure.
Use arm `original` for e5c44d89 without recovery or `orthofinder`
for OrthoFinder 3.1.5 (supply the directory containing Results_*).
A different predicted pair set is reported, not silently discarded.
R717 separately replays both modes of this case using the R540
wheel; R716b re-scores stored outputs, not 480 fresh runs.

R725 regenerated the same 80 cases in a clean environment with the
seven declared simulation packages, including six. R726 used four
of those inputs in both modes with an independent installation of
the release01 source (f9409c9d) using the ordinary Leiden wheel.
The eight results matched their R150 or R152 counterparts. The
audit compares inputs, prediction digests and scores, not a new
installation. R723b_inventory.tsv and R724_inventory.tsv record
the two isolated Python environments.

The R745 table is a compact coverage audit. The three rows per
freeze count successful and skipped invocations in each additional
suite. Coverage accumulates over the rows, not over releases. The
last row adds selected tests run with Numba JIT disabled and may
repeat tests from the first row. The offline verifier checks
filenames, file hashes, line denominators and cumulative counts
against the frozen manifests and test tables. It does not rerun
the application tests or measure coverage of C or C++ code.

## Optional: regenerate nested 48-51-taxon histories

This stress panel is separate from the 70+10 cases. It tests a sampling
boundary after method selection. It is not a representative frequency
estimate for proteomes in general. See [BROAD_PROTOCOL.md](BROAD_PROTOCOL.md).
The 32 inputs comprise eight independent species histories with four
nested taxon panels each. A single panel contains 24 single-founder
loci without bursts, 12 with bursts and 24 two-founder loci.
Each founder in the latter has its own burst. Truth comes from the
generating histories, **not** from the species tree inferred by a
method under test.

Use a fresh CPython 3.10.13 environment as in R750_inventory.tsv.
This recipe does not require Zombi, OrthoHMM, a scheduler, the data
archive or an Internet connection after installing its dependencies.
Run from the top of the packet or the research checkout.

```sh
python -m pip install Pyvolve==1.1.0 biopython==1.86 ete3==3.1.3 six==1.16.0 networkx==2.8.8 numpy==2.2.6 scipy==1.15.3 DendroPy==5.0.8
TOOLS=benchmark_tools/recall_campaign
export PYTHONHASHSEED=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B "$TOOLS/dense_cases.py" regenerated 73265301
```

This generates all four sizes for one seed. Run once for each
seed 73265301 through 73265308, using the same parent directory.
The generator checks the species tree, locus histories and original
truth documents (including the hash of every FASTA) against
R703_studies.tsv. It refuses to replace an existing seed directory.
R702_plan.tsv specifies execution order for the separate prediction
jobs. R751 regenerates inputs, **not** predictions. The 48 species of
the smallest input are held fixed in the shared-species comparison.
Adding a taxon may change inference on shared proteins even when
the input sequences and true relationships are unchanged.

To check predictions, R752 reads original inference files in
the R750 clean environment. With the regenerated input hierarchy
and a corresponding fresh CLI output directory, run for example:

```sh
python -B "$TOOLS/dense_pairs.py" regenerated 73265301 48 recovery phy fresh-output
```

Replace the seed, taxon count, arm (`control`, `recovery` or `of`)
and mode (`seq` or `phy`) as needed. Use the matching output
directory, not its input folder. For OrthoFinder v3.1.5 use the
`-o` directory from a single fresh run, `-t 4 -a 4 -S diamond`,
adding `-og --no-fix-files` only for Seq. For OrthoHMM2 use
the R138 settings with four CPUs, omitting `--family_recovery`
only for the control. Both the full and common-taxon counts are
checked against R706, including a digest of remapped pairs.
R753 checks the complete inventory. This comparison does not
require a rerun of any other method or reassign an observed
prediction difference to one source of variation.

### Distinguishing labels, product and software effects

The portable audit now recomputes R883, R885 and R887 across the
three output definitions in PRODUCT_PATHS.md, without changing
the scoring labels. R744 checks four completed installed-package
postsearch replays and, separately, all three QfO exclusions.
R837a+b are partial observations, not eligible pairs. R889b lists
each numerical discrepancy. R784 recomputes the R780 representation
contrasts and uncertainty by history. R888 verifies the first
different field in fixed reporting order against archived product
fingerprints. This ordering is descriptive, not a causal model.
The original 70 and additional ten cases are not pooled.

In [the tie-switch experiment](TIE_EXPOSURE.md), R898 reads
1,280 attempts, including 480 unchanged calls against the archived
R783 runs. Check the offsets in both directions. Counts in REPORT
are not pooled. "Restored" means an exact match of the whole
pair set, not a match of scores. No optimization of label order.

### Which QfO pairs depend on copy-number refinement?

The complete e5c44d89 Phy factorial does not use recovery. The
"observed" arm leaves both split operations in place. "no_medium"
and "no_large" disable the indicated split; "neither" disables
both. See [COPY_QFO.md](COPY_QFO.md) for the registered limits
on tree reuse and interpretation.

- R795 counts all candidate trees and the fresh work required on
  the original primary graph. R797, R798 and R799 describe the
  intervened runs. The control is the verified R661 replay.
- R800 counts TP, FP and FN at successive levels. "candidate" is
  **not** a reported prediction: it relates every eligible pair in
  the same candidate. "events" uses the gene tree. "root_only" also
  requires the same root group. Only "delivered" includes the final
  constraint on proposed mergers. Read the flows as transitions
  among eligible candidate populations, not as a nested sequence
  of subsets across interventions.
- R801 checks all four layers, the original assignments, the
  matched contrasts, the two order-averaged effects and their sum,
  and the difference of effects between the two orders. SwissTrees
  uses 100,000 shared resamples of its 18 units for this diagnostic.
  No such intervals apply to a single pooled TreeFam-A unit or
  the VGNC pair list. These are development interventions, not
  additional competitors, independent confirmations or estimates
  of the prevalence of such families in other datasets.

### Two-copy assignment and error margins

- R933..936: COPY_PHASE checks two-copy exchanges against the
  simultaneous constraints on both copies. R936 recomputes the
  counts, weighted rates and intervals. The two label-informed
  opportunities are not predictions.
- R973..975: RECOVERY_MARGIN.md; R974 holds both denominators fixed.
  The two placement orders refer to the named rate only. The F1
  columns are scores at those placements, not F1 thresholds. R975
  verifies every crossing or exhaustion with exact fractions and
  capacity constraints. Neither additions nor labels are rewritten.

### Whole components, tied representatives and receipt checks

- R911 and R912 rerun the support-policy upper limits and a separate
  enumeration. R916 checks the full-family substitution contrasts.
  Do not pool the one-guide and two-guide effects.
- R951, R954 and R955 account for scored and unassessed changes with
  reciprocal witnesses. The optimistic R954 rows depend on the
  reference labels. No label-informed rule was implemented.
- R967 checks the amount of additional work and its effects without
  reusing any changed scores. R972 joins the orders and unrooted tree
  comparisons to both sets of sham and intervention results. The
  repeated arms are not independent histories.
- R947 and R958 use only blocks one through four of the two cost
  comparisons. Warmups are retained but do not contribute. The
  readings refer to the ranking step and separate elapsed and CPU
  times, not the command as a whole.

- R989 enumerates all seven eligible history classes from R729,
  scored in the original units. R990 compares R739 cells with R729
  histories and R730 recall masses. Three Kingdoms uses 255 individual
  checks against R720a/R668 before the pooled comparison. The tests
  also cover 32 limits from existing studies, not 32 new methods.
  Both checks use the observed R493 panel, not a fitted predictor.
  Ranks are recalculated after replacing one entry at a time.

### Early separations and later conflicts

- R993 matches original histories, scored positive relationships,
  family weights and the verified QfO totals for each of the four
  copy policies. The donor estimates have a different guide protocol.
- R997 recomputes the balances of all three proposal treatments
  against R938 including the assessed intersections and per-unit
  changes. The envelope is an exclusion bound, not an operating
  point. The SwissTrees family intervals do not represent uncertainty
  over alternative rules. See PARTITION_PATHS.md and UNAVOIDABLE.md.
- R1002 checks all counts by unit and joins support origins to the
  earlier R995 tiered graph. A true proposal in closure is an
  opportunity, not a new validated prediction. The rule for further
  consideration was supported only. R1001 includes every scoring
  unit even when a particular category was empty.

### Software and biological inputs

- R1021 identifies the four source snapshots and their offline
  installation checks. Run `source_package.py` with a separate
  application Git checkout to build the ZIP or verify its members.
- R1025 checks the 130 design memberships (118 files and twelve
  nested occurrences) against R696 for all 24 products, binds the
  prepared Three Kingdoms SonicParanoid prediction and distinguishes
  the changed UniProt source from the archived FASTA. This does
  not redownload anything. To reconstruct from copies of the source
  files, see REPRODUCE.md section 16 and `input_replay.py`. The
  historical Three Kingdoms Xenopus file is required. The yeast
  preparation additionally needs Biopython; the arithmetic audit
  does not. No inference or source downloads are bundled.

### Fixed-prediction transfer checks

- R1013, R1014 compare exact and similarity-based overlap on the
  corrected QfO input. Mask changes in R1015 affect scoring only.
  R1016 checks all 30 score rows, ten transition records and the
  full-case contrasts with R158 and R180. It reproduces the
  60 paired estimates, including the 20,000-draw intervals, from
  10,250 anonymous unit references to 3,086 count profiles. Profile
  equality does not imply a shared history. The two screen strata
  sum to the full counts; the two exact-match exclusions do not.
  See YEAST_EXPOSURE.md and REPRODUCE.md section 13.
- R1028 compares the whole-pair categories in R1027 with the
  independently recorded R1015 per-pillar transitions. Recalculate
  both terms in the precision change with rational arithmetic.
  Only their decimal representations are rounded for output.
  These are post hoc counts, not new intervals or classifiers.

### Later build and measurement definitions

- R998 ties the R959 checks, the cumulative R960 suite receipts,
  the R961 source list and the two new R962 CLI products to the
  earlier R179 scientific hashes. It cannot check new raw data.
- R1034-R1035 reproduce the measurement sensitivity and per-gene
  arithmetic from the anonymous R1033 and R1037 tables. The first
  three article exclusions describe a failed initial parsing rule.
  Seven split records were joined and verified before analysis.
  See REPRODUCE.md section 18 to repeat the raw readbacks.
- R1040 checks paired gene transitions against the intersections
  in both outputs of each mode. R1041 verifies the four score
  changes from those intersections and resamples whole references.
  Only the original files can confirm the identities underlying
  the anonymous transitions.

### Optional: check separately retained outputs

The compact archive does not include the full scientific outputs.
See REPRODUCE.md section 8 before restoring the linked files.
Check the 99 copies and the separate R815 directory with
`python -B storage_check.py --check /restored/benchmarks/work`.
For the additional 48 diagnostic tables use
`python -B ablation_archive.py --check /restored/benchmarks/work/recall_20261225/results`.
Only verification of the alternative compressed representation
needs the external zstd program. Use the original relative paths
and regular files. No transfer of private absolute links is needed.
Use the same commands for the remaining 77 derived files, changing
the script name to `feature_archive.py` and the compressed root to
`compressed-features-20261228`.
