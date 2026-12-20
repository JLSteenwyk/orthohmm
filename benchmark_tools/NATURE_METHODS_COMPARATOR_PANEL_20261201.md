# Nature Methods Comparator Panel

Reference: [Emms et al., Nature Methods 23, 1327-1333 (2026)](https://doi.org/10.1038/s41592-026-03126-6),
including the [Figure 2 correction](https://doi.org/10.1038/s41592-026-03238-z).
The publisher's Supplementary Information and Supplementary Data 1 are staged
under `benchmarks/work/nature_methods_panel_20261201/oriented-sources/`.
The workbook SHA-256 is
`0493e077312cb333aa1de13646a9792128fbe40f7d0c70a448e058d1ea5e20c2`.

## Manuscript Scope

Add Broccoli and Hieranoid 2 to the eight existing configurations. Prioritize
OrthoBench and QfO; Three Kingdoms remains supplementary. Keep
OrthoFinder-Seq (the v3.1.5 pre-phylogeny MCL checkpoint) and
OrthoFinder-Phy (the full v3.1.5 pipeline) as the only local OrthoFinder
configurations. Do not run the original OrthoHMM on full benchmark datasets;
retain its existing small-dataset runtime comparison in Supplementary Figure S2.
The catalogue below documents coverage, not a queue of additional runs.

## Matched Runs

| Dataset | Pinned input set | Broccoli Slurm job | Hieranoid 2 Slurm job and guide source |
| --- | --- | --- | --- |
| OrthoBench | Reacquired Open OrthoBench, 12 FASTAs byte-identical to the retained OrthoFinder comparison | 24580, steps 1-3 | 24590, four completed nodes; retry 24601, same rooted OrthoFinder 3.1.5 tree |
| QfO | Corrected 2020_04 staging manifest, 78 FASTAs and 984,137 proteins | 24584, completed steps 1-2; 24599, steps 3-4 and native cross-species pairs | 24592, 82397, 86729, then 91874; same tree supplied to corrected QfO FastOMA (from OrthoFinder) |
| Three Kingdoms | All 12 FASTAs verified against the retained Three Kingdoms OrthoFinder receipt | 24583, steps 1-3 | 24591, tree supplied to the matched Three Kingdoms FastOMA run |

| Dataset | Broccoli scoring | Hieranoid 2 scoring |
| --- | --- | --- |
| OrthoBench | `broccoli-orthobench-ob12/scored-overlap-v2.json` | 24602 (replaces 24595) |
| QfO | 24600 (replaces 24597) | 91875 (replaces 24598, 82398 and 86730) |
| Three Kingdoms | 24594 | 24596 |

### Native settings and output formats

- Broccoli tag v1.2 (`f5667d7`, banner v1.1) used the DIAMOND and FastTree
  paths in each run's `command.txt`. The executables at those paths report
  DIAMOND 2.1.11 and FastTree 2.2.0 double precision. Both 12-proteome
  runs used 16 workers for steps 1-3. In `dir_step3/orthologous_groups.txt`
  each group name precedes a tab and its space-separated protein IDs.
  Only the delimiter and header were changed for group scoring. QfO used
  24 workers for steps 1-2 and eight for steps 3-4 with `-not_same_sp`.
  Its `dir_step4/orthologous_pairs.txt` contains two tab-separated IDs
  per row. No group-to-pair expansion was applied to Broccoli on QfO.
- Hieranoid 2.0 (`a4e2066`) used local `multi` mode, clade consensus,
  legacy BLAST 2.2.18, first-pass cutoff 40 and InParanoid prediction,
  with no outgroup and nonmatching sequences retained. Both 12-proteome
  runs used 12 workers; QfO used 24 query partitions. Each guide was
  supplied, not inferred by Hieranoid. In `<node>.expandedGroups.txt` a
  colon separates the group ID from comma-separated members. Descendant
  references are resolved before restoring protein IDs. Only root groups
  are used for OrthoBench and Three Kingdoms; the QfO export uses pairs
  across the two daughter clades at each node, never the root clique.

### Validation and recovery

Group assessments use [the distinct co-membership scorer](score_matched_comparator_groups.py).
It reproduces all eight retained rows for F1, precision and recall on each
group benchmark. At OrthoBench's weighted RefOG scale it counts a direct
pair at most once per eligible reference family and retains the same
family-specific low-certainty exclusions. For Three Kingdoms it counts each
pair at most once in the fixed BUSCO reference universe. Neither scoring rule
takes a transitive closure of the predicted groups.

Broccoli OrthoBench job 24580 completed native inference (GNU time exit 0),
but its original partition-only scoring gate returned exit 3 on 385 proteins
with overlapping memberships. The native groups were retained and rescored
without disambiguating memberships: F1 0.6732203746100561, precision
0.6563361122639265, recall 0.6909962703606697. No inference retry was needed.
The scoring receipt binds the inputs, source, predictions and baseline readback.

Broccoli Three Kingdoms job 24583 and scoring job 24594 both completed with
exit 0. The native output includes 16,842 groups, with 352,610 of 443,217
input proteins grouped and 880 proteins in more than one group. A separate
marker-neighbor audit reproduced 7,124 true positives, 9 false positives,
and 228 false negatives after hashing all 25 receipt sources. The validated
scores in `scores-broccoli-ThreeKingdoms.json` are F1 0.983638246461857,
precision 0.9987382587971401, and recall 0.9689880304678999.

The QfO jobs use [the matched-pair assessor](assess_matched_comparator_qfo.py),
which checks the native input manifest, records duplicate-pair accounting,
records per-proteome and species-pair coverage after deduplication, requires
zero mapping loss, and checks the six frozen assessments and their
aggregations. Only validated scores enter the manuscript draft.

Broccoli QfO job 24584 passed all 78 pinned FASTAs to its first step, which
collapsed within-proteome k-mer components to 930,271 representatives. The
step-1 representative FASTAs and saved original-ID mapping account for
all 984,137 input proteins exactly once, including 53,866 nonrepresentatives
assigned to another protein from the same proteome. Step 4 expands these
IDs when exporting native cross-species pairs. Representative count is not
the submission's ortholog coverage; the pair assessor measures that separately.

During step 3, the kernel killed four Python workers under job 24584's
96 GiB cgroup limit. Only 74 of 78 paralog extract files appeared, and the
pool waited without making progress. The original kernel records were saved
as `broccoli-qfo2020/slurm-job-24584-oom.log`. Job 24584 and its unstarted scorer
24597 were canceled. Retry 24599 starts at step 3 with eight workers and a
144 GiB limit, using the same source, dependencies, verified inputs and
biological parameters. It verifies all expected phylome batches and hashes
the copied completed stage 1-2 outputs in `broccoli-qfo2020-r2`; it does not
reuse any partial network output. Assessment 24600 depends on retry success.
Hieranoid 2 QfO initially waited for the retry and its own Three Kingdoms
predecessor. On December 5, the Broccoli retry and Hieranoid OrthoBench were
complete, and the Threadripper had about 405 GiB available memory and 15-29%
idle CPU. The remaining Three Kingdoms dependency was removed for QfO job
24592. The two Hieranoid runs have independent work directories and inputs;
their scoring dependencies remain unchanged. No unrelated jobs were stopped.
Readback from the running QfO job verified all 78 frozen FASTA hashes and
matched every staged sequence and reversible ID to its original record
(984,137 proteins).
These recovery resources are not part of the matched timing panel.

Job 24592 had 71 validated nodes on December 12. Only completed nodes
with groups spanning the daughter clades were counted. No score was
inferred from those nodes. Slurm declined an in-place wall-time extension.
The launcher accepts `HIERANOID_BLAST_THREADS` for a new allocation; its
default remains 1. The quotient of allocated CPUs and BLAST threads is
the number of native query partitions. Preserve the original 24 partitions
on QfO because the second pass builds a separate hit database per partition.
For example, 96 allocated CPUs and four threads per BLAST process retain
24 partitions. Never resume from a partially written node.

Two checks preceded any use of threaded BLAST in recovery. Job 77880 took
24 queries (zero-based offset 37, stride 11,700) from the 280,710 records
in `Node23/Node25.fa` and searched that database with both native BLAST
parameter sets. The default and `-a 4` produced byte-identical parser
output for both passes (1,268 and 27,753 rows, respectively). Native smoke
test 77908 repeated the three-proteome job 24593 with the same two query
partitions and four BLAST threads per worker. All 18 comparison and group
files matched byte for byte, as did the restored 38 root groups. Both runs
yielded 160 distinct LCA pairs (sorted TSV SHA-256
`86dca03e43a0a520e1e46cf02b3e9245ff8b5a6bb05c230688aa179ef417a103`).
These controls test the specific samples, not speed or general equivalence.

Job 24592 reached its seven-day wall limit during Node22. Slurm canceled
the unstarted scorer 24598. The original logs and partial node remain in
`hieranoid-qfo2020`; `hieranoid-qfo-24592.log` records the timeout.
The retry 82397 uses a separate directory (`hieranoid-qfo2020-r2`), a
21-day allocation, 160 GiB of RAM, and 72 CPUs (24 query partitions,
three threads per BLAST process). Native smoke test 82393 with three threads
per worker passed the same comparison with 24593: all 18 files were identical,
and the 160 LCA pairs had the same digest. Reverification of all 704 scoring
environment records passed; all 984,137 accessions in the input map have
distinct entries in the frozen QfO mapping. This input check does not
establish predicted pair coverage. The six remaining nodes in postorder are
Node22, Node18, Node10, Node9, Node5 and Root. The retry repeats Node22
from its inputs, not the interrupted search, and uses the same guide,
proteomes, consensus procedure and matching thresholds. Scorer 82398
depends on successful native completion, with output directed to
`assessment-hieranoid-qfo2020-r2`.

Restaging in 82397 reproduced the 78 FASTA digests and all 984,137 staged
sequences and ID mappings. The copy log `resumed-nodes.sha256.tsv` (SHA-256
`06a8c4e2471592f466fb6475a5d32fc7a27abc3955516180da98a35c824177a3`)
covers 1,339 files totaling 114,787,586,552 bytes from the 71 completed nodes.
No files were imported from the interrupted Node22. Its regenerated leaf
input matched byte for byte. The regenerated Node23 input had identical
ID-to-sequence mappings for all 283,868 records but 19,423 changed positions.
Hieranoid appends ungrouped sequences by iterating over Perl hash keys, then
assigns queries by position modulo the worker count. Thus the number of
partitions was preserved, not the exact assignments. The retry computes
the entire node anew; it does not combine hits across attempts.

Both cross-daughter searches completed before the timeout in 24592, making
a check against 82397 possible. Across 24 workers per direction, all
3,568,032 hits from the leaf to Node23 were identical after sorting.
From Node23 to the leaf, the same 53,080 queries returned hits, but 270
had a different best score or set of best hits. Of the 6,595,414 query-hit
pairs common to both outputs, 11 differed in score before filtering.
The two attempts differed in both query ordering and BLAST thread count;
this comparison does not isolate a thread effect.

As a diagnostic, filtering at 40 bits, 50% span and 25% segment coverage
on both sequences retained 150,411 forward hits in 24592 and 150,433 in
82397; the 149,450 shared hits had identical scores. Following the native
`inparanoid.pl` rule, missing reverse scores were set to 40 and directional
scores averaged and rounded to the nearest integer (ties up). Among
reciprocal maxima including ties, 4,175 pairs were identical in both runs,
eight occurred only in 24592 and five only in 82397. These are candidate
matches before in-paralog assignment, not final ortholog pairs or QfO scores.

The 75 completed nodes from 82397 passed the independent check against
1,001,821 InParanoid SQL rows, including all 127,256 residual group aliases.
At Node5, however, 64 identifiers in `Node6.fa` and `Node9.fa` represented
different sequences. Hieranoid concatenates internal node labels with
integer group numbers. For example, Node6 group 111 and Node61 group 11
both become `Node6111`. The second search pass loads the two FASTAs into a
single ID-indexed hash, so a later record can overwrite the earlier one.
Jobs 82397 and 82398 were canceled on December 16. Their files were
preserved. No Node5 result from this attempt entered scoring. The new
duplicate-ID check rejected this node but passed all 75 completed QfO
nodes and all 11 nodes on each of OrthoBench and Three Kingdoms.

Retry 86729 in `hieranoid-qfo2020-r3` pads only internal labels that are
numeric prefixes of other labels (Node01 through Node07). This preserves
the original topology, branches and leaf names. The resume adapter accepts
only that exact relabeling and excludes changed nodes and their ancestors
from reuse. The retry repeats Node03, Node02, Node04, Node01, Node07,
Node06, Node05 and Root. The 78 input digests and all 984,137 staged
protein IDs and sequences were rechecked against the original inputs.
The BLAST partition count, three threads per worker, native settings and
runtime locks are unchanged.

The new run verified 1,307 copied files (205,556,925,185 bytes) from the
69 unchanged nodes. The SHA-256 of `resumed-nodes.sha256.tsv` is
`9d92e90997c162ed37ed88d23b179c1399b41d46dbeabd079b7ed46dc7b51ac7`.
A second check rehashed the 479 text, consensus and SQL files against both
copies. The six rerun nodes below Node05 and Root reproduced all 7,237
groups by resolved protein membership. At Node05, the 19,745 Node06 and
369,120 Node9 records matched their previous sequences after accounting for
label changes. The number of shared search IDs fell from 64 to zero.

Job 86729 completed Node05. All 420,609 groups at the 76 completed nodes
matched 1,016,321 native SQL rows. Both root input FASTAs had distinct
identifiers, but the shared Node05 BLAST index took about 10.5 seconds
to build. Workers 2, 3 and 4 failed after Hieranoid's fixed ten-second
wait. Their completion markers existed even though the second search pass
was missing. The worker logs, three fatal BLAST messages and per-comparison
timings were retained. Jobs 86729 and 86730 were canceled on December 17.
The original timing logs confirmed both passes in all four directions for
every worker at each completed node on all three datasets.

The staged local master now completes `formatdb` once per shared database
and checks the index files before launching workers. Each expected worker
output must be nonempty before merging. Export requires the exact pass
counts and rejects fatal search errors. The new control 91856 (32 passes)
and root-only restart control 91860 (16 passes) reproduced the original
38 root groups and 160 LCA pairs from 24593. Retry 91874 repeats only Root
in `hieranoid-qfo2020-r4` with the same 24 partitions and three BLAST
threads per worker. The four large search files per completed node remain
in the previous run rather than being duplicated; FASTAs, group and SQL
files are verified on copy. An independent read of both directories matched
all 1,136 copied files (7,453,688,122 bytes) to their digests in
`resumed-nodes.sha256.tsv` (SHA-256
`feea04132badb29a5a8c17953fc78924ce4f911076b29ca3ac0b44073e0fc03d`).
The guide was byte-identical, and only Root remained in the work list.
Job 91874 and scorer 91875 both exited 0 on December 18. The two root
inputs matched the previous attempt at all 388,425 identifiers and
sequences. Both databases were ready before any of the 24 workers
started searching. The root completed all 192 required search passes
(24 workers, four comparisons, two passes each). Its 3,581 groups
alone would not be a valid source of QfO ortholog pairs.

The [independent SQL audit](audit_hieranoid_assignments.py) read 1,024,341
records at all 77 nodes, recovering 424,190 groups with 136,993 descendant
references. The postorder SQL SHA-256 was
`1c8d68852976b183aef4d86c063d44238dc697dda66fd2ba60e0869054a7dfaa`.
All 10,411,881 cross-daughter pairs matched the original LCA export.
There were no duplicates or unmapped accessions. These pairs covered
648,991 of 984,137 proteins, all 78 species and all 3,003 species pairs.
All 15 assessment tasks and 14 metric artifacts were rechecked against
`assessment-hieranoid-qfo2020-r4/scores.json`.

| Hieranoid 2 QfO endpoint | F1 or conditional mean | Precision | Recall |
| --- | ---: | ---: | ---: |
| VGNC | 0.9755524714422975 | 0.99755469193485 | 0.9544998746553021 |
| SwissTrees | 0.7855394019682044 | 0.94596041 | 0.67163924 |
| TreeFam-A (supporting) | 0.7366391959851526 | 0.94023677 | 0.6055206 |
| EC | 0.94138262 | | |
| GO | 0.46447735 | | |
| FAS | 0.7433173574858927 | | |

Retry 24599 and assessment 24600 completed with exit 0. Native step 4 used
`-not_same_sp` and exported 14,902,457 pair rows. Deduplication removed 3,549
rows; all 14,898,908 unique pairs mapped to QfO accessions, covering 703,498
proteins and all 3,003 species pairs. The 15 successful workflow tasks, 14
metric file records, and pair hashes were reverified. The complete receipt
is `assessment-broccoli-qfo2020-r2/scores.json`.
Its recorded assessor source hash matches the file at commit `f3a4310f`;
the later descendant-group handling affects only Hieranoid 2.

| Broccoli QfO endpoint | F1 or conditional mean | Precision | Recall |
| --- | ---: | ---: | ---: |
| VGNC | 0.9776633027910315 | 0.9881358825537726 | 0.9674103785409878 |
| SwissTrees | 0.8222439175053979 | 0.93323647 | 0.73484647 |
| TreeFam-A (supporting) | 0.7804074985288788 | 0.94614579 | 0.66407936 |
| EC | 0.9168731 | | |
| GO | 0.46598368 | | |
| FAS | 0.678240534162174 | | |

Hieranoid 2 OrthoBench job 24590 completed Node1, Node7, Node9, and Node8,
then stopped advancing at Node6 after an alignment was rejected by BioPerl.
The saved legacy MUSCLE 3.8.31 alignment contains binary bytes, but all
three input proteins contain standard residues (27,097, 34,270, and 35,991
residues). Neither a live worker nor an OOM event was present at diagnosis.
MAFFT 7.525 in memory-saving mode realigned this group into 36,020 columns
without changing any unaligned sequence or ID. The launcher now uses this
fallback only for groups with a sequence longer than 32,767 residues and
checks residue and ID preservation before consensus. Other groups still use
MUSCLE. The patched worker reports hard summarization failures to the master.
Retry 24601 restages the same FASTAs and tree and uses the validated,
hash-verified outputs of the four complete nodes only. Node6 and all
remaining nodes are computed in a separate directory; 24602 scores the
complete result. Jobs 24590 and 24595 were canceled and their logs retained.
The other Hieranoid 2 runs used the same long-group fallback.

Retry 24601 completed Node6. Its 17,698 groups include 1,775 references to
groups at lower guide-tree nodes, even in the native `expandedGroups` file.
The adapter resolves these using the matching native descendant group only.
It rejects ambiguous references, missing descendant output, and duplicate
or out-of-clade members after expansion. All observed Node6 references
resolved to the verified staged protein IDs. The QfO adapter uses the same
expansion before restricting pairs to the two daughter clades at their LCA.
The node validation log records the number of descendant references resolved.

OrthoBench retry 24601 and scorer 24602 completed with exit 0. The 11
validated nodes resolve 23,441 descendant references; the 6,343 nonoverlapping
root groups cover 111,549 of 251,378 input proteins. The original partition
scorer reproduced the weighted metrics on all 70 RefOGs, and all 107 source
hashes were reverified. `scores-hieranoid-OrthoBench-r2.json` records F1
0.5964835914258495, precision 0.7683460498557374, and recall
0.4874512485655858. This group score uses validated root groups only; QfO
uses the separate LCA pair projection.

Hieranoid 2 Three Kingdoms inference 24591 and scoring 24596 both exited
successfully. Readback matched all 443,217 staged sequences and original
IDs across the 12 frozen proteomes. The 11 nodes resolved 11,497 descendant
references. The 3,866 nonoverlapping root groups cover 113,840 proteins,
including 1,917 of 2,035 reference markers. Rechecking all 25 source hashes
and independently counting marker neighbors reproduced 6,804 true positives,
zero false positives and 548 false negatives within the BUSCO reference
universe. `scores-hieranoid-ThreeKingdoms.json` records F1 0.9612884995761515,
precision 1.0 and recall 0.9254624591947769. This is supplementary marker
co-membership, not a genome-wide estimate of precision.

### Independent check of Hieranoid assignments

The [native audit](audit_hieranoid_assignments.py) reconstructs the members
of each representative from the named daughter in each InParanoid SQL row.
Unused representatives carry forward. This reconstruction does not use the
aliases in the expanded files. Every reconstructed group must match the
scoring adapter's expansion, with each staged ID accounted for at the root.
For QfO, the audit additionally checks the raw pair stream against both
daughter lists before any duplicate removal.

The audit reproduced 141,425 groups across all 11 OrthoBench nodes from
326,334 SQL records, and 87,185 groups across all 11 Three Kingdoms nodes
from 358,347 records. These are counts across the hierarchy, not root group
counts. It verified all 160 pairs in each of the three smoke runs (24593,
77908 and 82393). To check the completed runs from the research root:

```sh
r=benchmarks/work/nature_methods_panel_20261201
python -m benchmark_tools.audit_hieranoid_assignments "$r/hieranoid-orthobench-r2"
python -m benchmark_tools.audit_hieranoid_assignments "$r/hieranoid-three-kingdoms"
python -m benchmark_tools.audit_hieranoid_assignments "$r/hieranoid-qfo2020-r4" \
  --raw-pairs "$r/assessment-hieranoid-qfo2020-r4/native.tsv"
```

## Complete comparison, December 19

The [portable snapshot](results/matched_comparator_panel_final_20261219/ledger.json)
contains all six validated outcomes and the Slurm recovery history.
Its compressed receipts retain the original SHA-256 hashes of the uncompressed
JSON. Absolute paths inside the receipts describe provenance, not files
required to regenerate the figures. The [endpoint table](results/matched_comparator_panel_final_20261219/review_endpoint_scores.tsv)
contains 80 values. The [F1 tables](results/matched_comparator_panel_final_20261219/benchmark_precision_recall_f1.tsv)
also report precision and recall. The [frontiers](results/matched_comparator_panel_final_20261219/pareto_membership.tsv)
include all ten configurations for all five sets of objectives. OrthoHMM2-Phy
and OrthoFinder-Phy are nondominated on OrthoBench, VGNC and SwissTrees F1
together; only OrthoFinder-Phy is nondominated on VGNC and SwissTrees alone.

The [December 12 snapshot](results/matched_comparator_panel_20261212/ledger.json)
preserves the interim comparison. Its 74 measured values did not change.
The final table adds six Hieranoid 2 QfO endpoints. Readback from Google
Docs and the 10-page PDF verified all 50 editable table rows on pages 3-5.
The pages containing Figures 4 and S2 rendered identically to the previous
export. No timing points were added.

To regenerate the draft without Slurm or the raw predictions, install the
plotting dependencies (NumPy, Matplotlib and pypubfigs), make Arial regular
and bold available to Matplotlib, or set `ORTHOHMM_ARIAL_DIR` to their directory,
and run from the research root:

```sh
review=manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201
python -m pip show matplotlib numpy pypubfigs
python "$review/build_hmm_frontier_manuscript.py" \
  --snapshot manuscript/hmm_frontier_20261020/assets_v4/analysis.json \
  --matched-ledger benchmark_tools/results/matched_comparator_panel_final_20261219/ledger.json \
  --require-terminal --output matched-final
```

Plots use [Matplotlib](https://doi.org/10.1109/MCSE.2007.55) and the
[ggpubfigs](https://doi.org/10.1128/MRA.00871-21) palettes via pypubfigs.
To regenerate the portable ledger from the local runs, use `--portable`
with a new destination directory. Preserve previous snapshots.

### Illustrated revision of the complete comparison

The [Iris](https://github.com/JLSteenwyk/iris/tree/6ebb910c2b8489feefc3a2595ca6272424cf40ef)
revision uses the same frozen data. To build Figures 1, 2, 3, 5 and S1 without
Slurm or access to the original runs, use Python 3.10 or later, with Arial
regular, italic and bold available, and a new output directory:

```sh
review=manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201
python "$review/build_iris_figures.py" --output matched-illustrated
python -m pytest -q tests/test_iris_manuscript_figures.py tests/test_matched_comparator_figures.py
```

The builder requires the validated ledger, the pinned analysis and both
example records. It checks the Pareto sets and both regenerated score tables
against the archive. The output includes 500 pt wide PDFs, editable SVGs,
450 dpi PNGs, captions, alt text, score tables and a checksum manifest.
Rendering used NumPy 2.2.6, Matplotlib 3.10.8 and pypubfigs 1.1.3
(palettes from Steenwyk and Rokas, 2021, cited above). The earlier builder
remains available for the version without the organism illustrations.

- **Figure 1.** Family0022538 illustrates the inference, not accuracy.
  The four proteins share one sequence-based group. The retained gene tree
  places a duplication above two speciation nodes, each defining one
  two-protein root group and one high-confidence pair. None belongs to any
  of the 70 scored RefOGs. Bars encode amino acid counts. The 46 blue runs
  locate residues in the 463-column alignment, matched to input IDs by
  exact ungapped sequence. Branch lengths and species outlines are schematic.
  The original AI-assisted vector drawings use the input taxon labels and
  anatomical references from [Smithsonian NEMESIS](https://invasions.si.edu/nemesis/species_summary/159113)
  and [WormAtlas](https://wormatlas.cropsci.illinois.edu/hermaphrodite/introduction/mainframe.htm).
  No specimen images or measurements were inferred from those references.
- **Figure 2C.** RefOG049 is a scored illustration of a precision-recall
  trade-off, not a representative sample or a separate accuracy test.
  All ten reference proteins are eligible. An 8 + 2 split recovers
  28 + 1 of 45 pairs without extras. The other prediction includes all ten
  plus one additional protein, recovering 45 pairs and adding ten. These are
  unweighted counts, distinct from the weighted summaries in panels A and B.
- **Figures 3, 5 and S1.** Wide labeled rows avoid covering observations
  with insets. A ring marks a nondominated point in its labeled view;
  frontiers are computed on all ten methods, never on a zoomed subset.
  Differences use unrounded F1. Separate counts beside the conditional
  means distinguish the EC and GO assessments from the eligible FAS pool.
  The heatmap prints all 80 values and separates the two types of endpoint.

On the original research host only, the small JSON examples can be
recovered independently from the retained runs using Biopython:

```sh
python -m benchmark_tools.extract_orthohmm2_figure_family family-check.json
python -m benchmark_tools.extract_orthohmm2_figure_family --reference reference-check.json
cmp family-check.json "$review/Family0022538.json"
cmp reference-check.json "$review/RefOG049.json"
```

Both comparisons passed. At placement width (176.39 mm), Iris
`skills/iris/scripts/preflight.py` with the general profile, panel letters,
captions, alt text, source checks and `--vision` reported no fixes.
The proofs used embedded Arial with body text at least 8 pt. The color,
grayscale and simulated color-vision proofs were inspected. PDF geometry
was checked against the example records and tabulated scores; the final
10-page Google Docs export retained all 50 editable table rows and rendered
pages 3-5, 7 and 10 identically to the previous complete comparison.
The checks are not a human reader study or journal approval. Review the
intended venue's artwork and disclosure policies before submission.

### Supplementary figures S2-S6

S1 is unchanged from the illustrated revision. Rebuild the remaining five
figures with the same environment and Arial fonts, without the raw runs:

```sh
review=manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201
python "$review/build_iris_supplement.py" --output illustrated-supplement
python -m pytest -q tests/test_iris_supplement.py
```

The export includes PDFs, SVGs, PNGs, captions, alt text, eight numerical
tables and checksums. Fixed inputs are checked before plotting. Use a new
output path. All differences are calculated before rounding.

- **S2.** `generation_repeats.tsv` is the unchanged nine-row
  `assets_speed/runs.tsv` from the December 1 timing archive. All fields
  matched the successful runs in `timing.json`. Ratios divide the original
  median by the corresponding configuration median within each panel.
  These are not large-dataset or single-tenant timings.
- **S3.** The [paired analysis](results/orthobench_paired_uncertainty_20260916.json)
  supplies the two phylogenetic predictions' 70 sets of TP, FP, FN and
  reference size. Weight counts by 1/(size - 1) before computing aggregate
  ratios. The builder reproduces the 20,000 paired multinomial resamples
  (seed 20260916) and checks the nominal percentile limits. These are not
  multiplicity-adjusted or post-selection intervals. RefOGs may share
  evolutionary histories and prediction errors. Leave-one-out estimates
  omit one family's contribution for both tools without rerunning inference.
  RefOG025 was the only omission that reversed the F1 ranking. Source
  readback found the 13 reference proteins in a group of 13 versus 61,
  respectively (13 x 48 extra pairs for OrthoFinder-Phy). No group was
  removed from the main scores.
- **S4.** The ten differences compare Phy minus Seq within each tool and
  reference. The diagram uses the four proteins from Figure 1. Lines in
  the Seq illustration expand group membership across species. They do
  not imply that sequence-only mode inferred a gene tree.
- **S5.** Use the complete September factorial experiments on
  [OrthoBench](results/ORTHOBENCH_FACTORIAL_INTERPRETATION_20260916.md)
  and [corrected SwissTrees](results/QFO_CORRECTED_FACTORIAL_COMPLETE_20260919.md),
  not the incomplete October repeat. The 12 simple effects on each
  benchmark match the same off/on cell keys. Bootstrap units are reference
  families. Adjustment retains the original 36 and 42 tests, respectively,
  including nondisplayed metrics and the two SwissTrees interactions.
  The initial HMM search is present in all cells. The sequence and full
  configurations match the frozen F1 scores within rounding of SwissTrees
  precision and recall. Neither benchmark is an independent validation set.
- **S6.** [The coverage audit](measure_iris_qfo_coverage.py) streamed both
  endpoints of each of the ten retained QfO pair files, verifying SHA-256,
  row count, accession membership and distinct species. It counted each
  protein once per configuration. All 780 proteome counts, input hashes
  and ten pair hashes are in `qfo_pair_coverage.json`. The overall percentage
  uses all 984,137 proteins, not the mean of 78 percentages. Similarity
  denominators are still method-specific (Figure 5). On the source host,
  rerun `python -m benchmark_tools.measure_iris_qfo_coverage coverage-check.json`
  and `cmp coverage-check.json "$review/qfo_pair_coverage.json"`.

Iris preflight of all five PDFs at 176.39 mm with the general profile
passed 161 checks. Printed text, point geometry, scale, grayscale and
color-vision proofs were reviewed. The native 14-page document retained
five editable tables and eleven images. Pages 1-9 were pixel-identical to
the earlier 10-page export; each new or revised supplement occupies one
page with its caption.

## Live assessment

To prepare the expanded figure and table inputs, run from the research root:

```sh
run=benchmarks/work/nature_methods_panel_20261201
review=manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201
python -m benchmark_tools.snapshot_matched_comparator_ledger "$run" "$run/figure-ledger.json"
python "$review/build_hmm_frontier_manuscript.py" \
  --snapshot manuscript/hmm_frontier_20261020/assets_v4/analysis.json \
  --matched-ledger "$run/figure-ledger.json" --output "$run/figure-preview"
```

The ledger records native and scoring job identities. An unfinished or
unvalidated cell remains pending and renders as NA, never zero. Each
point-estimate frontier only includes methods with values for all its
objectives. For the final handoff, require six verified outcomes; add an
explicit reason and recovery history for any terminal unavailable result,
and pass `--require-terminal` to the figure builder. The tracked snapshot
is byte-identical to the data previously rendered in the figure draft. It
preserves the timing evidence even if a historical test source has changed
since the original run.
Use the generated precision/recall/F1 TSV for the editable Google Docs
tables and `matched_figure_captions.json` for the replacement captions of
Figures 2, 3, 5, and S1. Caption counts and frontier membership come from the
same export as the figures. Keep the shared-host resource and
original-generation timing figures intact.

[Broccoli's additional dataset launcher](run_broccoli_benchmark.sh) verifies
input copies against the existing benchmark receipts. The two new jobs run
after the OrthoBench attempt, without changing its files. The
[Hieranoid launcher](run_hieranoid_benchmark.sh) uses the upstream 2.0 source
at `a4e2066`, local workers, MUSCLE 3.8.31 and legacy BLAST 2.2.18. All
three benchmark jobs are gated on the successful three-species native smoke
job 24593. The launcher records the environment, both guide versions and the
reversible ID map. Staging gives
tree internals unique labels but preserves topology, and rewrites only FASTA
headers so sequence bytes remain unchanged. The guides are supplied inputs,
not independent Hieranoid tree inferences.

Final input readback matched the pinned FASTA hashes for both tools and
verified one-to-one restoration of every staged ID, in order, with identical
sequences on OrthoBench (251,378), QfO (984,137) and Three Kingdoms (443,217).
All three guide and configuration checksums matched.

Keep predictions unpublished until scored with the same references and
metrics. Broccoli can report overlapping groups for chimeric proteins;
validate overlap before applying a partition-only scorer. QfO must use
Broccoli's native pair output and Hieranoid pairs resolved at the species'
guide-tree LCA, not the transitive closure of root groups. Match all QfO
accessions to the retained mapping before scoring.

## OrthoBench

The corrected figure and workbook contain 14 configurations. Every workbook
sheet names 15 species, including Mnemiopsis leidyi, Nematostella vectensis and
Trichoplax adhaerens, none of which are in our 12-proteome scoring inputs.
Treat the published runs as a distinct panel. Projection to the shared species
would not undo the effects of adding those species during inference. Also do
not mix the paper's reported scores with the existing Open OrthoBench scorer.

| Paper configuration | Status for the matched 12-proteome comparison |
| --- | --- |
| OF3_Align_ST | Not in scope. Our OrthoFinder-Phy does not use a supplied species tree. |
| OF3_DB | Not in scope. DendroBLAST infers gene trees and is distinct from OrthoFinder-Seq. |
| OF3_Linear | Not in scope. Relevant to a separate incremental species-addition comparison. |
| OF2_Align_ST | Not in scope. |
| OF2_DB | Not in scope. The queued v2.5.5 job (Slurm 24581) was canceled. |
| Broccoli | Upstream v1.2 tag (`f5667d7`, banner v1.1), job 24580 with validated overlap rescoring. |
| OrthoHMM | No full accuracy run. The existing small-dataset timing comparison is retained. |
| Hieranoid | Hieranoid 2 (`a4e2066`), native legacy-BLAST configuration with supplied guide; retry 24601 scored by 24602. |
| OrthoMCL | Tool family represented by v1.4; reconcile version and workflow before asserting exact parity. |
| FastOMA | Tool family represented by v0.3.5; reconcile version, database and workflow. |
| ProteinOrtho | Tool family represented by v6.3.6; reconcile version and input sanitization. |
| SP_def | Default mode represented by SonicParanoid2 v2.0.9. |
| SP_fast | Not required for this expansion. |
| SP_sens | Not required for this expansion. |

Use our exact pinned inputs and the same scorer for the expanded local
comparison, preserving OrthoHMM2-Seq, OrthoHMM2-Phy, and both existing v3.1.5
outputs. Use the paper's 15-species inputs and seven metrics as a separately
labeled reproduction only after verifying FASTA and reference identities.
The settings above are the known method configurations, not inferred exact
versions or commands for the paper's runs.

The Broccoli pilot uses [the runner](run_nature_methods_orthobench.sh),
a separate output directory, 16 CPUs and 64 GiB on the Threadripper.
The runner records inputs, source and arguments. Broccoli
stops after orthogroup generation; its pair stage will be needed for QfO.
Native chimeric group overlap is checked before the partition-based scorer;
do not silently discard or merge memberships. Shared-host times are
diagnostic, not isolated runtime comparisons.

## QfO

Use our existing QfO 2020_04 inputs for the expanded manuscript comparison.
Figure 5 in the reference paper uses QfO 2022_02. The
[published 2022 FASTA archive with the updated zebrafish proteome](https://pmc.ncbi.nlm.nih.gov/articles/PMC11632614/#sec11)
is staging separately (download job 24582); it does not change the
manuscript's benchmark release or authorize extra OrthoFinder runs. A
separate 2022 comparison could use retained predictions from the
[QfO 2022 projects](https://orthology.benchmarkservice.org/proxy/projects/2022/).
Use official pairwise calls where provided, not all cross-species pairs from
phylogenetic orthogroups. Retain data identifiers and run the same assessments
on all methods; compare native elapsed time only for locally timed runs.

In addition to the two v3 arms, Figure 5 shows OrthoFinder2 (the QfO project
describes v2.5.5 MSA with BLAST), BBH, Domainoid+, FastOMA, Hieranoid 2,
InParanoid5, OMA HOGs, OrthoInspector, PANTHER all and LDO, PhylomeDB, RSD,
and SonicParanoid2 sensitive with and without the published graph-mode
variant. This is not the same set as the OrthoBench panel. Broccoli can be
added to the QfO comparison as an extra, not as a Figure 5 reproduction row.

Three Kingdoms remains a supplemental extension using the runnable local
configurations. It was not one of the paper's accuracy comparisons. The
paper's Ensembl scalability panel is a separate experiment; do not combine
its historical timings with our local timing series.
