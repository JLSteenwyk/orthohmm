# Reproducing the OrthoHMM2 recall study

The research scripts, scores and logs of decisions belong to
`research/recall-20261225`. The application and its tests belong to
`perf/recall-20261225`. Both are branches of JLSteenwyk/orthohmm.
Record the full revisions used. Branch tips may move. Do not install
the application from a research checkout.

Three different checks are possible:

1. Check the arithmetic and evidence links with only the compact tables.
2. Repeat prediction from specified FASTA files and compare the products.
3. Reconstruct raw scores, intermediate diagnostics and timing receipts
   on the archived study layout. This requires external inputs.

The first is not a substitute for either of the others. These instructions
use POSIX shells. Run examples from `benchmark_tools/recall_campaign` in
the research checkout unless otherwise specified.

## 1. Check published arithmetic

Use Python 3.10.13 and NumPy 2.2.6 for a reference replay. No OrthoHMM
installation is needed. The check reads tables; it never starts an inference.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B portable_audit.py
python -B audit_bundle.py --help
```

[AUDIT.md](AUDIT.md) gives the inventory and scope. The ZIP is a
deterministic export with its own SHA-256 manifest. The audit replays the
analysis and compares each reported cell, not just the file checksums.
The historical benchmark table and its source are in their original
positions within the packet. An error should stop the run. Do not
replace a target table with new results to make a check pass.

## 2. Reproduce predictions

### Software

| Role | Application commit |
| --- | --- |
| Canonical control, no recovery | `e5c44d897f46a50435c0d4aadfd3f2d2aee9dfdb` |
| Frozen optional method (R138) | `967f2b39a245eccf7f3b0a963c7071162ae4e53a` |
| Deployment build under equivalence test (R540) | `f9409c9d112710883f15335dc6853a5f55160ca8` |
| Subsequent consistency check (R961) | `508da156359b215bc2b35bc63097ddb2dacd809b` |

R138 is the source of the selected biological results. Do not infer that
a deployment or PyPI build reproduces it from the version number. Check
the products. R138 and R540 file inventories are in `R138_frozen.json`
and `R540_frozen.json`. The integrated method remains **optional** in
both Seq and Phy. Historical manuscript values are a third panel, not
the canonical control (see below).

Section 15 describes a source ZIP alternative to a full application
checkout. For a Git install, outside the research checkout, get the
frozen application at the exact commit. Use a separate checkout and
virtual environment per application revision.

```sh
git clone --single-branch --branch perf/recall-20261225 https://github.com/JLSteenwyk/orthohmm.git application
git -C application switch --detach 967f2b39a245eccf7f3b0a963c7071162ae4e53a
python3.10 -m venv env
. env/bin/activate
python -m pip install 'numpy==2.2.6' 'numba==0.65.0' 'llvmlite==0.47.0' 'igraph==1.0.0' 'leidenalg==0.11.0' 'dendropy==5.0.8'
python -m pip install './application[phylogeny]'
python -m pip check
python -m orthohmm --help
```

A C compiler and OpenMP are needed for native CPU kernels. For the
matched timings the native Leiden library was built for release, not
the stock wheel. Follow the **Optional Faster Leiden Build**
instructions in the application README; that build uses igraph 1.0.0,
libleidenalg 0.12.0 and leidenalg 0.11.0. Verify the loaded extension
against the frozen build when replaying locally. Phy needs MAFFT
7.525 and FastTree 2.2.0 (double precision) on PATH. Use CPU-only
execution. A different compiler, library or CPU can change binary
hashes; evidence of scientific equality must come from the products.
The archived wheel comparison in R657b/R658 tests only the stated
CPU profiles and histories on the same host.

For the additional clean-environment checkout, substitute
`f9409c9d112710883f15335dc6853a5f55160ca8` for the application
revision above and **do not** replace the stock Leiden extension.
R723b and R724 used two separate virtual environments without
system packages or PYTHONPATH. R723b_inventory.tsv and
R724_inventory.tsv include direct version pins and available package
hashes. R725 repeated the 70+10 simulation builds in AUDIT.md from
the portable packet. Their case receipts matched R715 byte for byte.
R726 tested both recovery modes on divergent and turnover 73261201,
turnover 73261301 and divergent_turnover 73261205 (four physical
cores). The eight scientific outputs and pair sets matched R150 or
R152. This tests installation on one host, not timing equivalence
or exact agreement of all Leiden builds.

### Inputs

`R696_inputs.tsv` lists expected filenames and SHA-256 digests, one
per proteome per design, including nested subsets. The 4/8/12 design
is nested by **file identity**, not the first files from an arbitrary
directory listing. Do not change sequence order, identifiers, line
wrapping or filenames. The research repository does not distribute
the proteomes. Public-source reconstruction and staging evidence is in
`benchmark_tools/results/`:

| Key | Proteomes | Proteins | Preparation record |
| --- | ---: | ---: | --- |
| ob4 | 4 | 73,266 | OrthoBench subset run 01, `../speed_campaign/profile_cli.py:inputs` |
| ob8 | 8 | 165,168 | OrthoBench subset run 03, same source |
| ob | 12 | 251,378 | Run 08; `orthobench_public_input_chain_20260929.json` |
| qfo | 78 | 984,137 | `QFO_CORRECTED_INPUTS_STAGED_20260918.md`, not earlier inputs |
| three | 12 | 443,217 | `three_kingdoms_sources_20260918.json`, `three_kingdoms_provider_reacquisition_20260928.json` |
| ygob | 16 | 83,404 | `ygob_validation_inputs_20260916.json`, `ygob_source_reacquisition_20260923.json` |

These records identify the historical source, not a guarantee that
providers still serve byte-identical files. Check the manifest before
investing in a new run. See section 16 for the offline reconstruction,
especially the single moving UniProt source in Three Kingdoms.

### Run and verify

With the chosen environment active and the application outside the
current directory, set `INPUT` to a directory containing exactly one
listed design and `RUN` to a **new** directory outside the inputs.
The following settings reproduce the main CPU thread limits. Use an
empty local temporary directory and cache per run.

```sh
export PYTHONHASHSEED=0 PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES='' NUMPY_MADVISE_HUGEPAGE=0
mkdir "$RUN"
python standalone_check.py ob4 seq recovery "$INPUT" "$RUN"
```

The last command **prints** the matching CPU allocation and command
line after checking every input byte. Review the application SHA and
the command. Create `out`, `tmp` and `cache` in the run directory and
set `TMPDIR` and `NUMBA_CACHE_DIR` to the absolute paths of the latter
two. Execute the printed command in an allocation with the listed
number of physical cores. Then run:

```sh
python standalone_check.py ob4 seq recovery "$INPUT" "$RUN" --verify
```

Use any key above, `seq` or `phy`, and `control` or `recovery`. Do not
reuse even a partial checkpoint. The control omits `--family_recovery`.
The common settings are high sensitivity, canonical ordering, Leiden
CPM 0.1, four threads per worker and `--stop infer`. Phy adds genuine
reconciliation with inferred species tree, minimum-variance species
root, MAFFT auto, FastTree, satellite_v2 candidate families,
gene trees rooted by minimizing duplications then losses,
species overlap for splitting groups at the species-tree root
and the positive-paralogy pair rule. With recovery, an alternative
midpoint root can retain group membership but change pairs. The
[method map](METHOD_MAP.md) links the search, graph, trees and
recovery decisions to the frozen application revision.
The receipt check is not a timer or a test of process affinity.

`R696_products.tsv` records a digest of the sorted input manifest, the
individual search, edge and group fingerprints, species tree, events
and native pair hashes, plus a rollup over the checked scientific files.
The rollup includes the hit arrays, aligned family FASTA files and
raw, rooted and reconciled trees where applicable. Phy recovery evidence
has its own digest. Logs, provenance timestamps and resource traces are
not scientific products. The check is deliberately byte-strict: a
mismatch requires investigation, not an automatic conclusion of changed
biology. Conversely, byte identity does not show that the method is
correct in nature.

`R697_links.tsv` cross-checks R696 against 36 timing rows (R179),
eight fresh confirmations (R222), 20 principal score rows (R492)
and four YGOB score rows (R158). YGOB linkage to R158 uses group
and gene totals, not an independent native-pair score. See R222
and R180 for detailed verification. An independent verification
of all 24 OrthoBench runs in blocks B and C matched the reference
products (R698, including 400,184 scientific files and the separate
recovery evidence where applicable). Only the nested timing panel
has matched, randomized or balanced comparisons at 32 cores.

### Interpreting failures

A fresh deployment, a replay starting at a saved search, and an
isolated scoring test are different procedures. Record each start
separately, including command, build, allocation, process exit
signal, stderr and last completed stage. Use a new output and cache
for any independent attempt. Do not suppress contradictory repeated
hits or substitute stored secondary scores. QfO requires particular
care: see [the observed discrepancies](REPORT.md#limits-of-reproducibility-on-the-largest-input).
Where the same intermediates are available, compare upstream hit,
edge and membership hashes before inferring a downstream problem.
R744 and R890b document post-search replays, not additional CLI
replicates. The separate [R891 protocol](LOOKUP_CHALLENGE.md)
is an experiment, not the method to use for the published results.

## 3. Regenerate and score synthetic tests

Follow the **Optional: regenerate 80 synthetic test cases** instructions
in [AUDIT.md](AUDIT.md) from a clean export, or from the top of this
research checkout. The seven dependencies listed there refer only to
the simulator. Use the distinct application environment in section 2
for inference. The generation path must not contain whitespace.
R714 checks raw R147/R148 receipts before making location-independent
targets. R715 regenerates only the two evaluated post-lock panels
from the exported recipe. R716b uses a separate text parser on 320
OrthoHMM2 and 160 OrthoFinder3 predictions with the regenerated labels.
R717 independently invokes the R540 CLI twice on one regenerated case.
The portable checker validates the recorded links; running it alone
neither regenerates data nor executes any methods.

## 4. Sampling stress test

For the independent eight-history 48-51 panel, follow the second
generation recipe in [AUDIT.md](AUDIT.md). The public entry point
`dense_cases.py` reconstructs the two-founder design independently
of the Slurm drivers using the same burst and sampling routines.
Use `regenerated/73265301/dense48_73265301/input` or the corresponding
seed and size. Protect the generated inputs: stage a separate copy in
each run's workspace. Do not supply the generating tree to either method.
Run each configuration from scratch.

The OrthoHMM2 command is the same four-core example as for the first
simulation panel, with the new input directory and fresh output.
Control = e5c44d89 without family recovery, recovery = 967f2b39 with it.
Use the Seq or Phy options for the corresponding configuration. For
OrthoFinder 3.1.5, run the two commands in separate workspaces with
new output directories and the same four physical cores:

```sh
orthofinder -f input -t 4 -a 4 -S diamond -o out
orthofinder -f input -t 4 -a 4 -S diamond -o out -og --no-fix-files
```

The first command is Phy. The second stops at the sequence-based
partition. Within each method, Phy scoring uses native ortholog
predictions, and Seq uses all cross-species pairs in each group.
OrthoFinder structural statistics use its Orthogroups.txt partition
in both analyses. They are not a measure of the root HOGs or a
substitute for native pairs. Repeatability of the original outputs
should not be presumed, particularly for full OrthoFinder. These
are stress tests at four cores, not part of the timing comparison.

## 5. Recalculate empirical scores from matched predictions

This is an optional check with real files, separate from the small
table-only audit. From this directory in the checkout or in the
extracted packet, use CPython 3.10.13 and NumPy 2.2.6. No application
installation or campaign environment is required. R826_sources.tsv
identifies each reference file by relative path, size and SHA-256.
Provide the appropriate reference directory for **one** study:

| Study | Input reference directory |
| --- | --- |
| ob | Open_Orthobench `BENCHMARKS/RefOGs`, with all 70 families and 11 low-certainty files |
| qfo | QfO webservice `reference_data/2020`, with mapping.json.gz, vgnc-orthologs.txt.gz and both ReconciledTrees files |
| three | Three Kingdoms BUSCO directory containing reference_orthogroups.txt |
| ygob | YGOB validation directory containing reference_groups.json |

For OrthoHMM2, set `INPUT` to the corresponding R696 FASTA directory,
`REF` to its reference directory and `RUN` to the run with the output
to check. For example, to verify the recovery Phy score on QfO:

```sh
python -B raw_score.py qfo OrthoHMM2-Phy recovery "$INPUT" "$REF" "$RUN/out"
```

Use `OrthoHMM2-Seq` for Seq and `control` for the same mode without
recovery. Do not use the nested ob4 or ob8 timing subsets here.
Use the exact matched comparator file (`PRED`) identified by study
and configuration in R667_inventory.tsv. For example:

```sh
python -B raw_score.py qfo OrthoFinder-Phy external "$INPUT" "$REF" "$PRED"
python -B raw_score.py qfo 'Hieranoid 2' external "$INPUT" "$REF" "$PRED_HIERANOID"
```

For QfO, these comparator files are the two-column **mapped pair
submissions**, not the tool's group file or the assessment output.
For Three Kingdoms and OrthoBench, use the indicated group file
and keep any naturally overlapping groups. The four YGOB checks
apply to OrthoHMM2 only. QfO verification ingests the full pair
inventories, including the 2.53 GB OrthoFinder-Seq file; use up to
16 GiB of RAM for that check. Do not submit private files anywhere.

Read the JSON result on standard output. The reader verifies input,
reference and **scored prediction file** hashes, not the whole
execution. Use the separate product checker above for the latter.
The R827 reader uses only the four scripts raw_score.py,
direct_groups.py, direct_qfo.py and standalone_check.py plus the
R667, R696 and R826 inventory tables. No predicted labels or TP/FP
columns from a previous scorer supply the reference data. The reader
checks exact files, not new predictions with different digests.
New output must be scored separately; do not replace the manifests.

The QfO reader parses the archived S and D relations directly from
the 2020 Darwin tables; it does not rerun tree reconciliation.
Within-species positives remain in denominators and only
cross-species calls are eligible. The VGNC calculation keeps the
ordered last label per protein and requires reciprocal occurrence of
the two symbols in the two species to penalize a cross-label call.
The reader is independent of the official QfO software; it does not
replace that software or constitute a new submission. It does not
calculate GO, EC or FAS scores. These are not F1 benchmarks.

## 6. Distinguish reruns from changes to input representation

Use the same 80 **already evaluated** simulated cases as in section
3. Do not alter the input archive or consume reserve seeds. The
[R780 protocol](REPRESENTATION_PROTOCOL.md) was fixed at e3e1df05.
The [input records](R781_inputs.tsv), [attempts](R782_attempts.tsv),
[product fingerprints](R783_artifacts.tsv) and [numeric readback](R783_scores.tsv)
are distinct records. R784 and R888 can be audited from the portable
packet without the original execution host.

For a new run use the R724 clean installation (application f9409c9d,
stock Leiden) and a separate, empty destination per case and arm.
The files in R725 are two-line FASTA records in ASCII, with one
unique identifier per record and one species per file. Reproduce
the exact one-factor transformations in representations.py before
running the same control and recovery commands in each mode:

1. Use the unmodified input with four CPUs, then with one. Set the
   numerical libraries' thread limits to the allocated CPU budget.
2. Use four CPUs for each of three more trials. Reverse the records
   within each file; alternatively change only gene identifiers;
   alternatively change only species filename stems. Do not combine
   changes. For each gene use G followed by the first 16 lowercase
   hexadecimal digits of SHA-256 on the UTF-8 string
   `R780:gene:<original>`. For a species use S, the prefix
   `R780:taxon:` and the original stem; retain the .fasta suffix.
3. Store the mapping outside the program inputs. Invert it and check
   exact species, sequence and record-order agreement after undoing
   each transformation. Score the restored gene names on the original
   truth. Compare raw scientific files for the CPU test. For the
   remaining tests compare pair sets, not bytes or rounded F1.
4. The in-place Slurm drivers were representations.py (R781),
   representation_runs.py (R782) and representation_scores.py (R783).
   Their command signatures and job IDs are recorded in the
   December 27 research log. They expect the sealed R724/R725 run
   layout. Do not reuse a local input path as a fresh output.
   representation_summary.py and representation_audit.py implement
   the paired comparisons; use portable_audit.py for a read-only
   verification. The first differing fingerprint in the fixed
   reporting order need not identify an independent cause.

R895..898: use the same installation, inputs and gene mapping.
The [switch definitions](TIE_EXPOSURE.md) are applied in tie_worker.py.
For each index i=0..9 use `tie_runs.py R896-p<i> SIGNATURE` (4 CPUs)
then `tie_scores.py R897-p<i> R896-p<i> SIGNATURE` (1 CPU). The
signature from tie_runs.signature() at execution was
`9d915d9856154e91f0391662c9f8ab7ef6638032c46ef6b82fcad4edf7da7984`.
Retain the BEST_CONFIG.json version in the execution snapshot
(07ac030f) for historical signatures and pinned inputs. Collect
attempts for R896 and scores, artifacts and distances for R897,
in shard order using other_reports.collect. tie_effects.run()
checks the records and generates the comparisons. Do not change
any gene outside the two specified decisions in a given input.

## 7. Regenerate the figures

See [the publication build](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/manuscript/orthohmm2_recovery/README.md)
in the research checkout or `manuscript/orthohmm2_recovery/README.md`
in the extracted evidence archive. Both include the historical layouts,
reviewed example, timings and compact results. Provide the plotting
environment and Arial locally. Neither the private manuscript nor font
files are in the archive. The main figures use the frozen R138 outputs,
not a post-selection ablation, prototype or re-labelled trial.

From this directory in the research repository, the Slurm check
`publication_replay.py RUN-all /absolute/path/to/masters` builds a
fresh packet, verifies its manifest, renders the plots and checks the
workbook from inside that export. Supply the same Python environment
as for the figure build and a new RUN label. The child processes use
neither the parent package search path nor the working plot directory.
The first argument names a new results directory within REC/results.
Run on one CPU with 8 GiB and a temporary budget of 0.2 GiB. Collect
`products` for dataset `all`. Record the exact source revision, as the
captions and tables change during preparation. Byte-identical rendering
is not expected across environments or font versions. See the separate
Iris and graphical checks in the publication build instructions.

With `--with-book`, include the supplementary PDF, full figure ZIP
and six additional verification files. This imports only matching
`iris/KEY/report.json` records after re-rendering, verifies each PDF
hash and rejects reports needing corrections. The program repeats
the figure, workbook, supplementary document and archive checks in
the extracted tree. This is a reconstruction using existing Iris
inspections, not a new invocation of Iris. Reserve 0.3 GiB of
transient storage with this option.

R1031 is the final rendering check. All 118 files in
[R1031_products.tsv](R1031_products.tsv) matched their new SHA-256
digests, including the supplementary PDF, both versions of the
numerical tables, the reassembled package and six verification files.
It used the 18-plate set (four main figures, 13 supplementaries and
the graphical abstract). The earlier R1030 receipt tested a smaller
set. Do not sum the two.

### Separate storage for new audit work

The four **untimed** checks (publication replay, research tests,
source history, driver receipts) can use an independent local
volume for their temporary files, caches and evidence. They still
read the same application and research history. R1043 tested this
on two volumes with 17 previous Iris reports; see
[R1043_checks.tsv](R1043_checks.tsv). Choose an empty private
directory on a different mounted filesystem. Before launching
those readers set:

```sh
export OH_AUDIT_STORE=/absolute/path/to/new/audit
export TMPDIR="$OH_AUDIT_STORE/tmp" NUMBA_CACHE_DIR="$OH_AUDIT_STORE/cache"
mkdir -m 700 "$OH_AUDIT_STORE"
mkdir -m 700 "$TMPDIR" "$NUMBA_CACHE_DIR"
```

Keep at least 200 GiB free at the output location and 190 GiB
on the input volume for sequential reads and logs. Without
OH_AUDIT_STORE the original 200 GiB output check applies to the
primary volume. The guard checks both volumes before starting.
It refuses an existing output, whether a directory or a link.
The new directory is visible at `REC/results/RUN-all` through a
link on the input volume. Archive it by value, including the
receipt that records both free-space measurements and a hash of
the policy source. Do not remove or remount the underlying store.
No existing data are transferred. No scientific job or timing
uses this option. Keep the original job-specific disk budgets.

## 8. Trace the post-selection copy experiments

These are staged **research** jobs. The small arithmetic archive
verifies the summaries, not raw trees or alignment. Full replay
requires the retained layout rooted at `OH_ARCHIVE`, including
`benchmarks/work/recall_20261225` (REC), the old application
and extension identities in `common.verify`, R001/R003, R530,
R659-R661, R139 and the offline QfO installation. Use a separate
research checkout and an empty output location for each new job.
Do not edit an old receipt to pass an identity check: record new
paths, allocation IDs and digests separately for an independent
replication.

The execution ledger below identifies the exact argument lists;
it is **not** a single shell script. Each scheduled row uses one
Slurm task, physical cores only, one BLAS thread per worker,
`/usr/bin/time -v python -u` and one `REC/logs/name-JOBID.log`.
The step identifiers are embedded in the protocol and the reader.
Use the canonical e5c44d89 imports unless noted; recovery jobs need
the R138 package (967f2b39) first on PYTHONPATH, *not* the latest
development build. Leave the shared-host timing panel separate.

| Stage | Invocation after the previous required receipts | Cores |
| --- | --- | ---: |
| Partitions | `copy_observations.py R789-qfo` | 1 |
| Eligibility | `copy_observations.py R789b-qfo R789-qfo` (R138) | 1 |
| Demand | `copy_demand.py R795-qfo` | 1 |
| Medium removed | `copy_phy.py R797-qfo R797` | 12 |
| Large removed | `copy_phy.py R798-qfo R798` | 12 |
| Neither split | `copy_phy.py R799-qfo R799 R797 R798` | 12 |
| Four control readbacks | `copy_calls.py R800-POLICY BASE BASE` | 1 |
| Native checks | `copy_official.py ID ID R800`, ID = R802, R803, R804 in order | 8 |
| Recovery | `copy_frozen.py NEW-qfo POLICY` (R138) | 4 |
| Recovery readbacks | `copy_responses.py R816-POLICY NEW` | 1 |
| Guide interventions | `copy_guides.py ID-qfo`, ID = R819 to R823 | 2 |
| Guide readbacks | `copy_guide_scores.py R824-active`, `copy_guide_scores.py R824-inactive` | 1 |

Use these four rows without mixing the columns:

| POLICY | BASE | NEW |
| --- | --- | --- |
| observed | R661 | R812 |
| no_medium | R797 | R813 |
| no_large | R798 | R814 |
| neither | R799 | R815 |

After each complete step use `other_reports.py` to bind the
artifacts to the jobs. E.g., `python other_reports.py R797 trees
--datasets qfo`. For R800 use `audit scores units flows` and for
R816 `audit scores units changes overlap`, each with the four
POLICY values after `--datasets`. Use `response` for R812-R815
and `guides` for R819-R823, each on qfo. R824 needs
`audit scores units moves --datasets active inactive`. R802-R804
instead require `copy_official.collect()`. The native workflow
scores the submitted pair product, not closure of final membership.
R811 and R818 are the design tables from `copy_design.run()` and
`copy_guides.design()`; compare each before launching the relevant
experiment. Read `COPY_QFO.md`, `COPY_RECOVERY.md`,
`COPY_RECOVERY_ROOTS.md` and `COPY_GUIDES.md` for intervention
order, identity checks, controls and scope. The summary functions
are `copy_factorial.run()`, `copy_joint.run()` and
`copy_guide_effects.run()`, respectively.

Storage: R815-qfo is an untimed component intervention. Its new
output directory was linked into REC/results from a second private
local filesystem. For archival export preserve its contents, not
just the symlink. A new run can use a normal fresh output directory.
The two failed Seq attempts (109282/110010) each also have an
archived copy of orthohmm_edges.txt on that private filesystem,
linked at its original working-results location. Include those two
files by value as well. Both must match the network SHA-256 in
R708_checks and R767_checks (1,721,883,218 bytes each); both also
matched the successful copy in R541C. Neither frozen inputs nor
any successfully timed outputs moved. Include by value each failed
attempt's three linked high_sensitivity_checkpoint arrays too. Each
matched the successful R541C file. Sizes in bytes and SHA-256:

```
hit_queries.npy 362749436 b7fb8f7c7d2331cfb9c60a888268d71109dfce42c9c41c63f00af212ec8ca493
hit_scores.npy 725498744 546c58e9fa13e21caf8ba84d4a043f4091253403b5f4e528ca11ab2e08671bc5
hit_targets.npy 362749436 048e1fd3512554bc9abc0241edd0bff01739762b6526df66c873a530f46eecbf
```

The two completed diagnostic attempts R768c (unsuccessful) and
R768d also have these three arrays stored separately on the same
private volume. Include their contents as well, plus the R768d
network (same size and hash as above). The different R768c network
remains in its original location. R772 passed again with all the
links in place. No original experiments used these external copies.

For the completed R892 QfO downstream-only challenge, include by
value the same three arrays and network for each mode (6,345,761,668
bytes in all). Each was copied separately and verified against R541C
before and after relocation. R892 was read back with all links in
place. The working directories and the independent R541C files were
preserved.

The earlier incomplete R743 downstream replays also have separate
copies on the second volume: jobs 110455 (Seq and Phy) and 110740
(Seq only). Include the three original hit arrays and network by
value in each case (9,518,642,502 bytes total). Identical digests
and lengths to the R541C files above were checked before and after
moving each file. The R836 discrepancy, including its own physical
files, remains separate. Do not use the failed runs as substitutes
for successful comparisons.

For the completed QfO diagnostic replays, include the following
files by value from each named working directory. There are 16
files (4,645,709,266 bytes). All are in out/orthohmm_phylogeny/
within the indicated attempt. Each attempt has a separate copy
on the secondary volume, linked from the original location, with
length, SHA-256 and content checked. The independent originals
are still in place: the frozen control (verify36, new result) and
R139. No launch used the external copies. To check a reconstructed
directory, use the size and SHA-256 in the last two columns.

```
R661,R819 control orthohmm_hierarchical_orthogroups.tsv 169866994 b1333d0a59c984d1aab34dbf1df9486e524763527606a65f6555518d5586d37a
R661,R819 control orthohmm_pairwise_orthologs.tsv 495189914 83ff64afcc8ee292ad6bddb7b2e25903d9dfcec7d9475f1d7651dfcf6c4893e7
R661,R819 control orthohmm_pairwise_orthologs_confidence.tsv 530834841 040175131852c37a5e7990ba3e76f4774af765d76efcaf407d9424f7248a8ff6
R661,R819 control orthohmm_reconciliation_nodes.tsv 265016398 1ce9446961231c537bc0c0d0a2fe4c172b10a58b27264c5c3740044bf3ebdc80
R661,R819 control orthohmm_root_hogs.tsv 34482213 a3233ad15bf3ac7acd6ebe9680eae27279a9bccaa3af060df13f542dec8d101f
R812 recovery orthohmm_hierarchical_orthogroups.tsv 172041725 8474f661c9083b03b5f41d8a47b3e8ce41c6832c0e6f57a952f3be3a5dcaa46b
R812 recovery orthohmm_pairwise_orthologs.tsv 570391489 2ff90dee93e1f19083812da1fd6519ddc874abb1a109f7547468978d92ececf7
R812 recovery orthohmm_pairwise_orthologs_confidence.tsv 612964968 a5e4624966a636e7a5419765919470307424e5ffd47784304b8315b92fb4cd22
R812 recovery orthohmm_reconciliation_nodes.tsv 259062218 3478eeeeaa5cad2a1de7bac9c5772a8a5c9236e15ef1e85ee14e44373d2a5ab8
R812 recovery orthohmm_recovery.tsv 7144325 06e637e373a09e6a80b0f38284f14ae20da26d068546501f8e84b277f7a51bb2
R812 recovery orthohmm_root_hogs.tsv 33323821 c010de01c0007492ed726a3c50d7a0fddd737ae3aca600f03a4d946b7bdba109
```

Additional external copies as of 28 December: all six R892-qfo
Phy tables corresponding to the R812 recovery entries above,
the same table types for R743-ob, R743-three and R743-ygob,
and the three hit arrays and graph in both modes of those
three R743 runs. These 48 files (4,072,135,583 bytes) matched
independent original outputs before copying to the second drive
and after linking. No temporaries, logs or failures were pruned.
Take file contents rather than links for every moved file and
for the entire R815-qfo directory. The original R836 files and the
differing R768c graph remain on the primary filesystem.

The R1042 check covers those 48 and the earlier 51 external file
copies and the separate R815 directory. It is not a manifest of
the whole research installation. The collection step on the
original layout uses one physical core, 4 GiB and one hour.
Because it reads tens of GB, run the full checksum pass only
after the timing panel. Check the 11 registered R815 products
and its receipt; sort every non-directory file in that tree by
relative path and hash the newline-delimited JSON triples
of name, size and SHA-256 in that order. Empty directories and
modification times do not contribute.

### Check a restoration by value

Use the checks below on independent copies, not the live working
directories. Confirm that the archive contains file contents rather
than a link to the original machine. Supply the path corresponding
to `benchmarks/work`. The first check includes paths under both
`recall_20261225` and `speed_20261221`.

```sh
python -B storage_check.py --check /restored/benchmarks/work
```

R1044 separately covers 48 derived QfO tables for the copy-number
and species guide interventions in R660, R663, R664, R797-R799,
R813, R814 and R820-R823. These are counterfactuals, not the
selected predictions. Preserve each uncompressed file by value
at its original results path, including when the working path is
a link. A second backup under `compressed-ablations-20261228`
mirrors the relative paths below `results` with `.zst` appended.
These copies are additional to R1042.

```sh
root=/restored/benchmarks/work/recall_20261225
python -B ablation_archive.py --check "$root/results"
python -B ablation_archive.py --compressed "$root/compressed-ablations-20261228"
```

Either representation suffices to recover those tables. Use the
corresponding command, or both when possible. Only the compressed
check requires the optional Zstandard command (`zstd` on PATH).
It verifies both the exact archive fingerprint and the decompressed
bytes. To restore from compressed files, decompress to **new**
regular files under the corresponding relative paths in a private
results directory. Check the plain files too. Do not decompress
over the study. R1044_files.tsv gives both sizes and SHA-256 values.
The original readback used `ablation_archive.py --collect R1044-all`
with one physical core, 4 GiB and one hour. It verified independent
devices and used each job's original verified.json, matched to the
receipt in the corresponding jobs table. Neither test checks all
data required for a new inference run.

R1046 uses the same procedure for 57 other ablation tables and
20 derived arrays used in development. The two lists are disjoint.
Retain both representations when transferring these files. The
uncompressed copy must occupy the original results path. Do not
unzip the NumPy containers or regenerate their internal metadata.
The compressed copy appends `.zst` to the entire original filename.
R1046_files.tsv contains the sizes, hashes and source job identifiers.
The original collector was `feature_archive.py --collect R1046-all`
with the same allocation as R1044.

```sh
python -B feature_archive.py --check "$root/results"
python -B feature_archive.py --compressed "$root/compressed-features-20261228"
```

On the working machine, the uncompressed secondary copies and the
lossless archives reside on **different local volumes**. The two
`compressed-*` paths are directory links to an independent private
backup store. Preserve each directory by value, including the
operations log, not just the link. The collection scripts resolve
the archive root once, not links inside it. The primary timing
volume does not need to contain either backup after restoration.
There is no new inference requirement for Zstandard or multiple
devices.

## 9. Distinguish fixed-output sensitivity from new methods

- `PAIRED_REQUIREMENTS.md`: with one BLAS thread on the R695
  family tables and contrasts, run `paired_requirements.run()`
  and then `requirements_readback.run()`. R1004_patterns
  stores bit masks for decreases (OrthoBench = 1, VGNC = 2,
  SwissTrees = 4, TreeFam-A = 8, Three Kingdoms = 16).
  R1005 regenerates all 20,000 samples using the seed and direct
  spawn keys. It checks their fingerprint and those of the
  600,000 signed contrasts and 480,000 mode-specific decisions.
  The third row of R1004_joint is the intersection, not the
  sum or product of separate frequencies.
- `FAMILY_PERTURBATIONS.md`: on the R695 inputs run
  `joint_omissions.run()`, then `omission_check.run()`. Use
  a single BLAS thread. The first scenario is also checked by
  direct enumeration; the second by sorting the other summands.
  Omission indices are zero-based within R668 and R694b. All
  methods lose the same units. Ranks are within the ten methods
  of each panel. In the contrasts, negative is better only for
  rank. The full count includes all Three Kingdoms choices even
  for the primary mean (which ignores Three Kingdoms).
- `TAXON_INFLUENCE.md`: run `taxon_labels.py R919-DATASET`
  in the R138 environment for ob, three and qfo. Collect counts; `taxon_sensitivity.run()`
  checks the full and one-deletion scores before two-deletion
  analysis. Taxon indices are local to the input. The predictions
  do not change.
- `SPLIT_AGREEMENT.md`: after R817, run `split_support.py R910-qfo`;
  collect masks and units. Run `split_limit.run()` and
  `split_certificate.run()`. Optimistic limits use true labels;
  they cannot serve as prediction rules.
- `FAMILY_EXCHANGE.md`: control reader for `exchange_qfo.py
  R914-qfo`; R138 environment for `exchange_broad.py R915-all`. The latter also
  requires original simulated predictions R704/R792. Collect
  audit and scores, plus units on QfO. `exchange_summary.run()`
  evaluates the predefined rule and the separate diagnostic arms.
- `ANCESTRAL_BRIDGES.md`: R138 environment for `bridge_read.py
  R922-qfo` on R812 and R822, with the original primary checkpoint.
  Collect audit, scores and units. `bridge_panel.run()` and
  `bridge_check.run()` evaluate nested evidence criteria and
  independently verify effects and limits.
- `SINGLE_GUIDE_COST.md`: R138 environment for `guide_qfo.py
  R926-qfo` after R922; collect audit, scores, units and work.
  Use `guide_broad.py R927-all` on R704/R792 and collect audit,
  scores and work. `guide_summary.run()` checks the original
  archive-only reuses separately from raw trees available to
  a new run. Counts of trees and residues are not elapsed times.
- `PATH_QUARTETS.md`: R138 environment, one CPU with 16 GiB each.
  Execute `path_trial.py R930-DATASET` once each on ob, three
  and qfo; collect graph, audit, scores and units in that order.
  Keep each local graph.npz with the verified receipt. Run
  `path_confirm.py R931-DATASET` with the same environment;
  collect checks and parts. Then `path_effects.run()` computes
  the aggregate, point guards and paired differences. The paired
  draws use seeds 61929, 61930 and 61931 respectively for the
  70 OrthoBench, 18 SwissTrees and 255 Three Kingdoms families.
  Three Kingdoms assigns each between-family error half to
  each family, as in R668. No interval is based on resampling
  individual pairs.

- `COPY_PHASE.md`: `phase_graph.py R934-DATASET` on ob, three
  and qfo in R138, no guide. Collect counts and audit. With R930
  graph fingerprints for verification run `phase_score.py
  R935-DATASET` and collect coverage, scores and units. Use
  `phase_effects.run()` to reproduce the point criteria, 20,000
  paired family draws (61933..5, same order as R932) and optimistic
  bounds. The bounds can be infeasible as actual assignments.

- `DONOR_PRUNING.md`: `donor_trial.py R938-qfo` on R812 and R822
  under R138, collect audit, rounds, scores and units. Leave the
  local sets.npz in place. Run `donor_check.py R939-qfo` in the same
  environment and collect checks. Use `donor_effects.run()` for
  effects, fixed guards and paired family intervals (seed 61937).
  Only the primary rule is eligible for further study.

All scheduled steps in this section are single-core. These are
development comparisons. Never pool their costs with fresh runs
or include post-selection predictions in the frozen R138 panel.

## 10. Reproduce the last checks on recall and assignment stability

The following tests have separate inputs and scopes. None replace
the frozen methods. Preserve the observations at each step and use
`other_reports.collect` in the specified dataset order. Do not
combine complementary or alternative arms as independent replicates.

### Copy recovery and the representative cutoff

Use the R138 installation. Run one physical core per driver except
for R965 (four). The copy rules use QfO only; the other endpoints
are unchanged by design, not independent demonstrations of benefit.

- `DUAL_WITNESSES.md`: after R938 and R939, run `witness_trial.py
  R949-qfo` on R812, R822 and the R930/R934 graphs. Collect audit,
  rounds, scores and units. Keep the intermediate proposals and run
  `witness_check.py R950-qfo`. Collect checks and overlap before
  `witness_effects.run()`. A position with missing support is not
  necessarily a contradictory hit.
- `COMPONENT_WITNESSES.md`: run `component_trial.py R953-qfo` with
  the original offers and verified R949/R950 inputs. Collect audit,
  summary, labels, scores, units and checks. Run
  `component_limit.run()` before `component_effects.run()`. Only
  the former may use the true labels to define an optimistic limit.
- `MEDIAN_BOUNDARY.md`: for each of ob, three and qfo run
  `median_requests.py R964-DATASET`. Collect profiles and work;
  save the additional requests. Run `median_search.py R965-DATASET`
  and collect evidence. Keep the scored candidates for
  `median_trials.py R966-DATASET`; collect coverage, scores and
  units. Then run `median_effects.run()`. Count changes relative
  to original within each mode, not between modes. An unchanged
  score can conceal turnover among calls.

### Input order to gene tree inference

Use the R724 installation and inputs of section 6 with the
`TREE_ORDER.md` protocol. Run `tree_order.py R969-all` on one core,
collect cases, plans and grid, and keep orders.json. Do not
realign to test the effect of row order. Cross tip tokens and
order at fixed aligned residues. Test both directions for the
selected histories with four cores using
`tree_order_runs.py R970-all SIGNATURE`. Check the inputs before
computing the signature with `tree_order_runs.signature()`. The
historical value is
`c931164c6fe8077fecaab8bd2bc0388fbcec6356bd35caeb23d5d15afe4c6b6f`
at research revision `1af20125`. It binds the actual R969 job
record and earlier configuration (BEST_CONFIG.json SHA-256
`70e22b770ce0519b0ed29df8f61d4c2011c27245ed85dfbcfa584517af0b6f13`).
A new job record requires a new signature, not replacing its ID.
Run `tree_order_scores.py R971-all` on one core and collect scores,
artifacts and contrasts. Finish with `tree_order_summary.run()`.
Count distinct differences in one direction; the reverse tests
whether each difference can be recreated, not a second sample.

### Ranking software

Use the R540 environment (release01, `f9409c9d`) and one core.
See `HIT_AGREEMENT.md`, `GUARD_RELEASE.md` and `COMPACT_ORDER.md`.
Run `repeat_census.py R945-qfo` on the **agreeing** R769b/R771
outputs; collect census. Do not substitute any failed QfO attempt.
Use separate unmodified application trees for the proposed modules,
setting `OH_REPEAT_SOURCE` to the absolute path of the **orthohmm**
package directory, not its parent. This is a side-by-side import,
not an installed upgrade.

- `f5425f28`: `repeat_cost.py R946-all`, collect runs and challenge;
  `repeat_summary.run()`.
- `45da20b4`: `repeat_alternate.py R957-all`, collect runs and
  challenge; `repeat_alternate_summary.run()`.
- Same `45da20b4`: `order_cost.py R984-all`, collect runs;
  `order_summary.run()`.
- `508da156`: `repeat_final.py R986-all`, collect runs and challenge;
  `repeat_final_summary.run()`. The two proposal hashes are bound to
  the build by R961, not by the revision label alone.

Keep the original ranking arrays read-only. Report the first block
separately where recorded; only the paired warmed CPU measurements
enter the choice. They cannot measure the effect on total runtime.

### Joint goals and paths through the alternate partitions

After R729, R730, R739 and R840, run `joint_targets.run()` and
`joint_certificate.run()` in order (R989, R990). The limits use
true labels. They do not give operating points for a method.
After R789b, R910 and R938, use the R789b recovery environment
(frozen01) with one CPU and 12 GiB for `partition_paths.py R992-qfo`.
Collect cells on qfo; `partition_effects.run()` checks the original
marginals, weights and independent changes across all positive
observations before producing the three R993 tables. Keep the
two species-tree treatments separate; see PARTITION_PATHS.md.

### Release test environment

Run `guard_suites.py execute R960 TAG integrity01 BUILD_SHA` once
per suite, using TAG unit, int, py. Bind to the same Python
environment and validation receipt, and collect in that order.
Set `ORTHOHMM_TEST_MCL` explicitly to the MCL 14-137 executable
(SHA-256 3a8790a79e3709393255c1c2337318b16db07efdfaf50f5b24cb4a2f9d2a6b03)
and include the directory of FAMSA 2.5.2
(b616edf24b8f69be6fbbd8b891ef6cfc2b4b3743b7bb59333cac2ce7f60f5539)
on PATH along with MAFFT, FastTree and phmmer. This MCL tests
legacy functionality, not the inference used for the paper.
Keep the initial integration failure as R960a. Collect build
receipts before changing the checkout. Do not merge coverage
from the failed tests into R960.

### R994..997. Obligatory and optional withdrawals

After the R938, R939, R949 and R950 receipts are verified, use the
frozen01 environment, one CPU and 24 GiB for each full command.

1. `unavoidable_trial.py R995-qfo`; collect audit, rounds, scores,
   units on qfo.
2. `unavoidable_check.py R996-qfo`; collect checks, overlap, cells
   on qfo.
3. `unavoidable_effects.run()` gives R997 panel, effects, paired
   and attrition. Only tiered was eligible. An envelope row is a
   diagnostic, never a consistent inference product.

### R999..1002. Consequences of supported edges

After R996 use one CPU and 24 GiB in frozen01 for each command.
Run `consequence_trial.py R1000-qfo`, then collect audit, rounds,
scores and units on qfo. Run `consequence_check.py R1001-qfo`,
then collect checks and origins on qfo. Run
`consequence_effects.run()` on the compact tables. Use the
distinction between origins in SUPPORTED_COMPLETION.md. Do not
add assessed unique keys across units within a scorer: their
per-endpoint totals are repeated for the unit breakdown.

## 11. Reproduce the examples without the biological data

Use an installed copy of the selected application (967f2b39) and
the matching CPU dependencies. From the research directory:

```sh
python -B recovery_examples.py
```

The test creates small in-memory inputs. [METHOD_EXAMPLES.md](METHOD_EXAMPLES.md)
defines expected nominations, joins and pair evidence before execution.
The alphabet and program decisions come from the installed implementation.
The support and strength illustrate arithmetic on the stated inputs,
not logged timing or values extracted from a production trace. See
[R1007](R1007_examples.tsv). To verify all recorded builds in the
archive, call `recovery_examples.run()` with the R138, R540 and R961
build directories present and the recorded single-CPU environment.
The printed worked examples also require the separate supplementary
book export in `../../manuscript/orthohmm2_recovery/`.

## 12. Direct recovery versus OrthoFinder on four proteomes

See [DIRECT_WINDOW.md](DIRECT_WINDOW.md). This uses the original
R138 and OrthoFinder 3.1.5 installations with the same interpreter
and environment as the earlier timing study. The input sample,
treatments, eligibility tests and order are frozen. It cannot
supply estimates at eight or twelve proteomes. Use fresh private
directories for reproduction, never overwrite an existing record.

1. Verify SHA-256 of R1009_plan.tsv is
   `7267a6460858b19068a9e208a3c9d16889f4d5de13e29a536a92936f9575d1c4`.
   The input inventory, protocol, monitor and launcher must match.
   The original experiment runs only after R962. Do not use
   `direct_window.lock()` to replace the plan.
2. For each row in order, invoke
   `python -u direct_window.py RUN PLAN_SHA256` with the actual
   run name and digest, as the only process in a fresh Slurm task.
   No outer GNU time. Give each task 32 physical cores, 128 GiB
   and a three-hour limit. Use sequential afterok dependencies.
3. With the same interpreter, one CPU and 12 GiB, use
   `/usr/bin/time -v python -u direct_review.py R1010-ob4`.
   Call `direct_review.export()` after the last exit. The review
   checks every run on disk. Do not select a set of runs based on
   speed or agreement. One launch per direct receipt in R917.
4. Run `python -B direct_contrasts.py` on the exported evidence.
   R1011_outputs compares the four sets of scientific fingerprints
   with the first corresponding R179 or R178b observation; only
   R1009 supplies the costs for R1011_resources and R1011_ratios.
   Each ratio is OrthoFinder divided by OrthoHMM2 in the same
   block. Activity is recorded, never corrected away. The peak
   charged to the task is distinct from sampled summed RSS or
   anonymous memory. For OrthoFinder use milestones since start,
   not stage durations. Compare raw and normalized products
   separately.

### Follow up the species-tree variation

With the four complete OrthoFinder-Phy working directories from
R1009, run `python -B of_lengths.py R1047-all`, one physical CPU,
4 GiB, one hour and separate audit storage (section 7). Collect
`species`, `branches` and `families` for dataset `all`. This
post hoc check uses Biopython. It does not launch inference.
Check source receipts and tree bytes against R1010. Compare the
`OG*.fa` files in Sequences_ids and Alignments_ids by file name,
sorting FASTA records by identifier and then repeating after removing
gaps. These records are the whole family inventory, not the subset
used for the species alignment. Hashing ignores FASTA line breaks.
For SpeciesTreeAlignment.fa, retain the raw digest and compare
column patterns in species ID order as multisets. For example, an
extra copy of a site already present still counts as an addition.
Removed and added sites use A as the reference throughout; they
do not localize edits. Compare rooted edges by their sorted
descendant names. The six numbers enumerate these tuples in
lexicographic order. See Supplementary Table S15f-g.

## 13. Yeast transfer and development overlap

This is an exposure analysis, not inference or evidence of
independent gene families. Keep the historical admission and
the corrected release in separate locations. See
[YEAST_EXPOSURE.md](YEAST_EXPOSURE.md). Use the e5c environment,
the original read-only archive and the recorded DIAMOND 2.1.11
executable for the diagnostic only. The September overlap
summary is in the research parent results directory. The
`benchmark_tools/screen_ygob_homology.py` source, historical
panel, query preparation and per-file hashes are checked on
entry. Do not overwrite the earlier screen.

Run each of the four numbered drivers in its own Slurm task
under GNU time as in Section 2, using the resources in R1012.
Each output directory is new. After success use the command
beneath it to collect the results before proceeding to the
final statistical reader.

```sh
python -u yeast_screen.py R1013-ygob
python other_reports.py R1013 exact changes --datasets ygob
python -u yeast_verify.py R1014-ygob
python other_reports.py R1014 checks classes --datasets ygob
python -u yeast_masks.py R1015-ygob
python other_reports.py R1015 profiles units scores changes --datasets ygob
python -u yeast_summary.py R1016-ygob
python other_reports.py R1016 effects --datasets ygob
```

R1015_profiles records sufficient statistics, not protein
profiles. Each of the 10,250 rows of R1015_units points to a
count pattern under each exclusion. Zero indicates that no
labeled genes remain. The common groupings are the intersections
of the control and recovery partitions. Columns ending in
`_fp2` give **twice** the allocated number of false pairs.
Use half that number to reproduce precision. Profile numbers
can change across masks even for pillars with the same members:
their false positives can involve excluded genes in other pillars.
Samples are paired within a scope, not between scopes. No
prediction input or program was changed for a subset.

### Interpreting error allocations (post hoc)

R1026 was specified after inspecting R1016. It is a check of
unmodified predictions, not part of the original transfer protocol.
With the same source files and private receipts, run

```sh
python -u yeast_pair_types.py R1027-ygob
python other_reports.py R1027 pairs --datasets ygob
python -B yeast_composition.py
```

Use the single-CPU launch and working folder conventions of
section 13 for the first step (12 GiB, one hour). Collect the
counts from the research directory. The compact arithmetic
test replays yeast_composition without writing output. The input
rows do not include sequence labels. Use the full and drop_pillar
profiles for the two controls, always dropping the **pair** when
either endpoint is outside the mask. Only split a whole error
between endpoint strata after determining eligibility. Sum
whole counts separately when asking how many errors touched
a given class. See YEAST_MIX.md for definitions.

## 14. Reconstruct the support for native Phy pairs

Use the stored R699 and R700 data and the same archive layout
with the e5c environment. Run each of the three R1019 tasks
separately on one core as described in [PAIR_ORIGINS.md](PAIR_ORIGINS.md).
This replays decisions from recorded nodes, not MAFFT or FastTree.
It does not change the predictions or classify group scores.

```sh
python -u pair_origins.py R1019-final
python -u pair_origins.py R1019-additional_large
python -u pair_origins.py R1019-qfo
python other_reports.py R1019 transitions proofs --datasets final additional_large qfo
python -c 'import origin_summary as s; s.run()'
```

In the proof table, `single_copy` counts candidates with at least
two species and no duplicate species. In the summary table, that
column counts their **pairs**. The full arm denominators repeat
across the QfO references. The condition counts in the two
simulation panels pool over seeds within that panel. Only the final
arithmetic step is included in the compact table audit.

## 15. Rebuild the source archive

With Python 3.10, Git, this study directory and a local application
checkout containing all four commits from section 2, run:

```sh
APP=/absolute/path/to/application
ZIP=/absolute/path/to/OrthoHMM2_Source.zip
python -B source_package.py "$APP" "$ZIP"
python -B source_package.py "$APP" "$ZIP" --check
sha256sum "$ZIP"
```

Omit the first Python command for an existing ZIP. The reference file
SHA-256 is `539f23ac43d109967d3ec034ee1671ed0bc7f19a778d770630f1bc3a23aa9bea`.
Extract to a new directory and check `sha256sum -c SHA256SUMS` there.
Select one subdirectory from REVISIONS.tsv in place of `application`
in the install example. For the complete tests and documentation,
use the Git checkout. The source ZIP excludes raw inputs, private
working files, compiled code and third-party dependencies. This is
a source snapshot, not a package release or a public deposit.

On the original study layout, `source_install.py R1021-all` under
Slurm generated the ZIP, checked the control against its archived
checkout and the other builds against their frozen manifests, then
built and installed each revision in a separate directory with
`pip --no-index --no-deps` using existing build tools and dependencies.
It checked the CLI help, all installed Python sources and all three
native CPU libraries against each build's reference, including which
libraries loaded. See [R1021](R1021_builds.tsv). The wheel and probe
hashes identify that execution only: wheel metadata and absolute
paths can differ between installations. The CPU files, not byte
equality of whole wheels, were the test. No inference was rerun.

## 16. Reconstructing inputs from retained downloads

[R1022](R1022_downloads.tsv) lists 28 source files including
compressed sizes and SHA-256 where applicable. Acquire those
appropriate to the requested study and place them in one directory
under the names in the table. The program reads local files only.
Check that their use is permitted. Provider locations identify
sources, not promises of availability or redistribution rights.
The workbook includes both those records and [R1025](R1025_inventory.tsv),
the staged file hashes and protein counts. Do not use a newer
assembly, corrected filename alone or equivalence by species name
in place of a matching SHA-256.

Run from this directory. Each destination must be new and its
parent must exist. Use Python 3.10.13, with Biopython 1.86 for yeast.

```sh
python -B input_replay.py ob4 "$DOWNLOADS" "$NEW/ob4"
python -B input_replay.py ob8 "$DOWNLOADS" "$NEW/ob8"
python -B input_replay.py ob "$DOWNLOADS" "$NEW/ob"
python -B input_replay.py qfo "$DOWNLOADS" "$NEW/qfo"
python -B input_replay.py three "$DOWNLOADS" "$NEW/three"
python -B input_replay.py ygob "$DOWNLOADS" "$NEW/ygob"
```

Each command verifies source hashes, reconstructs only the
requested FASTAs, checks every output against R696 and prints
an input digest. Check it against [the six designs](R1025_designs.tsv).
A nonzero exit disqualifies partial output. Use a separate fresh
directory if retrying. These commands also work from the evidence
packet, but the packet itself contains no proteomes.

- For all three OrthoBench sizes the script expects the twelve
  FASTAs at the pinned Open_Orthobench revision. It stages the
  specified subset without inferring order from the directory.
- QfO requires the corrected archive, not individual proteins from
  a newer release. It reads only the 78 named protein members.
  UP000008143_8364 is the corrected QfO proteome.
- In Three Kingdoms, decompress all twelve FASTAs. Only Dani.fasta
  needs a further change: remove the 29 stop symbols in seven
  proteins without rewrapping sequence lines. The comparison
  uses the later matched SonicParanoid run: both its source and
  launch copies match the staged hashes, and the normalized
  groups match R667 and R827. See [R1022](R1022_comparator.tsv).
- **The exception to fresh retrieval is UP000186698_8355.fasta.gz**
  (Three Kingdoms, Xenopus laevis). Use the retained Xeno.fa.gz
  under the provider filename. The download must have 14,143,121
  bytes and SHA-256
  `152dca85b613a162a4266efd7e3f2d7cade6b71abdee56dc3ebd6a08eca9b561`.
  The [moving URL](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000186698/)
  returned a different compressed file **and** FASTA in the
  2026-12-28 check. [R1024](R1024_provider.tsv) identifies the
  file at observation, not the historical release. The current
  URL must not be used as a fallback. An external reader without
  the original file cannot reproduce this input from that URL.
- YGOB requires the three v7 source files. Use the original
  preparation code to separate species and filter proteins. It
  also recreates the 10,250-pillar scoring reference and requires
  SHA-256 `37d5632e7c5329b0fcea3910f48f69f84c3a3723f246314388da17e060337557`.
  Only the inference FASTAs go in the output folder.

The full research checkout supplies the acquisition receipts
(`input_catalog.py`), the transient isolated test on this study's
layout (`input_trial.py R1023-all`, one CPU, 8 GiB) and
`input_current.py` for a separate observation of today's provider
(use a new label). These are distinct from verifying the sets of
proteins, data rights, and suitability of the biological references.
Use `input_summary.run()` only in a **copy** if regenerating tables.
The read-only portable audit checks existing values.

## 17. Verify fresh deployment and the startup comparison

For reconstruction use the original study layout from the research
log, not the public table-only directory. The [comparison plan](FINAL_COHORTS.md)
distinguishes verification from timing. Do not overwrite any launch
on the original installation. The runs occupy separate Slurm
allocations, 32 physical cores, 128 GiB each, scheduled in order.
Preserve the production lock across **all** panels. The first CPU
sample must see only one process: exec Python directly with the
frozen environment and no outer GNU time. All stages, including
recovery for the selected and later builds, run anew.

- For each row of R540_plan.tsv use the R540 build and
  `fresh_cli.py DATASET MODE RUN --receipt release01.json --freeze-sha FREEZE`.
  Upper-case arguments are the columns of that row. After each
  dataset, use the separate verifier
  `release_check.py check DATASET R542-DATASET PLAN_SHA`.
  Use the SHA-256 of the entire R540_plan.tsv for PLAN_SHA, not
  the build or row hash.
- For each row of R614_plan.tsv invoke
  `fresh_cli.py ob4 seq RUN --freeze-sha FREEZE`. Add
  `--receipt RECEIPT` only when receipt is not `none`. Select
  the installation for the corresponding application commit.
  Run `small_panel.py R615-ob4 PLAN_SHA` after all nine runs.
  Here PLAN_SHA is the SHA-256 of the entire R614_plan.tsv.
- After all runs in a cohort pass, call deployment_report.one
  with `"R542"` or `"R615"` on the corresponding fresh receipts.
  Directories for failed launches belong in the attempt record,
  not in the accepted rows. The compact readers release_products
  and startup_cost check these results using only the tables.
  Raw and compact verification differ: the latter cannot detect
  later changes to the underlying predictions.
- For R962 use the R961 guard01 receipt and execute
  `guard_fresh.py R962-ob4 guard01 FREEZE` with the digest of
  R961_frozen.json. One sequential check per mode on four proteomes.
  Collect via direct_receipts.export_guard() and check with
  guard_receipts.run() (R998). Keep these separate from timings.

## 18. Check measurement units separately

The follow-up is observational. Do **not** replace the original
OrthoBench pair metric. Read ORTHOBENCH_UNITS.md and
CONTINUED_GROUPS.md before collecting records.

1. In the study layout, use R826-R827 inputs and predictions plus
   Supplementary Data 1 and the Supplementary Information PDF from
   Emms et al. (doi:10.1038/s41592-026-03126-6). Check both original
   hashes against ORTHOBENCH_UNITS.md. See the two paths in
   journal_groups.py. Use openpyxl and Poppler pdftotext.
2. In separate one-core allocations (8 GiB, one hour each) run
   `journal_groups.py R1033-ob` and `continued_groups.py R1037-ob`.
   The first reading deliberately retains three exclusions. Collect
   panels, families, cells and printed from R1033; panels, cells
   and joins from R1037. Do not distribute the publisher files.
3. Run overlap_units.run() (R1034) and overlap_check.run() (R1035)
   on the compact tables. The independent implementation reconstructs
   each gene's two contributions, pair counts, changes and rounding
   checks. No workbook or prediction files are needed for this part.
   The check cannot establish that the published and local inputs
   or inference settings were identical. See also the publisher's
   correction to Figure 2 (doi:10.1038/s41592-026-03238-z).
4. Follow GENE_PRECISION.md for the paired precision analysis.
   Run `anchor_units.py R1039-ob` with one physical CPU, 8 GiB and
   a one-hour limit. Collect inputs and anchors; no gene identifiers
   enter these tables. Then call anchor_changes.run() (R1040) and
   anchor_intervals.run() (R1041) on the compact tables. The latter
   samples 70 references with replacement 20,000 times with seed
   10381228. It does not resample the 1,895 genes individually.
   Negative and positive classifications treat changes within
   1e-12 of zero as ties.

## 19. Reconcile the study history

Run these checks in the research checkout with the appropriate
application objects present. They require both Git histories,
the Slurm records and private receipts; a compact export alone
is insufficient. See LATE_HISTORY.md in the checkout. The source
inventory covers the snapshot **before** the inventory jobs.
R981 used the two full revisions below. R982 ends with R1017
(job 112193). Reproduction on another system requires its own
identifiers and separate results, not overwriting these records.

```sh
python -B experiment_history.py R981-all 7eedf0029d285232b116c5ab0c8a4af0094ef8f5 508da156359b215bc2b35bc63097ddb2dacd809b
# Collect registry, scripts and assets for R981 before proceeding.
python -B late_receipts.py R982-all 112193
```

These are separate Slurm launches using one physical CPU, 8 GiB
and a one-hour limit each, with the section 7 private audit store.
Collect history and drivers for R982. Record both jobs and run
`close_attempts.run("R917",112204)`, `allocation_summary.run()`
and `late_receipts.reconcile()` on the combined ledger. Compare
by unique job identifier, not experiment, and replace, rather
than add, repeated entries from the earlier accounting. Keep
unstarted, unsuccessful and interrupted jobs. The 410 receipts
are a bounded attribution check, not a substitute for the full
allocation accounting. See REPORT.md for the counts and limitations.
Neither these commands nor the portable evidence export are part
of any method's measured runtime.
