# OrthoHMM2 speed campaign, 2026-12-21

## Preregistered comparisons

Freeze application 376c0a706d7129a04faeef876ac1c3a993a8e10d (origin/main)
and research 3c13dd767b70fe16c916cbd6cb7ed2e59096c322. Build the baseline
and candidate identically from clean trees with ORTHOHMM_CPU_TARGET=native,
using setup.py build_py into separate empty directories. Do not benchmark
the application worktree's existing scalar .so as the reference. Check CPU
features and the backend actually called. Exclude CUDA. Check scalar separately.

Use high_sensitivity, 4 threads per worker, 32 distinct physical cores,
Leiden CPM 0.1, BLOSUM62, E < 1e-4. Pin canonical hit order in both arms
to remove the dependency on worker completion order. Separately check
production arrival-order results against repeated controls; disclose any
differences from historical outputs. Phy includes satellite_v2, inferred
minimum-variance species tree, species-overlap root and positive-paralogy
pair rule, MAFFT --auto and FastTree -lg as reference. Do not time a
restart, reused checkpoint or unreported change to the biological pipeline.

Archived arrival-order families may screen hypotheses only. Before
promoting an aligner, regenerate candidates from fresh canonical runs
and compare both the alternative and MAFFT on those same inputs. Verify
family and seed inventories, not just family counts. A fixed-graph
replay can isolate order effects but cannot validate the full pipeline.
Changing the public ordering default also requires biological validation;
do not attribute such a change to an exact computational optimization.

Use the archived three bacterial proteomes (original speed experiment) and
the nested OrthoBench inputs by hash, not the order of directory enumeration.
Profiles and search microbenchmarks are development diagnostics, not outcomes.
Compare at least three paired fresh runs per size and method after freezing,
balanced sequential order, on the shared Threadripper with 128 GiB per run.
Include matched full OrthoFinder 3.1.5; measure group-only independently
only if a genuine stopping point exists. Do not time checkpoint conversion as
inference. Record digest, tool versions, flags, CPU model/affinity, host load,
CPU, memory, stage and end-to-end wall times. Include startup/preprocessing
through inference, exclude optional sequence exports. Record failures. Use
paired ratios and report medians and ranges by size. Require at least three
more pairs for a median speed advantage within 10% of parity or a reversal
among replicates. Do not pool input sizes or call three repeats significant.
Primary targets on representative inputs: full OF time / Seq >= 2,
full OF time / Phy > 1. Flag >5% median peak memory increase vs own baseline.

## Production timing design

### Four-way production comparison (2026-12-22)

For the requested head-to-head comparison use panel_queue.py prepare
ROOT ARCHIVE BASE NEW OF --head-to-head --references REFERENCE_ROOT.
This is a separate 36-run design, not a subset selected from a timed
six-arm panel. No timed baseline runs or baseline timing claims. Keep
all other resource, input, timing and repeat rules. Use a clean e5c44d89
build with the locally built Leiden 0.11.0 release wheel installed at
the root of NEW alongside orthohmm. Check the package and loaded
extension, not just the version. Use production MAFFT auto for both
gene families and markers, not the retree2 experiment. OrthoFinder 3.1.5
uses DIAMOND for both modes; -og --no-fix-files stops after initial
groups, while the full arm must complete tree inference and reconciliation.

Three blocks at each size, rotating size order. Within size, cycle rows
of a four-treatment Williams square, offsetting by size; each method
occupies three distinct positions in three repeats. Primary paired
ratios: of-phy / new-phy, of-seq / new-seq and of-phy / new-seq. Retain
the three-more-block rule if close or reversing; do not pool sizes.

Compare all repeats against each other and independently against
376c0a70 canonical outputs. Freeze the four-proteome Seq result and all
three Phy results before submission. Recover pre-expansion Seq groups
from untouched families and single-seed endpoints of the recorded
satellite merges, requiring complete disjoint coverage and consistency
with every expanded family. Cross-check with standalone Seq at four.
For eight and twelve this tests membership, graph edges and saved hits
but not historical group numbering or every rejected raw HMM score.
For Phy check final membership, alignments, gene trees, species tree,
reconciliation events, pairs and the scientific file digest. These
are stability tests, not new estimates of biological accuracy. Report
differences rather than excluding valid timings. Do not transfer
accuracy claims to a changed prediction set without rescoring it.

Dispatch through panel_queue.py dispatch ROOT --submit. Summarize with
panel_design.py --summarize ARCHIVE ROOT; inspect baseline_differences,
varying_outputs, mismatched_blocks, and need_three_more. For scheduling
or validation failures retain receipts and use the existing explicit
retry procedure.

### Original six-arm design

Use panel_design.py to print the ordered plan. The default is 54 jobs:
three complete blocks per size, six methods. Rotate size order. Within
each size use alternating rows of a six-treatment Williams design. On
extension, use the complementary rows (six positions per treatment).
Additional blocks are required for any performance contrast that reverses
or is within 10% of parity. Do not use the diagnostic 3-proteome runs in
these estimates. If an arm fails, preserve its receipts and rerun from a
fresh directory; the readback rejects overlapping, incomplete, reordered
or duplicate runs. Resolve or report nonidentical output hashes even when
the canonical partitions match.

Freeze the research scripts, original and optimized application builds and
aligner choice before the first eligible run. Use one fresh Slurm job per
row, after the previous one exits, on the same host; do not reuse the
process or scientific results. Example inside the allocation:

```sh
export PYTHONPATH="$RESEARCH"
exec python "$TOOLS/panel_run.py" "$ARCHIVE" "$PANEL/$DIR" "$PREFIX" "$METHOD" "$SIZE"
```

PREFIX contains the clean orthohmm package directory for the two software
builds, or bin/orthofinder for the pinned OrthoFinder environment. Only
use --famsa ABSOLUTE_PATH for a validated, frozen new-phy arm. The runner
sets child PYTHONPATH, thread counts and CPU affinity; stage byte-identical
inputs and a fresh Numba cache. Start timing immediately before production
CLI creation and stop on exit. Measure all mandatory work including tool
startup and inference, excluding file staging, validation and optional
exports. OrthoFinder uses -t 32 -a 32 -S diamond and the full default tree
pipeline. Its group-only arm must pass both -og and --no-fix-files:
3.1.5 defaults fix_files to true and can enter GetOrthologues with -og
alone. Verify cluster equality and absence of tree stages independently.

For both methods report 1 s sampled cgroup anonymous memory as the primary
resident-memory proxy, process RSS sum (shared pages may be counted more
than once) and cgroup memory.peak (also includes cache and preparation).
These include the small launcher. CPU is the task cgroup usage delta less
monitor process time. Other busy cores approximate the host busy CPU
delta minus task usage divided by elapsed time, in logical CPU equivalents
(192 available on this 96-core host). Separately report the summed busy
seconds on the 32 unallocated SMT siblings of the pinned CPUs, divided by
the sample interval. This is a subset of outside activity, not an additional
load or a correction factor. Require a single pinned launcher before
starting the CLI. Check affinity each sample; short-lived processes can
escape observation. Read back the sample digest, clocks, CPU and host
deltas and sampled memory peaks for each eligible run. Shared-host
activity is a reported limitation, not an exclusion. OrthoFinder log times are cumulative
from its first timestamp, at second resolution; OrthoHMM stage times are
internal wall seconds. Neither replaces the common external wall clock.

Run panel_design.py --summarize ARCHIVE PANEL after three blocks, then
with --blocks 6 if required. Describe within-block ratios by median, MAD
and range. Do not treat these small shared-host samples as a significance
test. Compare results only within size.

### Sequential Slurm submission

Use an immutable research checkout with PYTHONPATH set as above. After
final promotion, build both application prefixes independently. Record
the three commit IDs, paths and build logs outside the public repo.
PANEL must not exist. For the reference MAFFT policy:

```sh
python "$TOOLS/panel_queue.py" prepare "$PANEL" "$ARCHIVE" "$BASE" "$NEW" "$OF"
python "$TOOLS/panel_queue.py" dispatch "$PANEL"
python "$TOOLS/panel_queue.py" dispatch "$PANEL" --submit
```

Prepare verifies nested sources and non-scalar Viterbi builds and
records hashes for the programs and assessment scripts. This does not
replace the separate instrumented checks for actual backend dispatch.

Only if the protected gene alignment strategy qualifies and is promoted,
append `--gene-strategy retree2` to **prepare**. This setting passes
`--mafft_gene_strategy retree2` only to new-phy. Reference MAFFT
and all five other arms retain their original commands. Verify the
effective strategy in metrics and the separate gene/marker alignment
modes in provenance. Do not use this switch for screening by changing
an existing freeze. During readback, require a matching job ID, row,
freeze checksum, software hashes and command, including the build prefix.
Use the new panel directory only for this freeze. Dispatch defaults to
preview; --limit N restricts the next submission to N rows. Each job uses
exec, a separate allocation and an afterok dependency within its batch.
Wait for all submitted IDs to be terminal before submitting the next batch.
Do not edit frozen files. Job IDs and commands are retained under jobs/.

After a confirmed failure, inspect logs and accounting. On a justified
retry, repeat dispatch with --retry JOBID --submit. Cancelled dependents
do not count as runs. The failed directory is preserved as jobs/failed-JOBID.
Never retry a validated row solely for its outcome. If jobs/submitting
remains after interruption, reconcile the command with squeue, sacct,
logs and any numbered receipt before resuming. Do not clear an unresolved
submission or assume an absent accounting row indicates failure.

Run panel_design.py --summarize as above. Dispatch with --blocks 6
only when the first three blocks require extension; retain the original
rows and add the complementary three blocks for all sizes. The dispatcher
rechecks the initial results before extending. At final readback inspect
varying_outputs, not just the all-or-none consistency flag. OrthoFinder
tree and pairs retain byte hashes of the rooted tree and per-species
summaries. rooted_topology ignores lengths and sibling order. pair_set
hashes sorted distinct relations expanded from native species-pair tables
and verified in both directions, independent of row order. Quantify any
actual differences before interpreting results. Do not select replicates
based on concordance.

## Acceptance before inspecting candidate predictions

Exact optimizations require identical candidate identities, scores, significant
hits, graph edges/weights, groups, pairs and reconciliation results after
canonicalizing order only. Include ties, empty results, short and very long
sequences, unknown residues, integer overflow, fresh/repeat and CPU-count
checks. Reject any unexplained discrepancy. Compare combined changes too.

For non-equivalent proposals, reject a default if F1 declines by >0.5
percentage points on any of OrthoBench weighted group F1, corrected QfO
VGNC or SwissTrees pair F1, or mean simulation ortholog-pair F1. Inspect
precision/recall separately, per-family and divergence-stratified changes;
investigate systematic losses even below the threshold. Flag losses >0.5
points in elevated-divergence strata for review before promotion. Use prior
simulation conditions and development seeds for screening. Reserve ten fresh
seeds 913754001-913754010 for one final confirmation only; verify no prior
use before generation and never tune on them. YGOB is a transfer check, not
untouched validation. TreeFam-A and the BUSCO-restricted Three Kingdoms
panel are supporting, GO/EC/FAS conditional on coverage. No benchmark-specific
rules. Retain MAFFT/FastTree unless a replacement qualifies.

### Supplementary alignment stress test

After inspecting the first 13 successful development cases (1/244 MAFFT
gene-family alignments gapped), add a separate diagnostic. This is not a
replacement for the development or confirmation simulations. Use the first
two existing variable-length seeds across all seven conditions. Apply one
terminal insertion OR deletion per protein with equal probability, length
3% of the original sequence rounded to nearest (minimum one residue, never
delete the whole protein). Sample insertions from that protein with replacement.
Draw location and direction from a deterministic per-protein stream keyed by
the parent seed and gene identifier, so shared genes receive the same edits
under missing-data projections. Preserve genealogical labels, identifiers and
species; do not inspect truth when drawing edits. This is a sensitivity
analysis of terminal sequence perturbation, not an evolutionary indel model.

Run original and optimized MAFFT plus optimized FAMSA under the same CLI
settings as the development panel. Check exact MAFFT identities and identical
upstream candidates across aligners. Report joint failures and case-level
precision, recall and F1. Flag changes above 0.005 for investigation rather
than revising the primary gate. No reserved confirmation seeds in this screen.

## Screen of a family-size policy

After rejection of both all-family FAMSA and the length-only policy,
screen one further hybrid hypothesis before examining its accuracy.
Reserve MAFFT --auto for species markers, small families (up to 16
sequences) and lengths above 8192. For larger families with no sequence
over 8192 use single-thread FAMSA without refinement. Larger families
have more sequences contributing to the guide tree and higher iterative
alignment costs. This is a hypothesis, not a claim of better alignments.
The 16 boundary is the upper edge of the small power-of-two bins used to
profile work. These eligible families account for about 86% of archived
12-proteome family alignment duration and only about 40% in the smaller
4-proteome sample. Summed durations are not elapsed time.

Use the completed MAFFT and 96699 partitions to construct a diagnostic
only. Require identical rooted species topology, candidate ownership,
sequence files, family-local constraints, and full partition coverage.
Screen by the existing 0.5-point OrthoBench rule. No adjustment of the
size threshold after scoring. This screen does not replace running the
actual policy or validating fresh species and gene trees, pair calls and
transfer to other datasets. No cached output is eligible for timing.

## Alternative aligner screen

After the failed FAMSA screens, compare the installed Kalign 3.4.0
and Clustal Omega 1.2.4 with MAFFT. The 48-family pilot is under way;
no reference-group scores have been computed for these alternatives.
Advance a method only if all 48 alignments preserve tokens and residues,
trees reconcile without failure, and summed alignment + tree elapsed
seconds are at least 25% below the matched MAFFT control. This selects
trials worth the cost of wider validation, not a speed claim. Screen the
faster qualifying option first; consider the other only if independently
eligible and the first cannot advance. Pair changes relative to MAFFT
are not errors against ground truth.

For a full stage replay, use the selected aligner only on unaligned
protein inputs with the 20 standard amino acids or X and maximum length
8192, the same length cap used in the earlier FAMSA screen. Use the
reference MAFFT command for everything else. In particular, 97001
found residue changes with Kalign on both stop-containing test families.
Never delete or replace input letters. Apply the policy to species-tree
markers and gene families alike. Abort on any unexpected identifier,
residue, width or execution failure. Keep LG FastTree with its default
support, search and rate settings. Require the same fresh reconciliation,
partition and pair audits and existing 0.5 percentage point primary F1
gate as other algorithm changes. No threshold adjustment after scoring.

## Cross-policy development simulations

Run the three policies already chosen for the full OrthoBench screen
(one guide tree and no iterations, two guide trees and two iterations,
Kalign with the fixed MAFFT fallback). Compare each with fresh reference
MAFFT on the same optimized CLI build from input through reconciliation.
This is development-only, not a timing panel. Run in rotating order per
case. Use all 70 existing variable-length cases and separately the 14
existing terminal perturbations. No new seeds or reference-specific
rules. Initial smoke cases: terminal index 0 and ordinary index 57
(known missing markers); count exactly once if valid.

Require identical upstream graph and candidate files between arms,
and the new reference to match the previously checked CLI results.
Preserve marker failures explicitly, never impute a score. Apply the
existing mean pair F1 gate to the ordinary panel, with all conditions
represented and no change in completion. Report condition-level and
overall mean paired differences in precision, recall and F1. Flag any
condition dropping more than 0.005 in any metric for review; inspect
smaller systematic losses, particularly divergence. Terminal stress is
supplementary only. Passing this screen alone does not qualify a policy.

## Canonical alignment confirmation

For policies that qualify in the preliminary screens, run fresh from
FASTA with the same native candidate build on both sides. Under separate
sequential 32-core allocations, using the profile environment above:

```sh
python "$TOOLS/profile_cli.py" "$ARCHIVE" "$CONTROL" 12 phy --screen-policy exact
python "$TOOLS/profile_cli.py" "$ARCHIVE" "$TRIAL" 12 phy --screen-policy "$ARM"
python "$TOOLS/canonical_alignment.py" "$ARCHIVE" "$CONTROL" "$TRIAL" "$ARM"
```

ARM is fast_mafft, retree_two or kalign. For kalign add --kalign with
the absolute executable path to the second command. Run the readback
under the same software environment. Compare the exact control to the
frozen baseline with compare_profiles.py --require-raw as well. Do not
use these instrumented runs as final timing. The research override logs
its commands separately: the underlying CLI flags alone describe MAFFT
even when another program actually supplied the alignments.

Check all upstream search, expansion and graph products, seed and
candidate inventories, marker and gene FASTA hashes, alignment rows,
and fresh reconciliations. Reject a mismatched comparison, not just
an unfavorable score. Compare species topology, partitions, pairs and
confidence. Only the complete 12-proteome panel receives a reference
score using both OrthoBench scorers. Other sizes are diagnostics.
Passing the primary F1 margin here alone does not justify promotion.

## Protect the marker alignment stage

One additional development hypothesis before reading the 97593 scores:
changing marker alignments can propagate through a single species
tree to many gene families (97962). The marker stage represented about
1% of summed alignment time in 97128. Test preserving that stage while
accelerating gene alignments. This is motivated by development data,
not an independent confirmation or a claim about the true topology.

Use MAFFT --auto for **every** species-tree marker, including placement
families. For **every** gene-tree alignment use --retree 2 --maxiterate 2,
including families also selected as markers. Both use --thread 1
--anysymbol. Make no changes to FastTree, rooting, reconciliation,
membership constraints or upstream calculations. No taxon, sequence
length, reference family, score or benchmark-specific exceptions.

Compare against the existing all-auto and all-retree_two development
arms. A diagnostic may combine verified all-retree_two raw gene trees
with newly inferred auto marker trees on identical candidates, but
must redo rooting, reconciliation and membership filtering, explicitly
report reuse and never count that as fresh timing. Require exact
control marker inputs, alignments, matrix and species tree. Changes
in final pairs and confidence are not in themselves gains or losses.
Evaluate scores against the same all-auto reference, never against a
lower-performing alternative. Keep all existing primary and condition
gates, supporting checks and fresh canonical requirements. If both
policies qualify and the protected version retains the runtime target,
prefer it for preserving the reference species inference. If neither
qualifies, retain the all-auto reference. No new public mode.

## Sequence-only development and final confirmation

For the development check run simulation_sequence.py ARCHIVE BASE NEW DEST
and then repeat with --read. Use the 70 previously examined variable-length
cases. Both fresh Seq arms use four cores, full high sensitivity and
canonical collection, without trees. Require --require-raw level agreement
on search, expansion and all eight scientific files. Recompute precision,
recall and F1 from cross-species co-membership, not inferred gene-tree
pairs. Check the archived Seq predictions against their own receipts
separately. The three historical failures of species-tree inference do
not remove those cases from Seq. These are instrumented accuracy checks.

The ten reserved master seeds above constitute one untouched confirmation
panel. Do not even materialize length maps until the methods are fixed,
the source, commands and predeclared design have been committed, and
existing simulation inventories and run histories checked for prior use.
Record the freeze identifiers and check both build digests against the
timing freeze. No tuning, replacement draws or success-based exclusions.
Apply the generation design of ../results/PUBLICATION_VARIABLE_LENGTH_PROTOCOL_20260916.md
with only the master seeds replaced. Use its 40 native simulations and
three baseline-derived conditions per seed. Require the 20 paired
history checks and verify the length assignments and input inventories.
Do not pool these results with development or terminal perturbations.

This is a new paired regression check against frozen 376c0a70, not a
replacement for the historical four-method simulation study. Run both
original and frozen optimized Seq and Phy fresh on every case, matching
the settings used for timing except the four-core allocation. Report
case means, paired changes, counts of completed runs, reasons for failures
and all exclusions by method and condition. Apply the existing 0.5-point
F1 gate within each mode over all jointly scored cases. Use gene-tree
ortholog pairs for Phy and cross-species co-membership for Seq. Do not
drop a case from one mode for failure of the other. Do not impute scores
for failures; mark the paired estimate as conditional. Treat any new
failure as a regression; investigate any recovery separately. Require
identical completed predictions for exact optimizations even if F1 is
unchanged. Inspect precision and recall in all seven conditions. Report
the number of independent master seeds; related conditions from the
same history are not independent replicates. No broad superiority claim
from these small simulations alone.

### Confirmation materialization

Use the clean research checkout from the timing freeze. Before drawing
anything, inspect historical simulation manifests, run inventories, logs
and prior experiment scripts for seed reuse. Stop on evidence of use.
Prepare a review JSON outside the checkout with these fields:

- base, new, research: full frozen Git revisions.
- timing_sha256: SHA256 of PANEL/freeze.json recorded at preparation.
- builds: base and new package fingerprints. Use confirmation.build_digest
  on each independently recorded files_in(prefix / "orthohmm") inventory
  from the corresponding clean build, not from the timing receipt.
- history_check: scope and results of the manual prior-use check, including
  any gaps. prior_use: JSON false only if that review was satisfactory.
- manifests: ordered list of {path, sha256} records with absolute paths:
  fixed development v1 first, variable v2 next, then any variable v2
  regenerations. Check smoke and other runs in the manual review.

Under the pinned simulator environment (PYTHONHASHSEED=0, one thread
per math library, no inherited PYTHONPATH), run once:

```sh
"$ZPY" "$TOOLS/confirmation.py" "$PANEL" "$REVIEW" "$ZOMBI"
```

This checks timing package inventories, simulator seed assignments,
review and checkout, but cannot verify the manual search or provenance of
the supplied application revisions independently. Preserve the printed
manifest hash and original review. Do not overwrite or restart a partial
panel. For each label use run_simulation_generation.py with --panel
PANEL/confirmation, its --manifest and --manifest-sha256, --run LABEL
and --evidence PANEL/confirmation/execution/LABEL. Then run
verify_simulation_histories.py with the same panel, manifest and checksum
and a fresh --output. Recheck the timing freeze before inference.

Run the post-generation input readback with the research Python:

```sh
python "$TOOLS/audit_simulation_inputs.py" "$PANEL/confirmation" "$MANIFEST_SHA256" "$PANEL/confirmation-inputs.json"
```

Use the original materialization checksum, not a newly computed replacement.
Keep the printed inventory digest. Require all 40 native generations and
their output receipts, all 20 within-seed history comparisons and all 70
dataset records. Verify length assignment hashes against the manifest
and recompute the expected length of every extant sequence, including
the derived datasets. Check family membership and truth pair endpoints
against the actual sequence inputs. A missing native case fails the audit.
If a derived projection is explicitly inapplicable in the verified
generation evidence, retain the reason in the inventory, omit it from
both arms and report the denominator. Never redraw or impute that case.
The --development switch only accepts the original variable-length v2
manifest; it cannot switch off the freeze check on the confirmation panel.

### Paired case execution

For either MAFFT workflow, use the same immutable research
checkout and Python as the timing freeze. In separate four-core jobs:

```sh
python "$TOOLS/confirmation_cases.py" "$PANEL/confirmation" "$PANEL/confirmation-inputs.json" "$RUNS" "$INPUTS_SHA256"
python "$TOOLS/confirmation_cases.py" "$PANEL/confirmation" "$PANEL/confirmation-inputs.json" "$RUNS" "$INPUTS_SHA256" --read
```

RUNS is a fresh directory outside the source checkout. INPUTS_SHA256
is the checksum printed by audit_simulation_inputs.py. Keep the panel,
all builds and the inventory unchanged. Neither --development nor
--indices is for confirmation. Run in seed-major, then condition order,
alternating forward and reverse execution of base Seq, new Seq, base
Phy, new Phy. The runs are instrumented for accuracy, not speed. Require
the same search, expansion and graph evidence across all four arms and
candidate families across Phy arms, including disconnected-marker cases.
Recompute all completed scores and output inventories from disk. Inspect
case-level and condition-level shifts, not just the overall F1 gate.
Use the frozen gene_strategy for new Phy only. Neither a strategy
override nor a research alignment hook is allowed on confirmation.
Verify requested and effective settings and the MAFFT/FastTree executables.
On complete Phy runs check each alignment and tree command by role, all
alignment IDs, ungapped residues and widths, and identical family inputs,
marker files and inferred species tree across arms. Require exact Seq
outputs always, and exact Phy outputs under auto. Under retree2 allow
different gene alignments, trees and downstream assignments only; apply
the same prospective paired accuracy and failure criteria above.
To exercise the CLI on the original development panel only, use
--development BASE NEW --development-strategy retree2 with or without
--indices. Exercise auto as a negative control. Do not combine partial
pilots with complete panels or treat development as independent evidence.

## Development screen: selective MAFFT refinement

Compare against the protected-marker retree2 trial, not the slower
all-auto pipeline. Only for gene trees, try --retree 2 --maxiterate 0
if ALL conditions hold: 3-32 proteins, all standard amino acids,
minimum length at least 50 and at least 90% of maximum, at least
half of each protein's overlapping tripeptides distinct, and every
pair's set Dice coefficient for tripeptides at least 0.25. The last
two checks are conservative proxies for complexity and similarity,
not identity or evolutionary distance estimates. Bound pairwise work
by family size. Otherwise retain --retree 2 --maxiterate 2. Always
keep --auto on markers, one thread per alignment, --anysymbol,
unchanged FastTree LG and reconciliation. No use of identifiers,
truth, species, alignment scores or past timing in routing.

First measure the fraction of protected family alignment + tree work
eligible in the 4- and 12-proteome profiles. Subtract selection time.
Use fresh paired MAFFT and tree calls on up to 48 eligible families
per panel at evenly spaced midpoints by residue count, alternating
order. If fewer, test all. Reproduce the original alignment and tree
hashes in the control; validate tokens, residues and widths. Compare
rooted groups and pairs before membership constraints, not accuracy.
Estimate aggregate potential from eligible fraction times relative
paired savings in combined elapsed sums less routing overhead. This
is a diagnostic projection, not whole-pipeline timing.

Advance only if the 12-proteome estimate exceeds 2% of total external
family work, the four-proteome estimate is positive, both paired CPU
sums improve and neither arm has any validation failure. This requires
more than a few milliseconds saved in already cheap families. Do not
relax the rule after observing results. For advancement require the
existing matched fresh canonical tests and biological gates against
auto as well as comparison to protected retree2. Keep the independent
confirmation panel sealed and do not introduce a new public mode.

## Previous evidence and decisions

- PERFORMANCE_OPTIMIZATION.md: numeric graph processing and pre-IPC filtering
  already shipped. Adaptive cap and reduced-alphabet screens are not exact.
- October Viterbi terminal decisions: boundary-only clearing deserves wider
  validation; the center recurrence was rejected. Do not assume a kernel
  speed gain translates into an end-to-end gain.
- October shared runs: search and profile expansion dominate Seq. Family file
  timestamps suggest alignment dominates Phy family work, not reconciliation.
  Concurrent job durations do not sum to wall time.
- First baseline smoke 96107 stopped at missing output directory. Exclude;
  pre-create fresh output directories. Never silently reuse an old result.
