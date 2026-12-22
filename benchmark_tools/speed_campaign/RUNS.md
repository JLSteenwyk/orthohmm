# Diagnostic log

This is development work. No entry below is a final runtime comparison.
Keep raw outputs outside Git. Application and archive point to separate
worktrees of JLSteenwyk/orthohmm. The scripts here are research-only.

**Alphabet correction:** Through research b6807dde the stand-alone
prefilter and real-candidate Viterbi sampling scripts inherited the
reduced prefilter alphabet. These are stress tests, not the initial
CLI candidate distribution. See "Full-alphabet repeats" below. The
production CLI profiles and full-stage replays were not affected.

## Frozen build and input profiling

Use absolute paths for ARCHIVE (data-bearing archive worktree), APP (clean
application worktree at the revision being tested), TOOLS (directory of this
file) and WORK (new scratch directory). In APP, with an empty build destination:

```sh
ORTHOHMM_CPU_TARGET=native python setup.py -q build_py --build-lib "$WORK/base"
```

From WORK, not a source tree, submit sequentially with Slurm on bizon
(32 cores, --hint=nomultithread, 128G). Replace SIZE with 3, 4, 8 or 12.
Run the following inside that allocation:

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 NUMBA_NUM_THREADS=4
export CUDA_VISIBLE_DEVICES="" PYTHONHASHSEED=0 NUMPY_MADVISE_HUGEPAGE=0
PYTHONPATH="$WORK/base" python "$TOOLS/profile_cli.py" "$ARCHIVE" "$WORK/base-$SIZE-phy-nohp" "$SIZE" phy
```

The CLI metrics are process-tree observations inside the program. Trace sums
are accumulated durations over overlapping workers; they are not stage wall
times. The diagnostic hooks incur overhead and are excluded from final timing.
Use profile.json for exact candidate and hit comparisons by directed pair.

Smoke 96108 (3 bacterial proteomes, arrival order) completed in 96.06 s
inside the CLI. Instrumented canonical profile 96110 observed the eight-lane
C scorer on all 9 comparisons, 201 gene family alignments and 200 species
tree alignments. These two smoke jobs and 4-proteome profile 96112 used
the host's default NumPy huge-page advice. Neither is a dedicated timing.

## Shared host memory pressure

Following a 180 s subprocess timeout in the tiny standard-mode integration
test, a 32 MiB fill/free probe alternated NumPy advice off/on/on/off/on/off.
Wall seconds were 0.065, 7.409, 9.973, 0.077, 6.550, 0.068. This was a
local allocator symptom, not an algorithm effect. As a prospective control
set NUMPY_MADVISE_HUGEPAGE=0 for all subsequent comparison arms. Do not
change host settings. Queued 96117 and 96118 were canceled before starting
and replaced by 96150, 96151 and 96152 (4/8/12 with the same setting).

## Residue translation (application f394c737)

Hypothesis: replace Python per-character dictionary access with a table.
The ASCII replacement byte maps to sentinel 20; bytearray preserves writable
storage. Check all 256 byte values and non-ASCII positions. Run the following
on one physical core with the original and new application source paths:

```sh
OPENBLAS_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 python "$TOOLS/check_encoding.py" "$ARCHIVE" "$ORIGINAL" "$APP"
```

Both probes matched every ID, offset, length, datatype and residue across
251,378 OrthoBench and 6,432 bacterial proteins. Alternate which version reads
first per file. Rows are single passes summed over input files, not replicates.

| Slurm job | NumPy advice | Input | Reference wall s | Candidate wall s | Reference CPU s | Candidate CPU s |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| 96141 | default | bacteria | 0.707 | 0.097 | 0.678 | 0.097 |
| 96141 | default | OrthoBench | 53.139 | 23.881 | 52.105 | 23.671 |
| 96153 | off | bacteria | 0.584 | 0.067 | 0.584 | 0.067 |
| 96153 | off | OrthoBench | 27.068 | 2.959 | 26.238 | 2.874 |

With advice disabled the application passed 150 focused tests (sequences,
profiles, search reference kernels, routing, builtin mode integration).
Keep the change on the feature branch pending full-pipeline parity and
resource checks. Do not extrapolate input-stage ratios to overall speed.

## CPU kernel screening

Hypotheses: the DP loop overwrites current row interiors before reading
them, so initializing both boundaries should suffice. VBMI-capable CPUs
can use in-register signed byte lookups instead of gathering int32s.
Compile each candidate separately against the original source. The scalar
reference and two SIMD implementations agreed on all 9,212 query-target
pairs across six synthetic shapes per trial, including nonuniform insert
scores and partial lane groups. See kernel_pairs_20261221.tsv for all
alternating pairs. Report median candidate/reference CPU ratios per shape,
not averages over heterogeneous shapes. Independent jobs used different
cores under contention; do not infer additivity from between-job changes.

| Job | Candidate source | Flags beyond common native flags | Per-shape CPU ratios |
| --- | --- | --- | --- |
| 96210 | 376c0a70 | boundary only | 0.920-0.960 |
| 96212 | c4e9676a | none | 0.566-0.748 |
| 96218 | c4e9676a | boundary only | 0.494-0.613 |

Run in a fresh work directory with one physical core. Omit the final
option for the lookup-only trial. SOURCE and ORIGINAL_C point to
orthohmm/search/csrc/hmm_viterbi.c in the indicated worktrees.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 python "$TOOLS/kernel_trial.py" "$ORIGINAL_C" "$SOURCE" "$WORK/trial" --define HMM_VITERBI_BOUNDARY_CLEAR_ONLY=1
```

Build the combined diagnostic like base from c4e9676a, then install the
96218 trial's candidate.so as its search/csrc/hmm_viterbi.so. This is not
a public release build. Run compare_profiles.py REFERENCE_DIR CANDIDATE_DIR
after each diagnostic. This requires exact directed comparisons and byte
equality of hits, edges, clusters, proposed mergers, final groups, inferred
species tree, gene trees, events and pairs. The standalone kernel trials
do not establish CLI speed, full output equivalence or biological accuracy.

## Single-core aligner screen (96230)

Hypothesis: faster alignment can reduce total tree costs. Using base
376c0a70 and the environment above (OMP_NUM_THREADS=1, one core), run:

```sh
PYTHONPATH="$WORK/base" python "$TOOLS/alignment_pilot.py" "$ARCHIVE" "$WORK/align" --famsa "$FAMSA"
```

Sample 48 midpoint ranks by input file size among archived reconciled
families in the 12-proteome run 24. Cycle all six tool orders eight times.
Use one thread, MAFFT 7.525, FAMSA 2.5.2 and the same FastTree -lg.
All 144 runs passed token, rectangularity and ungapped residue checks.
See alignment_96230.tsv (time in seconds, order within family). Summed
wall times exclude reconciliation; no replicated or whole-pipeline claims.

| Method | Alignment | FastTree | Families with changed groups | Families with changed pairs | Lost / added pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| MAFFT --auto | 210.49 | 57.52 | 0 | 0 | 0 / 0 |
| MAFFT --retree 1 --maxiterate 0 | 42.63 | 61.27 | 5 | 16 | 156 / 100 |
| FAMSA | 29.80 | 58.51 | 5 | 13 | 128 / 191 |

Compare raw reconciliations to the 4,054 MAFFT pairs, before satellite
constraints, with fixed archived species tree (SHA256
61ba4deadbc1f1e357b892bad11ac6b605e0495393816f077badaeb35b183878).
Changes are disagreements, not errors. Reject both as exact replacements.
Prioritize FAMSA for full accuracy screening including marker-tree inference;
retain MAFFT as default. One core is not representative of 32-core throughput.

## Family scheduling and full-stage validation

4-proteome frozen profile 96112 (original allocator settings, shared host):
2,512.79 s CLI wall, 26,722.48 s user and 4,769.31 s system CPU, 4.695 GiB
sampled peak process-tree RSS. Stages: search 802.58 s, profile expansion
324.97 s, phylogeny 1,315.51 s. Inside search the 16 directed calls used
7,753 CPU seconds for Viterbi and 4,251 for prefiltering. Summed durations
of 3,951 gene alignments and tree builds were 29,274.57 s and 3,866.55 s;
the 200 marker alignments and species-tree build were separate.

Hypothesis: scheduling residue-heavy families first shortens the tail.
Run schedule_replay.py PHY_DIR on fresh uncheckpointed phylogeny folders.
Hold elapsed times from FASTA and checkpoint mtimes fixed; assume immediate
dispatch on the next free core. Compare original order, descending residues
and one large job per 16 starts. The oracle ranks by measured duration.

| Run | Families | Observed span s | Original model s | Descending s | Interleave16 s | Oracle s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 96112 | 3951 | 1211.6 | 1211.0 | 1088.9 | 1088.9 | 1088.9 |
| archived run_24 | 8681 | 1352.7 | 1352.3 | 1325.0 | 1377.9 | 1325.1 |

Defer reordering. Descending increased maximum concurrent input residues
from 959,497 to 1,543,712 and 2,092,233 to 4,513,293 respectively (a load
proxy, not RSS); spreading out heavy starts regressed the larger case. The
model ignores interference and is not an observed performance gain.

To isolate the effect of the aligner, use a clean build of e55ea301, 32
cores, 128 GiB, the environment above with OMP_NUM_THREADS=1, and separate
new destinations. Set ALIGNER to the path to famsa (96291) or mafft (96292).
RESEARCH is the research worktree containing benchmark_tools. Run the
research test suite with the same PYTHONPATH:

```sh
export PYTHONPATH="$WORK/align-e55ea301:$RESEARCH"
python -m unittest discover -s "$TOOLS" -v
python "$TOOLS/replay_orthobench.py" "$ARCHIVE" "$DESTINATION" --aligner "$ALIGNER"
```

Freeze run_24 expanded candidate families and all 8,440 membership
constraints. Infer marker and gene trees anew, reconcile, apply membership
rules, check full partition, then compare independent and official scores.
Verify the fresh MAFFT control against archived products before interpreting
the FAMSA comparison. These replays exclude sequence inference and cannot
be used as end-to-end timings.

## Ungapped re-ranking (application 93219dc2)

Hypothesis: the three diagonals all span exactly the shorter sequence.
Read that protein once and interleave three independent score recurrences.
Initial prototype 96297 used a per-step unknown-residue branch and a shared
maximum. Reject: median paired candidate/reference CPU ratios 1.020
(bacteria) and 0.974 (OrthoBench subset). Second trial also separated
the maxima and expanded the 20 x 20 matrix into one 64 KiB byte-pair
lookup per batch, filling every other entry with the original -4 penalty.
No top-K, substitution, frequency or threshold settings changed.

Run from scratch using the same environment as the full-stage replay. REF
and CAND are paths to orthohmm/search/csrc/kmer_prefilter.c from 376c0a70
and 93219dc2. Timed calls include query remapping but exclude loading,
compilation and target index construction. First two files alphabetically
per panel, evenly spaced query rows against the entire target. Benchmark
four pairs in alternating order after a single-thread reference. Use
--count 240 --threads 4 --reverse instead for the second run.

```sh
python "$TOOLS/prefilter_trial.py" "$ARCHIVE" "$REF" "$CAND" "$DESTINATION" --count 160
```

| Job | Threads | Panel | Queries | Target proteins | Median CPU ratio | Median wall ratio |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 96301 | 1 | bacteria | 160 | 2408 | 0.807 | 0.803 |
| 96301 | 1 | OrthoBench | 160 | 20257 | 0.816 | 0.816 |
| 96302 | 4 | bacteria | 240 | 985 | 0.780 | 0.811 |
| 96302 | 4 | OrthoBench | 240 | 20191 | 0.901 | 0.894 |

See prefilter_pairs.tsv, durations in seconds. All ordered IDs and offsets
matched the single-thread reference in each attempt (80,000 candidate
positions across the four distinct samples). Thread count and direction
vary together; these are not scaling estimates. Passed 161 focused tests
including asymmetric matrices, sentinel bytes, tied scores and both thread
counts. Retain on branch pending whole-pipeline parity and memory checks.
Job 96312 uses the normal native build from 93219dc2, without the optional
boundary-only Viterbi flag, on the bacterial CLI profile.

## Wider rolling Viterbi (application b8db5ff3)

Hypothesis: 16 independent int32 targets in AVX-512 can share a profile
and keep only two column states by precomputing the next diagonal match
and next vertical deletion. Initial job 96348 failed exactness on 68 of
1,000 band-1 pairs: an old diagonal survived when the left edge advanced
and then repeated. Reject. Consume and invalidate the left boundary on
each row, and add a regression with mixed lengths, signed nonuniform
inserts, shuffled pairs and repeated band edges.

Use the same environment and clean native build of e55ea301 for candidate
preparation as the alignment replay, without changing prefilter settings
between arms. REF is the C Viterbi source from 93219dc2 (eight lanes with
VBMI); CAND is from b8db5ff3. One-core jobs 96349 and 96352 used the same
scoring implementation before addition of the width query (C source SHA256
d312fced88689daa1d9d6a6eb7c2472507768bc110d2ac84b2d0e56b451953d2).
For the forced eight-lane control 96353 append --define HMM_DISABLE_BATCH16=1.
Use distinct empty destinations for each command:

```sh
python "$TOOLS/kernel_trial.py" "$REF" "$CAND" "$SYNTHETIC"
python "$TOOLS/viterbi_proteomes.py" "$ARCHIVE" "$REF" "$CAND" "$ONE"
python "$TOOLS/viterbi_proteomes.py" "$ARCHIVE" "$REF" "$CAND" "$FOUR" --threads 4
```

Synthetic job 96349 matched scalar on all 9,212 pairs, median paired CPU
ratios 0.424-0.859 by shape. Forced-eight control 96353 also matched.
Real inputs: first two files alphabetically per panel, both directions,
160 evenly spaced queries each against full targets. Use actual prefilter
IDs, profiles and stable length order. Time only the scoring kernel, not
candidate generation, sorting, Python dispatch or output. Each trial checks
against single-thread scalar. Jobs 96352 and 96359 gave identical score
hashes for all 64,000 pairs. See wide16_scores.tsv and wide16_pairs.tsv
(seconds, zero-based replicate; alternate reference-first and candidate-first).

| Query | 1 thread CPU ratio | 4 threads CPU ratio | 4 threads wall ratio |
| --- | ---: | ---: | ---: |
| 008931845.1 | 0.557 | 0.536 | 0.534 |
| 025152405.1 | 0.548 | 0.581 | 0.550 |
| Caenorhabditis | 0.591 | 0.567 | 0.561 |
| Canis | 0.578 | 0.587 | 0.570 |

The local native build reports width 16, forced fallback 8. Focused native
and reference tests: 356 passed, 2 skipped. Keep on the feature branch,
pending fresh whole-CLI profiles 96368 and 96369 and resource checks.

## Expansion audit and cache decision

Job 96150's 16 worker comparisons yielded 32 parses, 16 index builds and
16 profile builds. With the allocator control these took 78.14, 23.15 and
8.17 CPU seconds, versus 4,829.39 prefilter and 8,592.08 Viterbi. Even
eliminating all preparation is below 1% of these summed worker costs.
Defer persistent caches until larger inputs demonstrate a better trade-off.

From 96376 (new three-proteome frozen reference), profile_cli additionally
records raw profile-expansion candidate and self-threshold pair/score
fingerprints. The expansion.* timers include nested calls; never sum them.
compare_profiles.py now requires this trace unless --allow-legacy is
explicit. Earlier jobs 96110, 96112 and 96150 lack expansion traces: they
support partial comparisons only. Do not claim full raw-score equivalence
from these profiles alone.

## Software and timing preflight

Local checkout verification used scripts/build_ci_checkout_kernels.py
on an isolated application checkout (no inherited binaries, no nvcc on
PATH) followed by make test.coverage with coverage 7.16.2. Job 96331
(93219dc2) passed 1,567 unit tests but failed four legacy integrations:
the system's MCL 2.0 rejects --abc. Confirmed by a standalone two-edge
probe. Set ORTHOHMM_TEST_MCL to MCL 14-137 in the local OrthoFinder
distribution for 96367 (b8db5ff3): 1,591 unit tests and 21 integrations
passed. Skips: missing retained recovery receipts, AVX2 in scalar
checkout, CUDA unavailable. Application line coverage 5,832/6,350 (91.84%).
This is a local Linux result, not remote or macOS CI.

The staged-input audit confirmed the four-, eight- and twelve-proteome
panels are strictly nested by both names and SHA256. panel_check applied
to archived full OrthoFinder run_02 verified 73,266 genes and 24,489
post-phylogeny groups; this partition differs from the initial MCL product.
Pilot 96390 requests pre-phylogeny grouping only, 96391 full OrthoFinder
and 96392 OrthoHMM b8db5ff3 with FAMSA. All use --diagnostic, size 3.

## Bounded prefilter selection (application 3fab7ea5)

Hypothesis: avoid sorting all targets and all extension scores. Determine
the Phase A threshold from the integer-count histogram and fill cutoff ties
in target-ID order. Process targets in database order and keep a min-heap
of packed extension-score/inverted-ID keys. Sort only that heap at the end.
The heap is bounded by the requested result count; the temporary histogram
by 32,768 entries. This does not imply a whole-application RAM reduction.

Repeat prefilter_trial.py as above with b8db5ff3 as reference, 3fab7ea5
as candidate. 96399 and 96402 tested before allocation-failure handling;
96404 tested the final C source. The benchmark uses the same Python wrapper
from e55ea301 for both libraries, so it excludes the new error guard.
See bounded_pairs.tsv (seconds, four alternating pairs per row below).

| Job | Threads | Direction | Queries per panel | Bacterial CPU / wall ratios | OrthoBench CPU / wall ratios |
| --- | ---: | --- | ---: | ---: | ---: |
| 96399 | 1 | forward | 160 | 0.835 / 0.833 | 0.829 / 0.830 |
| 96402 | 4 | reverse | 240 | 0.949 / 0.937 | 0.894 / 0.883 |
| 96404 | 4 | reverse | 480 | 0.978 / 0.990 | 0.870 / 0.971 |

All candidate lists and pointers matched. Wall-time reversals under load
and the near-tie in the larger follow-up limit conclusions. Retain pending
CLI evidence. 170 tests passed including an independent full-sort oracle,
counter saturation and injected workspace failures. The native extension
now reports failed allocations rather than silently returning no matches.
Profile 96406 uses the combined candidate (native build, MAFFT).

## Narrow SIMD with wide retry (24d4ab7a)

Hypothesis: double lane occupancy without approximating the score. For
zero match-transition cost, nonpositive bounded gap transitions and
uniform -1 insert emissions, only the match state can raise the maximum.
Clamping deeply negative paths is harmless under local restart at zero.
Recompute any saturated batch using int32, and avoid narrow scoring
outside the supported length and model ranges. Band centers use quotient
and remainder updates bounded by the 16-bit length restriction.

Use the same reference-scalar check and commands as wide16, but now REF
is the Viterbi C source from b8db5ff3 and CAND is from 24d4ab7a. Trial
96432 used kernel_trial.py; trial 96433 used viterbi_proteomes.py
--threads 4. Run narrow_stress.py REF CAND NEW_DIR on one physical core
(96440). Synthetic results matched all 9,212 pairs; randomized stress
checked 20,473 more, including positive transitions and shuffled lengths.
410 focused tests passed, 2 skipped; checked both sides of INT16_MAX,
score overflow and out-of-range transitions. Trial 96433 reproduced the
four wide16_scores.tsv hashes. See narrow_pairs.tsv for paired seconds.

| Query | Median CPU ratio | Median wall ratio |
| --- | ---: | ---: |
| 008931845.1 | 0.765 | 0.767 |
| 025152405.1 | 0.736 | 0.729 |
| Caenorhabditis | 0.795 | 0.790 |
| Canis | 0.704 | 0.690 |

The two synthetic shapes with variable insertion emissions stayed on the
wider arithmetic path (CPU ratios 0.977 and 0.990). The other four shapes
ranged from 0.634 to 0.721. All are kernel measurements, not pipeline
speedups. Retain pending combined CLI and memory checks (96443).

### Alignment tail diagnostic (96450)

Run alignment_pilot.py ARCHIVE NEW_DIR --famsa FAMSA --slow-profile
base-4-phy-a --families 6 on one core. The six longest MAFFT alignments
from the four-proteome profile (96112) summed to 2698.77 worker-seconds.
With the archived species tree fixed, verify reference tree hashes and
all aligned residues; alternate the order of the two new alignments,
rebuild their FastTree trees and compare before membership constraints.

| Alternative | Alignment seconds (sum) | Pairs removed | Pairs added | Families with changed raw groups |
| --- | ---: | ---: | ---: | ---: |
| FAMSA | 35.61 | 99 | 73 | 6/6 |
| MAFFT --retree 1 --maxiterate 0 | 20.57 | 99 | 109 | 6/6 |

Neither is an exact replacement: both changed pairs in every family.
Differences from the reference are not biological errors. Timings are
diagnostic, not matched ratios: the slowest families were intentionally
selected and the MAFFT reference was collected under parallel load.

### Production runner smoke tests, not primary timings

Three bacterial proteomes, 6432 genes, one fresh run each in this order,
32 physical cores / 128 GiB. Zero observed affinity violations or OOM kills.
OF3.1.5 MCL hashes agree. Only group-only output matches its MCL partition;
full OF logged MSA/trees, STRIDE and reconciliation. OH used wide16 and
FAMSA, not the final candidate. Do not infer general speedups or memory
differences from this single, heavily contended series.

| Job | Configuration | Wall s | CPU s | Task peak bytes | Other busy cores |
| --- | --- | ---: | ---: | ---: | ---: |
| 96390 | of-seq | 49.98 | 110.81 | 343564288 | 188.4 |
| 96391 | of-phy | 103.29 | 337.62 | 566673408 | 186.9 |
| 96392 | new-phy | 59.69 | 374.40 | 1667502080 | 182.2 |

### QfO phylogeny-only screening

Run replay_qfo.py ARCHIVE NEW_DIR --preflight (one core, 96497 and
96504). Both validated the identical 78 proteomes, 40169 constraints
and 704 local scorer records. Corrected factorial p1_c1_r1 archived
precision/recall/F1: VGNC .999339/.821426/.901690, SwissTrees
.955177/.739341/.833513 and supporting TreeFam-A .959110/.452464/.614864.

Run with --aligner PATH instead (32 cores) to rebuild all trees without
checkpoints, then --score REPLAY_DIR in another fresh directory (8 cores)
for offline assessment. Use absolute archive and executable paths; each
invocation runs inside a separate Slurm job. Reject mapping loss, mismatched
participants, modified products or inputs. Review every primary precision
and recall delta and reject F1 losses above 0.005 on either primary QfO
endpoint, irrespective of supporting scores. These are development screens,
not independent end-to-end validation. No aligner promoted.

### CLI diagnostics with huge pages disabled for NumPy

All profiles use NUMPY_MADVISE_HUGEPAGE=0 here. Four-proteome frozen
repeat 96150 took 2946.46 wall s (29365.60 user + 3556.50 system s;
4.660 GiB peak process-tree RSS). Search, profile expansion and phylogeny
were 901.26, 348.98 and 1656.40 wall s. compare_profiles.py with
--allow-legacy against 96112 matched 16 directed comparisons, 29041192
candidates, 1315469 hits and 11870 files; expansion score traces were
not yet enabled. Same limitation for 96110 vs 96376.

For each build below run compare_profiles.py base-3-phy-nohp
BUILD-3-phy-nohp **without** --allow-legacy. All six matched 96376
on nine directed comparisons, 1458013 candidates, 20495 hits, expansion
pair IDs and raw scores (111317 + 1761), and 620 files. MAFFT and FastTree
were unchanged throughout. Single profiles, neither paired replicates nor
a basis to select by wall time. CPU = user + system seconds. Process-tree
RSS includes shared pages; do not compare it to cgroup memory peaks.

| Job | Build | Wall s | CPU s | Search CPU s | Expansion CPU s | RSS GiB |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 96376 | base | 133.81 | 997.29 | 300.79 | 153.77 | 3.408 |
| 96202 | encoder | 63.85 | 762.49 | 272.04 | 126.56 | 3.412 |
| 96227 | combined | 101.14 | 792.85 | 159.95 | 122.64 | 3.418 |
| 96312 | prefilter | 121.25 | 868.39 | 199.89 | 141.18 | 3.389 |
| 96368 | wide16 | 123.28 | 781.51 | 128.01 | 132.14 | 3.442 |
| 96406 | bounded | 101.20 | 738.11 | 127.31 | 128.57 | 3.405 |
| 96443 | narrow32 | 89.29 | 705.30 | 102.81 | 127.53 | 3.429 |

Local make test.coverage (96507) for 24d4ab7a with baseline CPU kernels:
1654 unit and 21 integration passed, three skipped, line coverage 91.85%.

### Reduce SIMD work on heterogeneous targets

Hypothesis: fixed 32-lane packing leaves long targets for scalar scoring.
Use the narrow32 commands above with reference 24d4ab7a. Reject padding
the last 3-31 targets unconditionally (96508-10): CPU time fell on both
bacterial samples but rose by 41% and 48% on the two eukaryotic samples.
Source digest 8cdbcd23513396e3aa3b319146b93b14a4b5ec5c772a2908490abaf2ebd9685a.

Instead minimize expected total band union over length-sorted batches.
The score bands themselves are unchanged. Data: batching_pairs.tsv,
alternating order starting with reference. Real-proteome trials use
viterbi_proteomes.py; ratios are median candidate/reference. 96511-16
use the prototype (digest ada31489fd8c100338da955dc59c9fc1b1a3b405a7ac9fc87b56eab9a4607ebf);
96527 uses 0ebf0a7c after naming the stack bound and simplifying the
count guard. All scores checked against independent scalar execution.

| Job | Threads | Queries/direction | CPU ratios, in input order | Wall ratios, in input order |
| --- | ---: | ---: | --- | --- |
| 96511 | 4 | 160 | .968 .868 .953 .958 | .978 .867 .939 1.368 |
| 96514 | 1 | 160 | .911 .794 .958 .932 | .911 .792 .957 .933 |
| 96516 | 4 | 320 | .856 .867 .946 .972 | .926 .998 .758 .941 |
| 96527 | 4 | 160 | .872 .795 .919 .947 | .918 .788 .923 .948 |

The initial fourth wall-time reversal did not recur; the host is shared.
Not a claim of consistent wall-time benefit. Synthetic kernel_trial.py
(96512) and narrow_stress.py (96513) matched 9212 and 20473 pairs.
413 focused tests passed, two skipped, including guard regions and
saturated partial groups. Retain for CLI validation (96529).

### Unweighted profile construction (1d464b4c)

In 96150 parse/encode, k-mer indexing and initial query profile building
together took ~118 summed CPU seconds against >13000 in candidate filtering
and Viterbi. Defer retaining large indexes across comparisons. Instead,
profile the MSA-based expansion step. Use one physical core and the
candidate_fastas directories from the frozen three- and four-proteome
profiles, sorted by file size then name, sampling 60 midpoint quantiles.
These are representative profile inputs, not actual expansion clusters.

Run pssm_trial.py DIRECTORY NEW_JSON in the native 0ebf0a7c and 1d464b4c
builds. Isolated four-proteome sample (96533 vs 96550): peak process RSS
96460 vs 96436 KiB, total construction 15.81 vs 2.10 s. The original
PSSM calculation accounted for 13.66 s. Vectorize up to 1024 columns
at once without changing amino acid accumulation order.

For paired comparisons use the new build with --repeats 2 --reference
OLD_BUILD/orthohmm/search/msa_profile.py, alternating which runs first
by family and repeat. All returned profile fields matched. Sum of wall
seconds over both repeats (not CLI timings); per-family times and input
digests in pssm_pairs.tsv.

| Job | Proteomes | Columns per repeat | Old PSSM | New PSSM | Old build | New build |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 96546 | 4 | 31486 | 26.806 | 0.507 | 30.484 | 4.353 |
| 96547 | 3 | 24102 | 20.752 | 0.446 | 22.322 | 2.147 |

259 tests passed, one skipped, including masks, all 11 matrices, ties
and multi-block inputs. Retain pending complete pipeline check 96553.

### Development simulations: paired CLI accuracy screen

Use simulation_screen.py ARCHIVE BASE CAND FAMSA NEW_DIR with native
376c0a70 and 1d464b4c build prefixes. One job with four physical cores
and one CLI at a time. Not primary runtime data. Preserve all 70 cases
of the historical variable-length development panel, ten seeds by seven
conditions. No confirmation seeds here. In each case rotate original
MAFFT, optimized MAFFT and optimized FAMSA. Check exact downstream
products for the two MAFFT arms, identical graph and candidate inputs
for FAMSA. Compare native cross-species pairs with the projected truth.

Use simulation_audit.py ARCHIVE [SCREEN_DIR ...] to re-read native
predictions and reconstruct metrics from counts. Without screen directories
this preflights the archive. Verified all 70 inputs/truth files and
reproduced all 67 historical scores. Three historical failures lacked
connected single-copy marker families. Report failures explicitly, never
impute their scores. Require matching status between arms, investigate
departures from historical completion, and calculate the mean of matched
case F1 values. Review each condition separately, including precision
and recall. The final reserved panel is a separate requirement.

Pilot 96563 only: index 0 matched across all arms, then the harness
misread a buffered connectivity error. Handle the specific traceback
independently of stdout ordering and support the derived input layout.
Exclude the pilot. New 96582 uses --indices 57 59 66 followed by all
remaining zero-based indices in ascending order. Index = 7 times
(seed - 20261101) plus the offset in reproduce_simulation_panels.CONDITIONS.

### Follow-up CLI checks

Directed four-proteome profile 96228 (combined, not the latest kernel)
matched 96150 on 29041192 candidates, 1315469 hits and 11870 files;
compare_profiles.py requires --allow-legacy because 96150 has no raw
expansion trace. Wall seconds: 2468.18 vs 2946.46, search 592.78 vs
901.26, expansion 309.75 vs 348.98, phylogeny 1526.97 vs 1656.40.
Search CPU seconds 9060.27 vs 13567.23; peak process-tree RSS 4.60
vs 4.66 GiB. Separate shared-host profiles, not paired timing claims.
Retain raw expansion evidence from 96228 to compare later builds.
Planned batching 96529 matched all 96376 comparisons including the
two raw expansion score arrays (no legacy exception).

### MSA encoding and projection

Repeat the 60-family PSSM trials, --repeats 4, now loading the alignment
code from each independent build. The byte encoder a627ec56 replaces
per-residue Python lookups. The projection change 5b6dd482 replaces
per-column tuple lists with vector coordinates and resolves legacy
overlap by the last valid residue. All returned fields matched; the
projection trials also compare the actual aligned strings. Timings
below sum wall seconds over four repeats. These are not CLI estimates.

| Job | Change vs parent | Proteomes | Old build | New build | Old MSA | New MSA |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 96607 | encoding | 4 | 7.874 | 6.811 | 6.137 | 5.754 |
| 96608 | encoding | 3 | 3.894 | 3.274 | 2.678 | 2.381 |
| 96617 | projection | 4 | 7.758 | 5.366 | 6.767 | 4.415 |
| 96618 | projection | 3 | 3.622 | 2.435 | 2.723 | 1.583 |

Run projection_stress.py OLD/orthohmm/search/msa_profile.py from the
new build. 96619 stopped on an existing reference projection guard.
96620 checked both policies on 1000 randomized families at bands 0
(production), 4 and 32. All 5992 successful projections matched, as
did eight residue-integrity rejections specific to band 4 under
residue_preserving. No production-setting failures. Do not introduce
band 4 as a shortcut. 260 focused tests passed, one skipped, followed
by 36 projection tests including a new legacy collision fixture.

In the smaller CLI, 96553 matched all 96376 products including both
expansion score arrays. Expansion stage (wall / CPU seconds) was 9.46 /
62.26 vs 14.26 / 137.60 in 96529 before the PSSM change. Only one
diagnostic profile per build; not formal speedup evidence.

### Bounded CPU search profiles (bf731bd1)

Hypothesis: materializing 20 emissions per query residue in each worker
along with sorted pair arrays causes excess RSS. Compare in a fresh
process pinned to four physical cores, using search_memory.py ARCHIVE
NEW_JSON [--reverse] --limit N [--reference BASE_JSON]. Reference is
1d464b4c. Query prefix of Caenorhabditis against full Canis or the
reverse; --limit 100000 covers every query. Pre-warm the E-value JIT;
peak is Linux process high-water RSS including input and initialization.
Hash all candidate identifiers, normalized scores and E-values before
significance filtering. All matched. Raw HMM checks are separate.

| Job | Direction | Queries | Batch | Pairs | Peak KiB | Wall s | CPU s |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: |
| 96592 | forward | 4000 | reference | 399773 | 291696 | 31.72 | 92.32 |
| 96594 | reverse | 8000 | reference | 791088 | 343632 | 44.00 | 167.37 |
| 96597 | reverse | 8000 | small | 791088 | 291280 | 42.38 | 157.88 |
| 96598 | forward | 4000 | small | 399773 | 293520 | 23.73 | 89.67 |
| 96600 | forward | 20191 | reference | 1997097 | 491444 | 90.62 | 354.15 |
| 96601 | forward | 20191 | small | 1997097 | 308628 | 100.51 | 391.89 |
| 96605 | forward | 20191 | small | 1997097 | 305664 | 91.54 | 356.27 |
| 96606 | forward | 20191 | reference | 1997097 | 490064 | 88.58 | 344.05 |
| 96614 | forward | 20191 | large | 1997097 | 306876 | 92.61 | 358.81 |
| 96615 | forward | 20191 | reference | 1997097 | 494324 | 96.60 | 364.40 |
| 96623 | forward | 20191 | large | 1997097 | 327092 | 92.88 | 357.41 |

Small = up to 2^20 residues and 2^18 pairs; large doubles each budget.
Keep every query intact even if oversized. Small slowed both full runs.
96614 used --block-factor 2 with the small prototype, 96623 the final
defaults. Keep large for lower peak RSS at similar times on the full
directed comparison. No claim of faster inference or a whole-pipeline
memory reduction. 310 focused tests passed, two skipped. CLI 96625
includes the two preceding alignment optimizations as well.

### Vectorized local extension (5484f6ca)

Job 96653: prefilter_breakdown.py ARCHIVE REF NEW_DIR inserts wall-clock
probes in the bf731bd1 C source. One core, 480 evenly spaced queries per
direction and panel. All passed at least one target. All ordered IDs and
offsets matched the uninstrumented library. Seconds:

| Panel / direction | K-mer counts | Cutoff | Extension and heap | Final sort | Extensions |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bacterial forward | .360 | .002 | 1.198 | .005 | 1120802 |
| Bacterial reverse | .258 | .001 | .519 | .005 | 457422 |
| OrthoBench forward | 3.364 | .019 | 7.492 | .006 | 2392320 |
| OrthoBench reverse | 3.776 | .020 | 8.364 | .007 | 2400000 |

Hypothesis: apply a parallel prefix scan to each of the three ungapped
diagonals with signed saturating bytes. Retry the original recurrence
when any local score reaches 127. Use scalar on short or unsupported CPUs.
Repeat prefilter_trial.py with bf731bd1 as reference; same settings and
order as the ungapped re-ranking trial above. Four alternating pairs per
sample. First prototype SHA256 360107da3624e66e8136c708ea893fc6d3b3eb14409dc001b54ccad512f4439c,
then 5484f6ca. Median candidate/reference ratios (extension_pairs.tsv):

| Job | Threads | Direction | Queries per panel | Bacterial CPU / wall | OrthoBench CPU / wall |
| --- | ---: | --- | ---: | ---: | ---: |
| 96663 | 1 | forward | 160 | .509 / .509 | .703 / .704 |
| 96664 | 4 | reverse | 240 | .406 / .385 | .666 / .661 |
| 96665 | 1 | forward | 320 | .343 / .343 | .685 / .685 |

Exact IDs, order and offsets in every call. These ratios describe only
prefiltering with a prepared index. Job 96666: extension_stress.py CAND
NEW_DIR gave 50000 scalar matches including 11374 saturated scans. Test
both the clipped scan itself and the dispatched full score. 337 focused
tests passed. CLI diagnostic 96667 uses a clean native build of 5484f6ca.

### Concurrent species and gene tree inference pilot

Hypothesis: after all marker alignments finish, use at most CPU minus one
workers to infer unrooted gene trees while FastTree estimates the species
tree. Do not root or reconcile until the species tree is ready. Start with
fresh bacterial candidate families and constraints from 96376. Run
overlap_trial.py base-3-phy-nohp mem2 overlap NEW_DIR --aligner PATH
--threads N --pairs P. Reference bf731bd1; candidate phylogeny_pipeline.py
SHA256 efaa2d5e28411eb40ef3f6ca8ca608e4e1dec43dcdaae9c659286bc221d498a2.
Alternate order starting with reference. Wall seconds for the phylogeny
stage alone, parent-only RSS not used to assess memory.

| Job | Aligner | CPUs | Reference | Overlap | Raw gene trees finished early |
| --- | --- | ---: | --- | --- | --- |
| 96631 | FAMSA | 4 | 29.59,33.24,32.79 | 29.06,27.66,27.96 | 26,30,30 |
| 96640 | MAFFT | 4 | 165.04,161.29 | 166.18,155.64 | 8,8 |

Within each job the final partition and all 1413 FASTA, Newick and TSV
files matched exactly. Mixed MAFFT timings. Await the 32-core pilot
(96636); do not infer benefit on larger families or other aligners here.

### Long proteins and refinement

In 96291 a single six-member family with 188165 total residues and a
35991-residue member outlasted the other 8680 families. This motivates
an exploratory scheduling and alignment diagnostic, not a family-specific
rule. schedule_replay.py now promotes one or four families by longest
member while retaining the order of other jobs. MAFFT 96150 modeled
1557.1 s original vs 1559.7/1562.4 s, run_24 modeled 1352.3 s for all
three. Do not adopt for MAFFT.

Repeat alignment_pilot.py with e55ea301 and the single-core replay
environment. Job 96672 --refinement uses the same 48 file-size midpoints
and six balanced orders as 96230, substituting FAMSA -refine_mode off
for fast MAFFT. Job 96671 --longest --families 6 alternates MAFFT --auto
and FAMSA -refine_mode off, selecting families by maximum member length,
ties by filename. Deliberately enriched diagnostic; no extrapolation
to the whole panel. Both use the archived species tree and FastTree -lg.
Report timeouts (900 s per subprocess), failures and changes relative to
MAFFT. Do not use agreement with MAFFT as a surrogate for accuracy.

All six long-family pairs (96671) and 48 triplets (96672) completed.
See alignment_96671.tsv and alignment_96672.tsv. Times are sums of
single-core wall seconds. Groups and pairs refer to raw reconciliation
disagreements with MAFFT, not errors.

| Panel | Method | Align | Tree | Changed groups / pair sets | Lost / added pairs |
| --- | --- | ---: | ---: | --- | --- |
| Midpoints | MAFFT | 224.17 | 62.99 | 0/0 | 0/0 |
| Midpoints | FAMSA | 35.05 | 61.49 | 5/13 | 128/191 |
| Midpoints | FAMSA off | 11.10 | 62.24 | 4/15 | 130/176 |
| Longest | MAFFT | 163.97 | 85.17 | 0/0 | 0/0 |
| Longest | FAMSA off | 322.30 | 91.71 | 1/1 | 19/0 |

FAMSA off aligned five long families faster but took 261.77 vs 39.31 s
for the longest. In 96291 the latter alignment took approximately 1056 s
(file timestamps). Scheduling one longest member first modeled 1269.7 s
vs 2123.4 s original for the gene phase with peak concurrent residues
2031216 vs 1893289. This is not a measured gain.

### OrthoBench rejection and follow-up

Use evaluate_replay.py ARCHIVE REPLAY_DIR to reproduce both archived and
new partitions' scores using both scoring implementations. Verify the
original candidates, gene universes and no reuses. Inspect rooted clades,
changes in individual reference pair F1 and weighted aggregate precision,
recall and F1. Differences are percentage points.

96291 default FAMSA on all marker and gene families: 2363.35 seconds stage
wall. Same species topology but different branch lengths, groups, pairs
and reconciliation. Of 70 reference groups, seven improved, seven declined
and 56 tied. Relative to the original MAFFT run_24, precision 81.7705 to
79.0119, recall 67.7553 to 66.6003, F1 74.1061 to 72.2771; exact groups
15 to 14. Reject (-1.8289 points). No QfO promotion for this strategy.
Fresh MAFFT control 96292 still required. Not a timing comparison.

Job 96699: same frozen candidates, 32-core setup and FAMSA command as
96291, adding --adaptive to replay_orthobench.py. Hypothesis: avoid
refinement and limit the length of sequences sent to FAMSA. Use MAFFT
--auto above 8192 residues (a conservative bound of 2^26 pairwise cells
at equal input lengths, not a RAM guarantee), otherwise FAMSA with
refinement off. Apply equally to markers and genes. This exploratory rule
was specified after the long-family pilot, before the new panel scores.
No family or taxon identifiers enter the selection. The research dispatcher
overrides only alignment command choice. Use policy.json and commands.jsonl
for actual commands, not the ordinary FAMSA field alone. Require one
fresh alignment per marker and reconciled family, residue and ID checks,
and the same accuracy gates. No application default changed.

### Native target-only postings (application a8b04649)

Hypothesis: the native filter must count every k-mer occurrence but does
not need its position. Retain the 64-bit format for adaptive diagonal
probes, older libraries and databases above 65536 targets. First prototype
96682/96684 packed the high 32 bits into temporary uint16 arrays inside
each native call (k=4). IDs and offsets matched in both directions.
Discard the extra allocation and pack directly in the index builder.

Run index_trial.py ARCHIVE REF CAND NEW_DIR with clean native prefixes
5484f6ca and a8b04649. The trial build also contained an unrelated tree
scheduling experiment; confirmed byte-identical engine.py, prefilter.py
and kmer_prefilter.so against clean a8b04649. Four alternating pairs,
fresh processes, warm each JIT with two targets before timing full index
construction and filtering. Record whole-process peak RSS, including
startup. See index_pairs.tsv. Ratios are medians of candidate/reference,
not scaling estimates. No output mismatch (ordered IDs and offsets).

| Job | Arguments | Panel | Queries | CPU | Wall | RSS |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| 96696 | --threads 4 --reverse | bacteria | 480 | .650 | .390 | .991 |
| 96696 | --threads 4 --reverse | OrthoBench | 480 | .790 | .620 | .825 |
| 96697 | --threads 1 | bacteria | 480 | 1.086 | 1.096 | .974 |
| 96697 | --threads 1 | OrthoBench | 480 | .831 | .834 | .780 |
| 96706 | --threads 1 --bacteria --count 99999 | bacteria | 985 | .776 | .776 | .974 |
| 96707 | as 96706 plus --reverse | bacteria | 2408 | .648 | .649 | .983 |

The 96697 bacterial slowdown did not repeat on all queries. Retain
for validation. Postings alone shrink by 75%, not total memory. All
387 focused tests passed, including old-library and no-library use,
adaptive probes and the 65536 boundary. Clean native CLI job 96711.

Earlier CLI 96625 (bf731bd1) matched frozen 96376 on all 1458013
candidates, 20495 hits, both expansion arrays and 620 files. Wall
82.24 s, CPU 630.04 s and peak sampled RSS 3.372 GiB. Local test.coverage
96673 on 5484f6ca passed 1701 unit and 21 integration tests, three
skipped, 91.92% coverage.

Overlap diagnostic 96636, FAMSA at 32 cores, same inputs as 96631:
reference 17.28,17.07,18.28 s and candidate 14.51,10.61,12.03 s.
201,198,198 raw trees completed early. Same partition and 1413 files
throughout. Not evidence for a default aligner; MAFFT pilot 96717.

### Pair output streaming (f61f74db)

In 96291 root HOG, pair and confidence files ended approximately 12,
27 and 46 seconds after the final family checkpoint. Hypothesis: avoid
sorting twice and buffering two large text tables plus joined strings.
One worker, output_trial.py REPLAY_PHY_DIR REF CAND NEW_DIR with 96291
and the native a8b04649 prefix vs isolated f61f74db writer. All 955800
actual confidence rows. Group by first gene as synthetic FamilyOutcomes;
skip node annotation and membership. Each process reconstructs inputs
before timing _write_stage_outputs. Verify both full-file digests against
the retained products. Process high-water RSS includes input preparation.

| Pair (96729) | Order | Reference wall / CPU s | Candidate wall / CPU s | Reference / candidate peak KiB |
| --- | --- | --- | --- | --- |
| 1 | reference first | 31.91 / 31.87 | 21.96 / 21.96 | 936872 / 424064 |
| 2 | candidate first | 28.01 / 27.99 | 15.37 / 15.36 | 936864 / 424064 |
| 3 | reference first | 27.83 / 27.81 | 17.68 / 17.66 | 936872 / 424064 |

All six outputs matched both hashes. Isolated writer only, not total CLI
peak or runtime. 16 local rescue tests initially failed due to a missing
native library in the fresh checkout. After building the baseline CPU
kernels all 132 focused tests passed, including empty and failed writes.

### Exact checks and direct Viterbi evidence

The 5484f6ca CLI (96667, 87.10 wall / 646.40 CPU s, 3.382 GiB RSS)
and a8b04649 (96711, 100.60 / 655.51 s, 2.735 GiB) both matched 96376
on 1458013 ordered candidates, 20495 hits, both expansion score arrays
and 620 files. These are single contended diagnostics, not evidence of
end-to-end speed improvement. Local test.coverage 96713 on a8b04649
passed 1713 unit and 21 integration tests, three skipped, 91.99% coverage.

Previously the initial search recorded normalized HMM scores and E-values
for each candidate, but not a separate raw int32 score digest. From
96735 onward also capture the raw array as it enters E-value calculation,
before normalization. Use compare_profiles.py REF CAND --require-raw for
new paired profiles. Legacy readback reports raw_checked=false. Also time
membership constraints and phylogeny output generation directly.

### Scheduler follow-up

MAFFT 32 cores 96717 on the same frozen bacterial candidates:
74.65,67.17,66.93 s reference vs 62.93,72.52,61.45 s overlap.
57,193,35 raw trees completed early; partition and 1413 files identical.
One reversal and a median paired advantage within 10% of parity. Extend
with three more pairs (96738), --candidate-first to balance order. Use
all six paired ratios, not just the faster pilot. These are diagnostic
stage comparisons, not part of the final matched timing panel.

### Raw scores, build selection and isolated targets

The 3-proteome CLI diagnostics 96735 (376c0a70) and 96736 (f61f74db)
matched on all 1458013 ordered candidates, raw scores, normalized scores,
20495 hits across nine comparisons, expansion scores and 620 files.
122.34 vs 89.97 wall s, 971.38 vs 643.84 CPU s, 3.388 vs 3.399 GiB
peak RSS, initial Viterbi 262.82 vs 58.46 CPU s. JIT cache state differs;
do not use as matched speed estimates. Local test.coverage 96737 passed
1715 unit, 21 integration tests, three skipped; 92.01% coverage.

Hypothesis: isolated targets left after packing can use a 16-column
int32 scan for the same affine recurrence without padding an entire batch.
viterbi_breakdown.py ARCHIVE SOURCE NEW_DIR, one core, 480 queries per
direction, band 64. Instrument the successful packed groups and remaining
tails with thread CPU clocks; compare scores with the uninstrumented build.
Discard 96741 (probe counting error). For f61f74db vs e2f5a1bf:

| Query | Tail pairs | Tail CPU / total CPU s 96744 | Tail CPU / total CPU s 96751 |
| --- | ---: | ---: | ---: |
| 008931845 | 709 | 0.258 / 1.523 | 0.031 / 1.057 |
| 025152405 | 324 | 0.114 / 1.359 | 0.015 / 1.054 |
| C. elegans | 1451 | 0.702 / 3.325 | 0.089 / 2.448 |
| C. familiaris | 1361 | 1.050 / 4.085 | 0.133 / 2.977 |

For uninstrumented paired results see column_pairs.tsv. Run
viterbi_proteomes.py ARCHIVE REF CAND NEW_DIR with --threads 4 --count 160
(96746) and --threads 1 --count 320 (96750). All 64000 and 128000 scores
matched scalar. Median paired candidate/reference CPU ratios in table
order: 0.807, 0.945, 0.825, 0.875 and 0.830, 0.918, 0.787, 0.816.
narrow_stress.py REF CAND NEW_DIR (96747) passed 20473 pairs;
kernel_trial.py REF CAND NEW_DIR (96748) passed 9212 synthetic pairs
without consistent gains (ratios 0.978-1.039). Retain e2f5a1bf for the
real-proteome gains. These are kernel measurements only.

Build safety c16fe86f: compiler acceptance of -mavx2 alone cannot
establish runtime compatibility. Check native predefined macros and
retain the scalar native kernel on older CPUs. Clean native and baseline
builds reported 32 and 1 lanes respectively; 29 installer and packaging
tests passed, including simulated lack of AVX2.

### Choosing between isolated targets and length-padded groups

Hypothesis: avoid paying for wide length spreads by allowing a 16-column
singleton inside the batch plan. Compare c16fe86f vs 5f213539 using the
same command as above. No change in per-pair band or recurrence.
Paired raw observations: planner_pairs.tsv. CPU ratios in the same query
order as above, relative to the immediate predecessor, not the baseline:

| Job | Threads | Queries per direction | Pairs | Median paired CPU ratios |
| --- | ---: | ---: | ---: | --- |
| 96757 | 4 | 160 | 64000 | 0.824, 0.799, 0.803, 0.838 |
| 96762 | 1 | 320 | 128000 | 0.908, 0.851, 0.810, 0.829 |
| 96763 | 4 | 480 | 192000 | 0.852, 0.805, 0.790, 0.804 |

All matched the scalar scores. Nested samples; do not interpret as
independent replicates. Also 20473 stress pairs (96758) and 9212
synthetic pairs (96759, ratios 0.932-1.030) passed. The new probe
96767 counted 1807, 1566, 6058, 4285 interior singleton dispatches.
Retain 5f213539; 681 focused tests passed, including a saturated score
between two packed groups. Fresh CLI checks queued 96753 and 96771.

### Fast MAFFT screen

Hypothesis: one guide tree without iterative refinement may reduce the
alignment cost while preserving sufficient accuracy. Prior pilot 96230
shows both potential gains and changed assignments. Job 96774 after
control 96292, replay_orthobench.py ARCHIVE NEW_DIR --aligner mafft
--fast-mafft. Same e55ea301 build, original candidate and merge hashes,
one thread per MAFFT and FastTree call. Use --retree 1 --maxiterate 0
--anysymbol for all markers and candidate families. Check every alignment
for residue, width and token integrity; require complete command receipts.
Use policy.json and commands.jsonl for provenance. Apply unchanged
primary accuracy gates. No end-to-end timing or default change inferred.

### Full-alphabet repeats

Use 5f213539 native Python package and kernels unless noted. Pin the
engine's actual high_sensitivity options (4-mers, 20 letters, 4 total,
1 diagonal, bin 10, cap 100). Check against the real call in a regression
test. For Viterbi use the earlier command with the indicated reference C
source and candidate 5f213539. Same order as the isolated-target table.
See full_alphabet_pairs.tsv. Each trial compared all scores against
scalar, four alternating pairs per direction. Overlapping query sets.

| Job | REF | Threads | Count | Pairs | Candidate / reference CPU |
| --- | --- | ---: | ---: | ---: | --- |
| 96780 | 376c0a70 | 4 | 160 | 55390 | .159, .179, .173, .162 |
| 96776 | f61f74db | 1 | 320 | 111673 | .710, .750, .614, .634 |
| 96775 | c16fe86f | 4 | 480 | 166180 | .804, .837, .745, .814 |

Repeat index_trial.py with 5484f6ca vs 5f213539 (unchanged prefilter
since a8b04649), 480 queries. All ordered candidate IDs and offsets
match. See full_alphabet_index.tsv. Mixed CPU results; retain for the
reduced memory footprint, not a consistent time benefit.

| Job | Options | Panel | CPU | Wall | Peak KiB ratio |
| --- | --- | --- | ---: | ---: | ---: |
| 96778 | --threads 4 --reverse | bacterial | .990 | 1.145 | .991 |
| 96778 | --threads 4 --reverse | OrthoBench | .993 | .872 | .817 |
| 96779 | --threads 1 | bacterial | .621 | .621 | .983 |
| 96779 | --threads 1 | OrthoBench | 1.027 | 1.031 | .768 |

Local test.coverage 96752 (c16fe86f) passed 1806 unit tests, 96770
(5f213539) passed 1812; both 21 integration, three skips, 92.01%.

### Adaptive alignment outcome

Reject 96699. All 8881 fresh alignments accounted for (8874 unrefined
FAMSA, 7 MAFFT). 1295.52 s stage, not comparable end-to-end timing.
evaluate_replay.py against run_24: rooted topology unchanged, different
lengths and partition. F1 74.1061 to 73.3350 (-0.7711 points), precision
81.7705 to 81.2063, recall 67.7553 to 66.8547, exact groups 15 to 14.
Per-group F1: 55 unchanged, 6 decreased, 9 increased. Fails primary gate
despite more individual gains than losses. Await fresh control 96292;
do not advance to QfO on these results.

### Lane-local extension scan

Full-alphabet prefilter_breakdown.py ARCHIVE REF DEST (96777), 5f213539
compact postings: counting took 0.087, 0.062, 0.316, 0.347 seconds;
extension and heap 0.167, 0.046, 3.944, 3.430 seconds on 148181, 62271,
1477088 and 1425063 extensions respectively. Prioritize extension.
Hypothesis: scan four 16-byte lanes separately, then combine with two
cross-lane merges to reduce permutations without changing overflow retry.

Run prefilter_trial.py ARCHIVE REF CAND DEST for 5f213539 vs 51403ede.
Four alternating pairs per sample, compact postings, prepared index.
See shift_pairs.tsv and shift_repeats.tsv. Median ratios (CPU / wall):

| Job | Threads | Queries | Direction | Bacterial | OrthoBench |
| --- | ---: | ---: | --- | --- | --- |
| 96782 | 4 | 480 | forward | .980 / .958 | .951 / .951 |
| 96783 | 1 | 240 | reverse | .977 / .961 | .906 / .894 |
| 96784 | 4 | 720 | reverse | 1.066 / 1.051 | .928 / .924 |
| 96785 | 1 | 480 | forward | .911 / .911 | .908 / .909 |
| 96786 | 4 | 2408 | reverse | .938 / .919 | .868 / .861 |
| 96787 | 4 | 985 | forward | .981 / .957 | .890 / .852 |

All ordered IDs and offsets matched. Mixed short bacterial measurements;
96786 and 96787 repeat using every bacterial query. No slowdown in the
larger OrthoBench samples. Retain for CLI validation. extension_stress.py
96781 passed 50000 scalar comparisons (11374 saturation retries); 363
focused tests passed including 16-byte boundary resets. CLI job 96790.

### Overlap decision and combined validation

Supplementary MAFFT 32-core job 96738 reversed the 96717 starting order.
Same original bacterial candidates, partition and 1413 file digests in
all pairs. In order: 52.62, 54.40, 58.97 reference vs 50.71, 51.95,
67.09 overlap seconds. 38, 60, 40 raw trees ready before species tree.
Across all six pairs, median candidate/reference 0.959, range 0.843 to
1.138, four faster and two slower. Retain on the development branch for
larger comparisons, not evidence of a general speedup. The four-proteome
baseline species tree alone took 60.14 s, an upper bound on work that
can be hidden on that run. The single-threaded interval from supermatrix
to raw species tree was approximately 171 and 290 s in 96291 and 96699
(file timestamp estimates, different alignments).

Scheduler commit 28d00dc3 includes the same prefetch logic tested on
the isolated build and preserves the subsequent output streaming change.
535 focused application tests passed. Combined jobs 96810 and 96811:
new native prefix, standard MAFFT and FastTree. Check 96810 against
96735 with --require-raw. For 96811 vs 96150 use --allow-legacy; the
earlier reference lacks the raw and expansion traces, so this comparison
alone cannot establish full numerical equivalence.

CLI 96753 (c16fe86f) vs 96735 matched all 1458013 candidates including
raw scores, 20495 hits, expansion and 620 files. Wall / CPU seconds
92.97 / 664.31, peak RSS 2.901 GiB, initial Viterbi 53.89 CPU seconds.
CLI 96771 (5f213539) also matched all of the same arrays and files.
83.22 / 618.61 s, 3.415 GiB, initial Viterbi 43.15 CPU seconds.
These shared-host diagnostic runs have uncontrolled compilation cache
state and are not the frozen matched comparison.

### Exact CLI, CPU count and backend checks

The 32-core 96790 (51403ede) and 96810 (28d00dc3) profiles matched
96735 with --require-raw, including initial and expansion scores and
620 files. 80.45 and 85.78 wall s, 644.69 and 653.73 CPU s, peak RSS
3.401 and 3.403 GiB; initial Viterbi 43.45 and 42.44 CPU s. These single
diagnostics do not control for host activity or JIT state. Local coverage
96789: 1826 unit, 21 integration, three skips, 92.01%; 96809: 1831
unit, 21 integration, three skips, 92.05%.

For backend and ordering diagnostics use profile_cli.py ARCHIVE NEW_DIR
3 MODE --cores N with native 28d00dc3. Pin N physical cores; OMP and
Numba threads min(4,N), BLAS one. 96818 Seq N=1, 96819 Phy N=4, 96821
Seq N=4 portable, 96830 Seq N=8, 96831 and 96833 as 96830 plus --cli-order
to omit the canonical override. Only for diagnostics. Require raw score
and output equality. Report hit row permutations separately: --sort-hits
allows only joint query/target/score permutations of the checkpoint, never
changed multiplicity, profile scores, edges, membership or tree outputs.
From 96819 on record returned batch sizes by backend for both stages.
96819 matched 96810 byte for byte on all 620 files. All 1458013 search
pairs and 113078 expansion pairs used the compiled multipair scorer
(maximum 32 lanes; not a measurement of actual occupancy).

### Rolling pair alignment (656eaa14)

Center-star MSA previously retained a full int32 score grid and a byte
traceback grid per worker. Hypothesis: keep only the last two score rows,
without changing directions or ties. For each job use pair_trial.py REF
CAND NEW_DIR with the two pair_align.c sources. Four alternating pairs
of fresh processes, timing only batch calls. Peak process RSS (KiB)
includes imports and input/output arrays, not just the kernel; this is
not full CLI peak memory. See rolling_pair_trials.tsv. As for the PSSM
pilot, use --families from the 3- or 4-proteome candidate_fastas folders
as representative profile inputs, not actual expansion clusters. No
--families uses a synthetic panel with empty, ambiguous, extreme,
tied and length-4097 sequences, different bands and asymmetric scores.

| Job | Threads | Sample | Median CPU ratio | Peak KiB ratio |
| --- | ---: | --- | ---: | ---: |
| 96836 | 1 | 4, 60 families reference/reference | .985 | 1.000 |
| 96838 | 1 | stress reference/reference | 1.009 | 1.003 |
| 96839 | 1 | 4, 60 families | .908 | .524 |
| 96840 | 1 | stress | .939 | .462 |
| 96841 | 1 | 3, 60 families | .989 | .897 |
| 96843 | 4 | stress --portable | 1.000 | .465 |
| 96844 | 4 | 4, --count 120 | .838 | .641 |

All input and result digests (scores, lengths and traced rows) identical
to 28d00dc3 within each experiment. Retain the memory improvement. 151
focused tests passed, two skipped, including a full-table Python oracle.
CLI parity job 96846 tests the combined native build.

### Backend and order results

Both the 4-core portable run 96821 and 8-core native 96830 matched
the 1-core native Seq run 96818 exactly: nine comparisons, 1458013
ordered raw and normalized scores, 20495 hits, expansion and eight files.
The portable build used scalar C for all initial and 113078 expansion
pairs. Two independent 8-core native runs without the order override,
96831 and 96833, differed from one another and from 96830 in the
three checkpoint hit arrays. --sort-hits verified a joint permutation
only; all five remaining files including edges and memberships identical,
all scores unchanged. No guarantee of order independence on different
inputs or downstream ties. Use canonical ordering for the frozen panel.

Local test.coverage 96809 (28d00dc3) passed 1831 unit and 21 integration
tests, three skips, 92.05%. Rolling build 96846 matched 96810 on all
620 files, raw scores, expansion, ordered candidates and significant hits.

### Vectorizing full profile alignments (0b32306a)

Hypothesis: groups of cells with constant i+j are independent. Process
16 at once with AVX-512 F/BW/VL. Retain two score buffers and pack
directions by diagonal so traceback memory does not increase. Preserve
the row kernel for banded or short alignments and non-AVX-512 builds.
Repeat pair_trial.py vs 656eaa14 with identical inputs. Median ratios
of candidate/reference within pairs (diagonal_pair_trials.tsv):

| Job | Threads | Sample | CPU | Wall | Peak KiB |
| --- | ---: | --- | ---: | ---: | ---: |
| 96848 | 1 | stress | .935 | .934 | .995 |
| 96849 | 1 | 4, 60 families | .440 | .438 | 1.000 |
| 96850 | 1 | 3, 60 families | .469 | .469 | 1.000 |
| 96852 | 4 | 4, 120 families | .848 | .661 | 1.001 |
| 96853 | 1 | 4, 180 families | .429 | .429 | 1.000 |

Identical scores and alignments throughout. 151 focused tests passed,
two skipped. The full-table oracle includes 63, 64, 65 and 97 residues
and unknowns. This optimization does not change MAFFT. CLI 96857.

### Expansion worker decoding (e82dbb0c)

Use 0b32306a and profile_worker_trial.py FAMILIES CANDIDATE OUTPUT_JSON
on one physical core. CANDIDATE is profile_expansion.py; only worker
code changes. Same 120-family sampling above. Run four paired passes
rotating order by family and repeat, compare decoded residues and all
profile fields. Includes instrumentation overhead in both arms. No
pool launch, IPC or external tree work. See decode_pairs.tsv.

Reference/reference 96860 (4 proteomes) and 96861 (3) indicated about
9-10% of worker CPU in per-residue decoding. Replace the uint8 loop
with a byte translation table. 96864 (4, 533033 residues) and 96865
(3, 290862 residues) gave median CPU ratios .890 and .881 for whole
tasks and .041 and .054 for decoding respectively. All comparisons
matched. Peak RSS shared across both arms. 153 focused tests passed,
two skipped. CLI 96874.

### Combined application validation

Local test.coverage passed for 656eaa14 (96845), 0b32306a (96856)
and e82dbb0c (96873): 1843, 1843 and 1845 unit passes respectively,
each with 3 skips, 21 integration passes and 92.05% line coverage.
Using compare_profiles.py --require-raw, 96857 matched 96810 and
96874 matched frozen 96735, including all 620 files, 1458013 ordered
raw and normalized scores, 20495 significant hits and expansion scores.

Single instrumented three-proteome Phy profiles with four cores as in
96819 (seconds except sampled process-tree RSS in GiB):

| Job | Build | Wall | CPU | RSS | Search | Expansion | Phy |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 96819 | 28d00dc3 | 218.85 | 540.55 | .595 | 19.69 | 8.09 | 188.31 |
| 96846 | 656eaa14 | 218.55 | 580.48 | .580 | 26.17 | 7.63 | 181.09 |
| 96857 | 0b32306a | 210.13 | 534.41 | .573 | 23.03 | 6.77 | 177.78 |
| 96874 | e82dbb0c | 220.87 | 530.58 | .573 | 19.47 | 7.65 | 191.24 |

No clear end-to-end advantage in these noisy development profiles.
The isolated expansion CPU improvements address a small part of this run.

### Hybrid screen outcome

96888, hybrid_screen.py ARCHIVE adaptive-96699 NEW_DIR (policy 7b3038de).
The 3813 eligible families account for 86.31% of summed archived
alignment duration (30067.47/34836.57 s, FASTA to alignment mtime),
but only 40.56% on the four-proteome trace (11873.20/29274.57 s).
With unchanged marker tree topology and all 251378 candidate genes
retained, proxy OrthoBench F1 fell from 74.1061 to 73.5186 (-.5875
points), precision from 81.7705 to 81.1906 and recall from 67.7553 to
67.1713; 14 instead of 15 exact reference families. Reject under the
prospective guardrail. This is neither a full method run nor a timing.

### MAFFT refinement controls

96893: alignment_pilot.py ARCHIVE NEW_DIR --mafft-only, same 48
size midpoints, six permutations, one core, fixed species tree and
FastTree -lg. Compare --auto with --localpair --maxiterate 2 and
--retree 2 --maxiterate 2. MAFFT 7.525 initially sets 1000 iterations
for the first --auto branch but subsequently caps BAATARI2 at 16;
confirmed with the dvtditr invocation in 96909. This is a sensitivity
screen of output changes, not validation of accuracy.

### Post-timing evidence audit

Before the formal panel, extended panel_check.py to check the exact
inventory of candidate sequences, alignments and raw/rooted/reconciled
trees, species marker alignments and concatenation, and the checkpoint,
edge, membership and phylogenetic products in compare_profiles.outputs.
The aggregate SHA-256 includes relative paths. Rehash staged inputs and
reconstruct validation from disk at analysis time; preserve all timing
observations and flag within-method drift, original vs optimized changes
and differing pre-phylogeny MCL partitions for review. This does not
replace raw-score diagnostics or biological validation of new algorithms.

Applied validate() separately to three-proteome Phy 96735, 96819, 96846,
96857 and 96874. All 1424 selected files per run matched (aggregate
3cc51bc78cf19f2cd88d499dda797a0e28e43a03019476489b8633e897d2e654).
These development runs are not eligible for the formal timing panel.

Results (alignment_96893.tsv). All 48 completed in each arm; sums of
individual elapsed seconds, not pipeline time. Lost and gained pairs
refer to --auto, not to truth.

| MAFFT | Align | Tree | Changed groups (families) | Changed pairs (families) | Lost / gained |
| --- | ---: | ---: | ---: | ---: | ---: |
| auto | 222.66 | 60.90 | 0 | 0 | 0/0 |
| localpair, 2 iterations | 237.52 | 60.19 | 1 | 3 | 34/85 |
| retree 2, 2 iterations | 104.43 | 60.97 | 4 | 13 | 183/158 |

Do not force localpair: the largest sampled family took 95.94 vs
30.62 s with --auto, which uses a different strategy there. Retree 2
warrants broader accuracy screening, not promotion.

### MAFFT startup and duplicate work

Three, four and twelve proteomes: use 96874, 96150 and archived run_24
respectively. Hash every candidate_fastas/*.faa under orthohmm_phylogeny
and under species_tree_inference. All 201, 3951, 8681 gene-family
inputs unique within each panel and no matches among 200 markers per
panel; same result comparing sorted sequence multisets without IDs or
line breaks. No within-run alignment cache warranted on this evidence.

Single-core exploratory diagnostics Family0028200: 96906 shortened PATH
and 96908 also set LC_ALL=C and cleared LD_LIBRARY_PATH (four ABBA
pairs per experiment, identical output, variable elapsed times). Do not
override user tool paths. 96907 strace -c -f with --quiet reported 142
execve calls (37 unsuccessful); 96909 captured the MAFFT helper argv
for --auto --thread 1 --anysymbol. Hypothesis: avoid starting the shell
and utilities without changing the actual MAFFT alignment algorithm.
96910 failed before any pair completed using pipes; retry with seekable
files, the same as the wrapper. No failed observation included.

mafft_launch_trial.py CANDIDATE_FASTAS NEW_DIR --count N, one core, same
host settings as 96893. Alternate which runs first; size midpoints then
restrict to plain token inputs with 3-99 sequences of <3000 residues
(first --auto branch). launch_pairs.tsv contains paired receipts. Compare
bytes, names, widths and input residues; totals in seconds:

| Job | Input | Eligible / N | Auto wall / CPU | Direct wall / CPU |
| --- | --- | ---: | ---: | ---: |
| 96912 | 96874 | 24/24 | 30.41 / 29.75 | 14.37 / 13.65 |
| 96913 | run_24 | 47/48 | 182.59 / 180.10 | 151.44 / 149.00 |

All 71 byte-identical. Only a diagnostic of launch overhead on this
specific MAFFT 7.525 installation. Do not ship hard-coded internal
options or extrapolate these ratios to full inference. Standard MAFFT
remains the reference.

### Two-pass OrthoBench screen

96928 after 96369, same CPU allocation, fresh output directory, e55ea301
and frozen candidate inputs as 96774. Use replay_orthobench.py ARCHIVE
NEW_DIR --aligner mafft --retree-two to test the 96893 retree_two
command on all marker and gene families. Require identical candidate
ownership and residue validation for every alignment. Rebuild both
species and gene trees; check pair, group and event changes, precision
and recall, apply unchanged prospective 0.5-point F1 rejection rule.
No timing eligibility and no default change on this evidence alone.

### Development simulation readback (96582)

Completed 70 cases, ten development seeds, index and builds as described
above (candidate 1d464b4c, not the final optimization build). Reproduce:
simulation_audit.py ARCHIVE sim-96582 --legacy-receipts --case-table NEW_TSV.
This screen started before 858bcfc5. Verify all original receipt fields,
reconstruct both new fields from disk and compare full inventories between
MAFFT arms. The additional digests are retrospective, not recorded at run
time. sim_96582.tsv has three rows per case; family and alignment-change
counts appear once, on the FAMSA row. No confirmation seeds used.

All 67 completed MAFFT cases matched exactly across original and optimized
builds. The three missing-marker failures (57, 59 and 66) were common to
all arms and matched historical status, no scores imputed. Means of case
metrics in percent; final column is FAMSA minus original MAFFT F1 in
percentage points:

| Condition | n | Precision | Recall | F1 | FAMSA delta |
| --- | ---: | ---: | ---: | ---: | ---: |
| overall | 67 | 99.664 | 88.621 | 92.362 | 0.0030 |
| baseline | 10 | 99.916 | 99.018 | 99.458 | 0.0000 |
| divergent | 9 | 99.836 | 57.298 | 70.642 | 0.0000 |
| turnover | 10 | 99.131 | 98.559 | 98.842 | 0.0000 |
| divergent_turnover | 8 | 98.870 | 61.553 | 74.340 | 0.0253 |
| missing20 | 10 | 99.853 | 98.957 | 99.395 | 0.0000 |
| uneven_taxa | 10 | 100.000 | 98.068 | 98.978 | 0.0000 |
| taxon_count_control | 10 | 99.900 | 98.349 | 99.100 | 0.0000 |

FAMSA F1 changed only in divergent_turnover cases 24 (-.063 points)
and 52 (+.265). The modest differences here do not override rejection
on OrthoBench. Only 15 of 1288 MAFFT gene-family alignments contained
gaps and 17 differed under FAMSA. Low recall under divergence is shared
by both MAFFT builds. Do not infer general sensitivity from the mean.

96646: supplementary terminal_3pct_v1 stress, --terminal-indels --indices
0 through 13 with the same builds. Audit using --terminal-indels and no
--legacy-receipts. This diagnostic does not count as held-out validation.

### Fold gap transitions (6948937e)

In 96874 initial Viterbi accounted for 41.30 of 52.49 search CPU
seconds. Carry I and D with their nonpositive return costs folded in,
saving two saturated additions per cell. Clamp the sum of penalties to
INT16_MIN; all affected paths are below the zero restart. Retry on any
upper saturation as before. No new buffers. Tests include asymmetric
gaps and penalties that would wrap when combined without clamping.

Run viterbi_proteomes.py ARCHIVE REF CAND NEW_DIR with the same Python
harness as 96763, native C e82dbb0c vs 6948937e. Bacterial and OrthoBench
samples, both directions, band 64, four alternating pairs. Compare
every score to scalar C. Median candidate/reference CPU ratios in
008931845, 025152405, Caenorhabditis, Canis order (folded_gaps.tsv):

| Job | Threads | Queries each | Pairs | Ratios |
| --- | ---: | ---: | ---: | --- |
| 96967 | 1 | 160 | 55390 | .943, .863, .913, .880 |
| 96968 | 4 | 320 | 111673 | .909, .927, .926, .940 |

All matched. Keep on development branch. 96971: 403 focused passes,
2 skips. Three-proteome Phy, 4 cores 96979 vs frozen 96735: identical
ordered hits, raw and normalized scores, expansion and 1424 files. Single
profiles 96874 vs 96979, initial Viterbi CPU 41.30 to 35.76 s, search
wall 19.47 to 17.70, expansion wall 7.65 to 6.68, Phy wall 191.24 to
224.51, total wall 220.87 to 251.49 s. Total CPU 530.58 to 615.59 s,
sampled process-tree RSS .573 to .576 GiB. Not an end-to-end speedup.

### Follow-up loop and lookup trials (not adopted)

Repeat viterbi_proteomes.py with 6948937e as reference. All scalar
checks passed. See lookup_trials.tsv.

- 96980: GCC unroll 2 on the inner batch32 column loop, 160 queries,
  1 thread. CPU ratios .987, 1.006, .985, .985. Too small and mixed.
- 96981: zero-extend packed letters to 16-bit indices once per target
  position, expand the emission table once per row, use vpermw instead
  of vpermb and per-cell sign extension. Reuse the spare Dp workspace.
  160 queries, 1 thread, 1.044, .989, .968, .966. 96986: 480 queries,
  4 threads, .968, .993, .985, .987. Wider memory accesses and a
  regression in one direction for a marginal benefit.

For prefilter_trial.py test a triangular table when the substitution
matrix is symmetric. Look up max*(max+1)/2 + min of the two letters
using two permutex2var byte operations selected by the index high bit,
mask unknowns to -4. Keep full matrix for asymmetric inputs. 96987/88
failed before scoring: stale Python prototype without compact postings.
Retry under the 6948937e Python and native build, same commit as reference.
All ordered IDs and offsets matched. 96991 forward, 240 queries, 1 thread,
median CPU ratios .999 (bacteria), 1.015 (OrthoBench); 96992 reverse,
480 queries, 4 threads, .916 and 1.037. See symmetric_lookup.tsv. Reject:
both OrthoBench directions regressed.

### Search worker balance

Replayed recorded directed searches, keeping measured task costs fixed.
For each worker trace sum seconds from parse_encode, prepare_kmer_index,
prefilter_candidates, build_profiles_batch, batch_viterbi_multipair_c,
batch_estimate_evalues (where instrumented) and _filter_significant_indexed
through each filter return, attaching its query and target filenames.
Require all directed combinations. Greedily assign the next item to the
first available worker (eight here). Compare product order from
fetch_fasta_files on the staged folder to descending product of file
sizes (stable ties) and to descending measured durations. The latter
requires hindsight, not an implementable prediction. Earlier traces
exclude the e-value timer. Seconds, not prospective runtime measurements:

| Profile | Observed search | Total/8 | Product | Size first | Duration first |
| --- | ---: | ---: | ---: | ---: | ---: |
| base-4-phy-nohp | 901.26 | 807.18 | 898.40 | 986.65 | 886.07 |
| base-4-phy-a | 802.58 | 736.83 | 768.64 | 837.98 | 768.64 |
| combined-4-phy-nohp | 592.78 | 526.63 | 590.18 | 572.21 | 562.23 |
| base-3-phy-raw | 32.31 | 18.81 | 31.71 | 23.98 | 23.98 |
| scheduled-3-phy-raw | 7.83 | 5.55 | 7.35 | 7.36 | 7.35 |

Do not adopt size-product ordering. Little headroom on the more recent
small run and slower in two four-proteome replays. No change to arrival
semantics. a581e30e documents opting in to canonical hit collection;
both commands passed argument processing and all 20 order tests passed.

96996 narrow_stress.py REF CAND NEW_DIR (376c0a70 vs 6948937e):
20473/20473 scores matched across 320 trials. To close the missing
four-proteome raw Viterbi and expansion trace gap, schedule profile_cli.py
ARCHIVE NEW_DIR 4 seq for 96997 (376c0a70) and 96998 (6948937e), after
96928. Use compare_profiles.py base-4-seq-raw folded-4-seq-raw
--require-raw. No timing eligibility.

Local test.coverage 96977 (6948937e, baseline CPU build) passed
1860 unit and 21 integration tests, three skipped, line coverage
92.07% (6468 statements, 513 missed).

### FastTree parameters (96999)

The four-proteome profile 96150 recorded 5007.74 s of gene-tree inference
and 36378.09 s of gene-family alignment summed over 3951 families: about
12.1% for trees, not an additive wall-time fraction. Test whether reducing
support resampling, ML search rounds or site-rate categories saves enough
time to investigate changed outputs. Retain local supports, since they can
alter reconciliation annotations. No species-tree change in this pilot.

Run tree_pilot.py ARCHIVE NEW_DIR, CPU-only production 6948937e, one core,
FastTree 2.2.0 double, LG, archived MAFFT alignments, all 24 execution
orders twice over the 48 size midpoints. Every fresh control tree matched
the original SHA-256; check token identities and residue preservation.
Recompute rooting, species-overlap groups and positive-paralogy pairs
before satellite constraints, not benchmark scores. See trees_96999.tsv.
Clades means tip sets at raw Newick nodes, not unrooted split distance.
Confidence changes are among common pairs only.

| Option | Wall sum | CPU sum | Changed tree files / clade sets | Families changed groups / pairs | Lost / added pairs | Changed confidence |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| default | 43.36 | 43.18 | 0 / 0 | 0 / 0 | 0 / 0 | 0 |
| -boot 250 | 44.34 | 44.15 | 45 / 0 | 0 / 0 | 0 / 0 | 0 |
| -mlnni 2 | 39.55 | 39.36 | 44 / 7 | 1 / 4 | 32 / 3 | 11 |
| -cat 8 | 36.19 | 36.00 | 48 / 6 | 2 / 3 | 65 / 35 | 86 |

Do not advance these changes. Fewer support resamples did not reduce time.
The faster settings changed groups and pairs, and save a small fraction
of current combined family work. Differences are not necessarily errors.
Reconsider only if the final alignment strategy shifts the bottleneck.

### Alternatives to iterative MAFFT

97000: alignment_pilot.py ARCHIVE NEW_DIR --alternatives KALIGN CLUSTALO
with 6948937e, same 48 midpoints and one-core setup as 96893. All six
execution orders, one thread per aligner and FastTree -lg. Each alignment
was checked for identifiers, widths and residues. Same fixed species
tree, count groups and pairs before satellite constraints. All 144 runs
completed. Sums in seconds, not end-to-end runtime. See alignment_97000.tsv.

| Aligner | Alignment | Tree | Total CPU | Families with changed groups / pairs | Lost / added pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| MAFFT 7.525 --auto | 157.19 | 45.34 | 200.67 | 0 / 0 | 0 / 0 |
| Kalign 3.4.0 | 7.47 | 40.45 | 47.56 | 6 / 18 | 202 / 282 |
| Clustal Omega 1.2.4 | 123.81 | 43.01 | 166.41 | 2 / 16 | 91 / 148 |

Kalign combined alignment + tree time fell 76.3%, Clustal Omega 17.6%;
only Kalign meets the screening threshold in d1e4d834. The threshold was
set during this pilot and before any alternative OrthoBench truth score.
The table measures disagreement with MAFFT, not accuracy.

97001: run the same aligner commands on the shortest family by total
residues for each set of nonstandard letters in run_24 (0019099, 0036591,
0013582, 0018804, 0004807, 0016130) plus the first two sequences of
0019099. Alignment validation failed for Kalign on 0013582 and 0018804,
both containing stops. Other checks passed. 97003 checked actual commands
on 0019099 and 0036591 plus MAFFT fallback on 0018804 and 0004807 for
both tools. 97013 after 96998: replay_orthobench.py ARCHIVE NEW_DIR
--aligner mafft --alternative kalign KALIGN. Same e55ea301 build as the
control, not a CLI timing. Expected 8588 gene and 200 marker families
eligible, 86 nonstandard and 7 long gene families for MAFFT fallback.
Validate all outputs, not only those made by the alternative.

evaluate_replay.py now verifies sorted unique pairs, species identities,
matching confidence rows and counts against each reconciliation summary.
Retrospective 96699 vs archived MAFFT: 901840 shared, 64599 lost, 56682
gained, confidence changed for 54244 common pairs. Different predictions,
not pair errors against truth; earlier rejection unchanged.

### Control and executable audit

Full stage control 96292 completed (3929.76 s, development replay only).
evaluate_replay.py ARCHIVE replay-mafft-96292 rechecked all 70 reference
groups. Archived and regenerated MAFFT partition, rooted species tree,
orthologs, root HOGs and reconciliation event files were identical.
All 966439 pairs shared, no confidence differences. F1 74.1061, precision
81.7705, recall 67.7553 and 15 exact groups in both. No time comparison
with archived output or other tools.

96774 failed before any alignment (empty commands.jsonl). Production
configuration resolves the command mafft to an absolute executable, while
the research dispatcher only accepted the original string. Accept the
configured spelling or its resolved path only. Also keep reference fallback
commands out of the patched dispatcher to avoid recursion. 97027: all 64
research tests passed under the actual replay build e55ea301, including
the new single-core integration check with inferred species tree,
reconciliation, FastTree, retree 1/0 and 2/2 and Kalign (TEST_KALIGN set).
Retry in fresh directory fastma-97028, after 97013; no unsuccessful timing
included. No change to the public application.

### Supplementary perturbation and CPU checks

96646 completed. Run simulation_audit.py ARCHIVE sim-96646
--terminal-indels --case-table NEW_TSV. All 14 cases scored and retained
historical completion status. Frozen 376c0a70 and earlier optimized
1d464b4c MAFFT products matched exactly in every case: mean precision
99.6377%, recall 88.5522%, F1 92.7133%. All 254 gene-family alignments
contained gaps; 224 changed under FAMSA. FAMSA means were 99.6330%,
88.5433%, 92.7071%, respectively. Four cases changed F1; largest absolute
difference .0647 percentage points (uneven_taxa 20261102). No condition
flagged. See sim_96646.tsv. This is sensitivity to terminal perturbation
only, not independent evolutionary validation or a reversal of rejection.

97011/97012, profile_cli.py ARCHIVE NEW_DIR 3 seq, 6948937e, respectively
--cores 1 native and --cores 4 baseline. compare_profiles.py --require-raw
matched 97011 to 96818 and 97012 to 97011. All 1458013 ordered candidates,
20495 significant hits, expansion comparisons and 8 files identical.
Native trace used multipair (max width 32), baseline scalar C, both
scoring 113078 expansion pairs. Different CPU budgets, no timing claim.

### Transfer-screen preparation: QfO

Job 97033 repeated preflight with the e55ea301 screening build; 704
scorer records, all 78 corrected inputs and all three archived F scores
agree with 96504. This is input verification, not a new QfO score.
Only advance policies that clear the OrthoBench screen. Use replay_qfo.py
ARCHIVE NEW_DIR --aligner mafft plus exactly one of --fast-mafft,
--retree-two or --kalign ABSOLUTE_PATH, or no switch for the reference.
These use the same one-thread alignment dispatch and residue checks as
OrthoBench. Retain the command log and executable hashes with the results.
Use a separate scoring job as above. The scorer now checks the actual
alignment policy, command log, confidence table, provenance, summary and
final partition as well as the four previous products against the replay
receipt. No archived QfO prediction is a fresh timing observation.

65 tests passed with both the e55ea301 screening build (97032) and
6948937e. The small end-to-end fixture covers all four policies and
verifies rejection of modified evidence before offline scoring.

### Supporting novel-taxon transfer: YGOB

Job 97036, replay_ygob.py ARCHIVE NEW_DIR --preflight, one core. The
archived 16-taxon panel contains 83404 proteins, 83391 scored against
10250 curated groups. All 1042 constraints and frozen inputs checked.
Root HOGs reproduced all archived fields; independent pair enumeration
also returned 538265 TP, 31822 FP and 58825 FN. Precision 0.944180,
recall 0.901481, F1 0.922337, reference gene coverage 1.0, 5060 groups
recovered exactly. Co-membership includes same-species pairs. No claim
of resolved orthology or family-disjoint generalization.

For a qualifying fixed policy replace --preflight with --reference,
--fast-mafft, --retree-two or --kalign ABSOLUTE_PATH on 32 cores. Reuse
the same alignment dispatch and fresh-tree checks as QfO. Require the
whole inference universe even for the 13 genes outside the reference.
Report precision, recall, coverage and exact groups. Do not tune on
this supporting dataset. 68 tests passed on e55ea301 (97039) and
6948937e. This preflight only checks the frozen reference, not a new
policy or a runtime endpoint.

### Four-proteome scheduled CLI and memory follow-up

Job 96811, development snapshot 28d00dc3, scheduled-4-phy-raw, not
the later profile and folding changes. compare_profiles.py
base-4-phy-nohp scheduled-4-phy-raw --allow-legacy matched all 16 directed
comparisons (29041192 candidates, 1315469 significant hits) and 11870
files without reordering. Includes 3951 raw, rooted and reconciled trees
each and all 51644 ortholog pairs and confidences. Legacy 96150 did not
capture pre-normalization or expansion traces. This is partial parity.

| Job | Wall s | CPU s | Search s | Expansion s | Phy s | Search RSS GiB | Expansion RSS GiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 96150 | 2946.46 | 32922.10 | 901.26 | 348.98 | 1656.40 | 3.790 | 4.660 |
| 96811 | 698.25 | 12868.75 | 75.09 | 28.86 | 575.55 | 2.163 | 5.148 |

Both peak RSS values are process-tree sums. The 10.5% peak difference
at expansion warrants investigation, not a regression conclusion. Even
the unchanged MAFFT alignment of Family0000313 went from 1495.16 to
533.69 s (61 proteins, 121211 residues), so do not infer speedup from
this cross-load comparison.

97047: mafft_threads.py base-4-phy-nohp NEW_DIR on four physical cores.
Test whether allocating four threads to pairwise distances only shortens
slow alignments while keeping progressive and iterative steps at one.
Alternate the reference and trial order. Reject on any alignment hash
change against the archived control, missing ID or sequence change.
The 12 size midpoints matched in both arms. Summed elapsed 10.692 vs
10.445 s, CPU 11.660 vs 12.353 s, median paired trial/control wall ratio
1.013. No case for general-purpose parallelization from these controls.
Six slow families underway. Even a benefit in this selected tail would
require prospective scheduling within budget and repeated validation.

97062 and 97065: expansion_trial.py PROFILE NEW_DIR --cores N with
6948937e, replaying production hit checkpoints through two Leiden passes.
Change only the number of spawned profile builders, N, N/2, N/2, N,
in fresh processes. Count the full expansion phase, including workers
and prefilter. Worker times are nested. Require ordered candidate and
self-threshold hashes against the CLI, unchanged counts and identical
weighted profile edges across replays. These are not primary timings.
On base-3-phy-raw, N=4, all four runs agreed. Using two workers reduced
RSS from 0.584-0.587 to 0.372 GiB but the two wall times were 4.103 and
3.505 s vs 3.427 and 3.507 s. Keep four on this evidence. Test the
same hypothesis at N=16 on scheduled-4-phy-raw (97065). 71 tests passed.

### Isolate construction from the scoring runtime

97065 (6948937e), four proteomes, expansion_trial.py as above. In
16/8/8/16 builder order, wall times 25.958/23.103/21.852/22.615 s,
peak summed RSS 2.204/1.348/1.355/2.192 GiB. All counts, edges and
scores matched. Fewer workers reduce memory but the time advantage was
inconsistent. Do not change the worker count. Keep 97067 as a separate
32/16 control on the old build.

Hypothesis: spawning workers that import the Viterbi and E-value modules
needlessly initializes Numba for MSA construction. On a fresh interpreter,
importing just msa_profile took RSS to 24 MiB, the original CLI to 102 MiB.
Move the pickled function into msa_profile and defer span imports in the
argument modules so console-script startup in spawn also stays lightweight.
No change to scoring, profile arithmetic, worker count or scheduling.
Test 6948937e (A) vs beca8f2c (B) using native CPU builds (identical
pair_align, hmm_viterbi and kmer_prefilter binary hashes). No GPUs.

For each job below use a fresh directory and interpreter. Use the
corresponding package prefix on PYTHONPATH, 16 physical cores, 32 GiB,
OMP_NUM_THREADS=16, MKL and OpenBLAS at 1, NUMBA_NUM_THREADS=4,
NUMPY_MADVISE_HUGEPAGE=0. Run expansion_trial.py scheduled-4-phy-raw
NEW_DIR --cores 16 --workers 16. Check result.json (excluding the
different module digest) against the first 97065 trial. All identical:
8294 profiles, ordered 1459858 candidate and 43684 self-score rows,
147657 significant profile hits, 5157 edges including weights.

| Job | Build | Construction wall s | CPU s | Expansion wall s | CPU s | Expansion RSS GiB |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 97075 | A | 7.368 | 81.532 | 22.148 | 231.517 | 2.212 |
| 97076 | B | 6.760 | 70.513 | 20.617 | 219.744 | 1.102 |
| 97077 | B | 7.228 | 75.712 | 21.869 | 227.738 | 1.088 |
| 97078 | A | 14.897 | 92.359 | 31.654 | 252.395 | 2.235 |
| 97079 | A | 9.749 | 91.172 | 24.974 | 248.005 | 2.201 |
| 97080 | B | 7.056 | 72.795 | 21.539 | 222.863 | 1.127 |

Construction is nested within expansion. Median paired expansion ratios
B/A: wall 0.863, CPU 0.902, RSS 0.498. Single host with variable load;
diagnostic only. Fresh three-proteome Phy CLI 97082 on four cores vs
96735: all 1424 scientific files identical, 1458013 ordered candidates
and raw scores, 20495 hits, all expansion fingerprints identical.
97082 wall 123.21 s, CPU 323.36 s, 0.310 GiB peak summed RSS. Do not
use for speed claims against other implementations.

### Anonymous-memory confirmation and a rejected prefilter trial

Summed RSS can charge shared libraries once per child. To check memory
independently use builder_memory.py PROFILE NEW_DIR PREFIX_A PREFIX_B
--cores N under Slurm. ABBA fresh expansion replays within an allocation.
Measure maximum sampled task cgroup memory.stat anon every approximately
100 ms, including the observer and graph reconstruction, excluding file
cache. Check module hashes, all result fields except module identity,
and no OOMs. Same pair of builds and environment as above. Recomputed
all eight peaks from the samples. MiB, baseline A, lean B:

| Job | Profile | N | A | B | B | A | Change in mean peaks |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 97083 | base-3-phy-raw | 4 | 300.08 | 193.80 | 193.24 | 301.48 | -35.7% |
| 97084 | scheduled-4-phy-raw | 16 | 1241.68 | 822.84 | 835.29 | 1264.54 | -33.8% |

Retain the worker change without a cap. These are expansion diagnostics,
not whole-pipeline memory ratios or measurements at the final 32 cores.

Separate scratch prefilter trial vs 6948937e: always pass the shorter
sequence first to extend_bytes, loading that vector once per block for
all three diagonals. Precompute a transposed 20x20 byte table and use it
when swapping the inputs. No change to scalar fallback. Source SHA256
dad0b7a43ae8c7c2f5bb4e6232c925ef13ca8fed9fd534987a1000f38d714b09.
extension_stress.py 97089: all 50000 scalar comparisons passed, including
11374 saturated cases. prefilter_trial.py: ordered IDs and offsets
identical throughout. Median paired candidate/reference CPU ratios:

| Job | Queries | Threads | Direction | Bacterial | OrthoBench |
| --- | ---: | ---: | --- | ---: | ---: |
| 97087 | 240 | 1 | forward | .950 | 1.255 |
| 97088 | 480 | 4 | reverse | .937 | 1.009 |
| 97090 | 960 | 4 | forward | .951 | .986 |

Reject for now. Modest bacterial gains did not generalize consistently
and the single-thread OrthoBench penalty was substantial.

### Worker change validation (beca8f2c)

141 targeted tests. Clean checkout, portable CPU kernels and local
test.coverage (97085): 1861 unit tests passed, 3 skipped, 21 integration
tests passed, 5955/6468 lines (92.07%). Research suite: 71 passed.
Portable sequence-only bacteria CLI on four cores (97086) vs native
one core (97011, 6948937e): compare_profiles.py parity-97011
parity-97086 --require-raw agreed on all nine comparisons and all eight
output files. Portable batch_viterbi_c scored 1458013 search candidates
and 113078 expansion rows; no SIMD multipair backend in this run.
32-core follow-up for builder_memory.py, same four-proteome profile,
128 GiB, Slurm 97099 after the pre-existing 97067 count trial.

### Fresh development CLI simulations for candidate alignment policies

Application beca8f2c (native, CPU-only) with four physical cores per
diagnostic, 16 GiB. Use simulation_policies.py ARCHIVE PREVIOUS BUILD
KALIGN NEW_DIR, where KALIGN is the absolute executable path, BUILD the
built package prefix, and PREVIOUS the complete earlier simulation panel
including its controls. For the ordinary variable-length panel PREVIOUS
is sim-96582. For the separate terminal sensitivity analysis add
--terminal-indels and use sim-96646. Use the same environment as the
earlier simulations. No benchmark timing eligibility or new seeds.
The reference CLI runs directly; simulation_policy_cli.py enters the
research alignment override before calling the same CLI entry point.
Each arm starts with fresh inputs, no shared search, alignment or tree.
No public CLI policy added.

- 97104: terminal --indices 0. All methods completed. Fresh exact arm
  reproduced the earlier frozen MAFFT inventory. All three alternatives
  executed 98 alignments each and produced the reference pair score.
- 97105: ordinary --indices 57. All four arms reproduced the documented
  missing-marker outcome. Exclude from means, not from the failure count.
- 97110: ordinary --indices 0 through 69 excluding 57 (enumerated).
- 97111: terminal --indices 1 through 13 (enumerated).

Use audit_policies.py ARCHIVE sim-96582 spol-97105 spol-97110 --table
NEW_TSV, and analogously sim-96646 spol-97104 spol-97111 with
--terminal-indels. Require the same executable, inputs, command set,
checked reference, truth and score readbacks across splits. Inspect
per-condition precision and recall changes as well as mean F1.
Both initial cases passed independent readback; 76 tests passed. Final
results pending. Only the full ordinary panel can evaluate the simulation
gate. Promotion also requires the separate OrthoBench and QfO screens.

### Strengthen resource evidence before the timing freeze

The 96 physical cores on this host carry 192 logical CPUs. A high system
busy count alone does not quantify activity on the other threads of the
32 selected cores. Resolve Linux thread_siblings masks before starting
the timer. Record cumulative busy ticks for the siblings alongside host
and task counters. Retain samples.jsonl and clocks.json; panel_design.py
now checks the raw trace hash and recomputes the sampled peaks, affinity
counts, CPU, wall, utilization and competing work. The cgroup high-water
mark and OOM counts still come directly from the end-of-run counters.
Never discard a run solely for high unrelated activity.

One-CPU Slurm instrumentation checks (not timing observations), child
allocating 16 MiB and sleeping 2.1 s after a short compute loop. Job
97123 used a shell wrapper without exec. The unpinned extra process was
detected at all four samples. Jobs 97124 and 97125 with exec had zero
violations. Independent trace readback reproduced all sampled summaries.
Fail before launching inference if the initial sample includes another
process or unpinned thread. 81 tests passed. A 32-core diagnostic with
the revised runner and beca8f2c bacterial Seq is queued as 97126, after
97099. The earlier smoke runs predate these fields; no pilot is eligible
for the primary timing panel.

### Pairwise MAFFT threading outcome

97047 complete. See mafft_threads_97047.tsv. All 18 families have
matched input hashes and both alignments equal the archived control.
For the six slow cases, elapsed sums (one vs four threads) were 913.339
vs 825.403 s, CPU 913.161 vs 939.154 s. Median paired wall/CPU ratios
.945 and 1.041. Family0000313 contributed 64.98 of 87.94 seconds saved
(410.70 to 345.72 s). Keep one thread per family. Extra cores cost
throughput when other families are waiting; the controls show little
benefit. No end-to-end timing evidence for a tail-specific policy.

### Eight-proteome search and joint gap masking

96151, base-8-phy-nohp, search only. Across all 64 directed comparisons
(130172247 scored candidates, 8 search workers), sum the worker CPU
fields for parse_encode, prepare_kmer_index, prefilter_candidates,
build_profiles_batch, batch_viterbi_multipair_c, batch_estimate_evalues
and _filter_significant_indexed through each hits record. Of 46900.7
CPU seconds in those trace records, 31219.7 (66.6%) were Viterbi and
15307.1 (32.6%) filtering. This is not an end-to-end breakdown.
97127 and 97128 are queued after 97126 for lean-8-phy-raw and
lean-12-phy-raw using beca8f2c (before the masking change). Retain
fresh MAFFT reference profiles and compare_profiles.py --require-raw.

viterbi_proteomes.py, native beca8f2c vs isolated edits, same full-alphabet
options as 96775. Four alternating pairs per direction. All scores
matched scalar. Median paired CPU ratios in 008931845, 025152405,
Caenorhabditis, Canis order (overlapping query sets; masking_trials.tsv):

| Job | Change | Threads | Queries each | Pairs | Ratios |
| --- | --- | ---: | ---: | ---: | --- |
| 97138 | joint mask | 1 | 240 | 83408 | .953, .951, .958, .955 |
| 97140 | joint mask | 4 | 480 | 166180 | .960, .957, .961, .976 |
| 97139 | clipped cost | 1 | 240 | 83408 | .999, .999, 1.007, .995 |

- Keep b5435c1b. Avoid masking insertion and deletion individually
  inside the 32-lane recurrence. A lane is active over a contiguous
  interval on either axis. Nonpositive transitions preclude a profitable
  gap before entry, and a gap after exit cannot re-enter. Mask the joint
  maximum once before storing the diagonal. No allocation changes.
  97141: narrow_stress.py all 20473 comparisons matched. The measured
  prototype differs from the committed kernel only in comments and spaces.
  640 focused tests passed, 2 skipped. Research suite: 81 passed.
  Fresh native Phy CLI 97143, portable coverage 97144.
- Reject clipped cost. In plan_batches estimate twice the mean number
  of columns clipped at one edge for length T and half-band b as
  c(T) = 2b-T for T<=b else floor(b*b/T). Subtract c(first)+c(last)
  from the packed cost and c(first) from the single target width before
  block rounding. Trivial and inconsistent effect.

### Validation and terminal perturbation outcomes

97143, b5435c1b, four physical cores, three bacteria. compare_profiles.py
base-3-phy-raw parity-97143 --require-raw agreed on 9 comparisons,
1458013 candidates, 20495 significant hits, expansion and all 620
selected files. panel_check.validate additionally matched the 1424-file
inventory (3cc51bc78cf19f2cd88d499dda797a0e28e43a03019476489b8633e897d2e654).
Wall 101.59 s, CPU 330.44 s, process tree peak RSS .314 GiB; search
11.38 s wall (Viterbi 32.47 CPU), expansion 2.87 s and Phy 85.74 s.
Summed family time: 200.12 s alignment, 35.91 s tree inference; species
markers another 99.22 s alignment. Not matched timing evidence.

97104 + 97111, audit_policies.py with --terminal-indels as above, all
14 cases and four arms complete, no fallbacks. See term_spol.tsv.
Mean pairwise metrics (fractions), supplementary only:

| Policy | Precision | Recall | F1 | F1 change (percentage points) |
| --- | ---: | ---: | ---: | ---: |
| MAFFT auto | .996377 | .885522 | .927133 | 0 |
| fast_mafft | .996331 | .885501 | .927105 | -.00276 |
| retree_two | .996331 | .885476 | .927087 | -.00462 |
| kalign | .996331 | .885476 | .927087 | -.00462 |

Compare unordered gene_a/gene_b sets in orthohmm_pairwise_orthologs.tsv
within each case. On uneven_taxa_20261102 each alternative lost one
true pair and added one false pair. On divergent_20261101 fast_mafft
gained a true pair. The other 38 comparisons matched exactly. No
condition crossed the review threshold. The small systematic loss
on uneven sampling merits attention on the ordinary panel. These are
known development seeds with perturbed termini; no promotion decision.

### Clean tests and prefilter loop order

97144 clean checkout b5435c1b with baseline CPU kernels: 1870 unit tests
passed, 3 skipped, 21 integration tests passed, 5955/6468 lines covered
(92.07%). No remote CI conclusion implied.

Hypothesis: less register pressure from processing one diagonal at a
time in extend_bytes. Compare b5435c1b with scratch variants using
prefilter_trial.py, forward, 240 queries, one thread, compact postings.
97150 made the diagonal loop outermost with GCC unroll 1. Median paired
candidate/reference CPU ratios 1.0234 bacterial and 1.1510 OrthoBench.
97151 changed only GCC unroll 3 to unroll 1, ratios 1.0163 and 1.3737.
All ordered IDs and offsets matched. extension_stress.py, 97152 and
97153 respectively, both matched 50000 scalar scores including 11374
saturated cases. Reject both, retain the original interleaved loop.

### Sequential dispatch and OrthoFinder replicate readback

Preflight only. panel_queue.py prepare on the working build paths for
376c0a70 and b5435c1b and the 3.1.5 environment detected 8 and 32
Viterbi lanes. Dispatch preview: 54 rows; Slurm --test-only accepted
the first generated request. sacct recognized 97143 and 97144 as
successful. The preview created no jobs or timing observations. Use
new immutable paths after the final selection.

Check the validator against archived threadripper_scaling_v1 results.
For each listed run construct a temporary layout with out pointing to
orthofinder_full, native.log to measurement/native.log and input/ populated
by links to the corresponding profile_cli.inputs files. Call
panel_check.validate(root, "of-phy"). Check staged preparation.json
input_snapshot.datasets[0].inputs_in_native_order by basename and SHA256
against inputs; all matched. All measurement/command.json invocations
used the 3.1.5 executable, -t 32 -a 32 -S diamond. Count unique gene
pairs after verifying both native orientations for each taxon pair.

| Proteomes | Archived runs | Genes | Groups | Distinct pairs in run order |
| ---: | --- | ---: | ---: | --- |
| 4 | 02, 10, 18 | 73266 | 24489 | 88890, 88890, 88890 |
| 8 | 04, 12, 23 | 165168 | 33786 | 597451, 597451, 597451 |
| 12 | 06, 25 | 251378 | 35454 | 1487084, 1487146 |

MCL partition, final partition and rooted topology were invariant
within each size. The four-input trees differ in branch lengths; the
eight-input summary tables differ in bytes but not distinct pair sets.
For 06 vs 25, first check SpeciesIDs and SequenceIDs byte equality;
then take the set differences of audit_orthofinder_pair_tables.read_table
per unordered species pair, and map endpoints to Orthogroups.txt.
One taxon pair differed: 62 additions, zero losses, 25 genes in one
group. A real discrepancy, not an accuracy determination. Do not infer
its cause from these observations. The diagnostic 96391 also passed
the expanded check (2487 pairs). No archived runs are eligible for the
new timing panel.

### Eight-proteome baseline completion

96151, 376c0a70, base-8-phy-nohp. CPU-only, 32 cores, 128 GiB,
canonical collection, shared Threadripper, instrumented diagnostics
only. 3036.12 s wall, 77759.06 CPU s, 9.266 GiB sampled process-tree
RSS. Search 1749.92 s, expansion 250.42 s, clustering 26.21 s, candidate
expansion 6.90 s, phylogeny 988.11 s. Of expansion, 116.0 s in profile
construction, 47.8 s filtering, 33.2 s scoring. compare_profiles.inspect
reproduced 64 comparisons (130172247 search candidates, 6918235 hits),
raw fingerprints and both expansion traces (3293929 and 126670 rows).
panel_check.validate checked 36024 files, 165168 genes, 56918 groups
and 340183 ortholog pairs. Reference inventory:
9d5e8a0e882f9ee18ce655d5cfa6b3d0ee55a79f82fd5fad8e7f975272ea98fa.

7121 gene-family tasks. Sums, not wall times: alignment 24634.2 s
(84.3% of alignment + tree), tree inference 4581.4 s. The longest
71 alignments consumed 21.3% of alignment time, longest 712 took 56.5%.
Marker alignment 286.9 s across 200 families; species inference 46.7 s.
schedule_replay.py on the phylogeny directory: observed span 924.3 s,
modeled original 924.0, decreasing residues 916.6 and duration-first
oracle 916.5. The residue sort nearly doubles the concurrent residue
proxy from 1512215 to 2855631 for <1% modeled benefit. Do not adopt.

### MAFFT serial and output controls

mafft_serial.py PHY_DIR NEW_DIR --count N, 1 core, 7.525, b5435c1b.
97236 used parity-97143/out/orthohmm_phylogeny (24 size midpoints);
97237 used run_24/orthohmm_satellite_v2/orthohmm_phylogeny (48).
Four-position balanced order; reference --thread 1 --auto --anysymbol.
serial uses --thread 0; serial_progressive adds --threadit 1 to serial;
quiet adds --quiet to reference. Raw paired data in mafft_serial.tsv.
Re-read all 288 alignments and input and reference hashes, validate widths,
identifiers and residues. CPU and wall sums in seconds; median within-family
CPU ratio to reference, and byte differences vs archived alignment:

| Sample | Mode | Wall | CPU | Ratio | Changed |
| --- | --- | ---: | ---: | ---: | ---: |
| 24 | reference | 14.31 | 14.03 | 1 | 0 |
| 24 | serial | 13.62 | 13.34 | .979 | 7 |
| 24 | serial_progressive | 14.31 | 14.02 | 1.006 | 0 |
| 24 | quiet | 14.22 | 14.07 | .987 | 0 |
| 48 | reference | 135.70 | 134.55 | 1 | 0 |
| 48 | serial | 119.40 | 118.36 | .953 | 26 |
| 48 | serial_progressive | 132.33 | 131.14 | 1.010 | 0 |
| 48 | quiet | 130.99 | 130.62 | .986 | 0 |

Serial cannot be assumed exact. Reject as an exact change and do not
promote to an algorithm screen for this small benefit. Neither alternative
justifies a new command or losing diagnostic output.

### Compact lookup in candidate reranking

Hypothesis: two 64-byte registers can hold a symmetric 20-letter matrix
with substitution scores from -4 to 11. Use the 210 lower-triangle
entries biased by four, with entries 128-209 in the upper nibbles.
One two-register lookup using the low seven index bits, then select
the nibble by the high bit. Preserve unknown score -4, wider matrix
lookup on any failed guard and exact scalar retry at saturation. One
format byte per shared table. No extra data per sequence or score change.

prefilter_trial.py on the b5435c1b native prefix with its own C source
as reference. Compare a nonsymmetric-capable four-bit table (rows 0-9
in low nibbles, rows 10-19 in high, two lookups), a symmetric prototype,
and application 1f94bacb. Use recorded N and threads and --reverse for
R, compact index, four alternating pairs; order and offsets identical.
See packed_filter.tsv. Median paired CPU ratios (candidate/reference);
overlapping subsets, not independent end-to-end replicates.

| Job | Variant | N | Threads | Order | Bacterial | OrthoBench |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| 97241 | asymmetric | 480 | 1 | F | .9824 | .9563 |
| 97242 | asymmetric | 960 | 4 | R | .9665 | .9877 |
| 97243 | asymmetric | 1920 | 4 | F | 1.0229 | .9794 |
| 97244 | asymmetric | 960 | 1 | R | .9877 | .9180 |
| 97246 | triangle | 480 | 1 | F | .9953 | .9289 |
| 97247 | triangle | 960 | 4 | R | .9423 | .9411 |
| 97250 | triangle | 1920 | 4 | F | .9524 | .9640 |
| 97251 | triangle | 960 | 1 | R | .9683 | .9611 |
| 97252 | triangle | 3840 | 4 | R | .8999 | .9926 |
| 97259 | application | 480 | 1 | F | .9605 | .9530 |
| 97260 | application | 1920 | 4 | R | .9649 | .9498 |
| 97266 | application | 960 | 1 | R | .9247 | .9594 |
| 97267 | application | 1920 | 4 | F | .9933 | .9652 |

97259-60 predate a comment correction; 97266-67 tested the committed
source. Prefer the single lookup for symmetric matrices, not the two-
lookup variant. extension_stress.py: initial asymmetric prototype 97240
and both prototypes with the final --packed mix (97255-56) matched
scalar. Earlier stress checks 97253-54 used elementwise max to symmetrize,
overrepresenting high scores; replaced with triangle copying and mixed
backgrounds. On 1f94bacb, 97261 --packed and 97262 standard: 50000
matches each, including 15586 and 11374 saturated cases. 712 focused
tests passed, 2 skipped.

97270 native 4-core bacterial Phy vs base-3-phy-raw, --require-raw:
all 1458013 scores, 20495 significant hits, expansion and 620 files
matched; same full 1424-file panel_check inventory as 97143. Search
10.63 s, expansion 2.64, Phy 80.85, total 95.48 s wall, 290.42 s CPU,
.314 GiB peak process-tree RSS. 97272 native 1-core Seq vs 97086
portable 4-core likewise matched all hits, expansion and eight files.
97271 local portable test.coverage: 1878 unit, 3 skipped, 21 integration,
5954/6468 lines. The single uncovered line vs 97144 was the scheduler
break when all work finishes before the species tree. Test-only cb722fe3
synchronizes this case and verifies late failure propagation. 19 focused
tests passed, including a coverage readback of line 1158.

97298 clean portable cb722fe3: 1879 unit passed, 3 skipped, 21 integration
passed, 5955/6468 lines (92.07%). Remote Actions still queued at check.

### Order sensitivity of archived families

For O3/O14/O22 use benchmarks/results/threadripper_scaling_v1 runs
03/14/22, orthohmm_satellite_v2; C is the canonical eight-proteome
376c0a70 baseline (96151). Staged input digests match, as do the hit
multisets including scores and multiplicity. Archived weighted graphs
are byte identical to one another. C changes an endpoint at a tie
(0.1646990045695685 for FBpp0308599); this gene remains a singleton.
The exported pair and confidence files match. As unordered partitions,
O14 and O22 match C, while O3 splits one three-gene group into two.

Run order_replay.py DEST GRAPH O3 O14 O22 C from native 1f94bacb on one
core, fixing GRAPH to O3 (97290) or C (97291). Discard 97288: it compared
refinement to reconciled groups without candidate expansion. Under both
graphs, the same initial Leiden partition (seed 4, CPM .1) and 58278
refined groups yielded 51681 satellite_v2 families per order. Each
replay reproduced its own source candidate partition. Relative to O3,
O14 replaced four groups and O22 and C each replaced the same two.
Thus hit order can affect expansion even with the graph held fixed.
This does not establish a prediction error or explain the final split.

97299: order_replay.py DEST O3 C O3 --canonical ARCHIVE. Reorder only
the last input by filename pair, preserving within-comparison order.
All three hit array payloads and the candidate, seed and merge files
then matched C byte for byte. 97300: DEST O24 O24 --canonical ARCHIVE
on the twelve-proteome run 24. Both orders had 62885 seed groups.
Original order recovered the archive. Canonical replay replaced 14 of
54445 candidate groups, covering the same 253 genes in the two affected
sets. These fixed-graph diagnostics are neither end-to-end accuracy nor
timing evidence. Recheck on fresh canonical inputs before promotion.

### Fewer live arrays during refinement

Hypothesis: do not widen both hit index arrays, and release intermediate
cluster buffers before the stable sort, to reduce memory on broad panels.
Use pair_memory.py CHECKPOINT CLUSTERS REF.py [ALT.py] --repeat 4
(once for the initial baseline), one physical core, no huge page advice,
fresh fork per arm, reversing order each pair. CHECKPOINT as in the
order replay: C for eight, O24 for twelve. CLUSTERS is the pre-refinement
Leiden file from 97299 or 97300, respectively. Compare 1f94bacb (same
function as cb722fe3) vs 7646f7f2. Initial controls 97304 and 97303:
671776 and 1671848 KiB. For each size all five output array hashes,
dtypes and shapes matched in all four repeats. Peak is child ru_maxrss
including the resident inputs and interpreter. Wall seconds exclude I/O.

| Job | Hits | Directed pairs | Old/new median wall s | Old/new median peak KiB | Median paired CPU ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| 97305 | 6918235 | 614786 | 1.2354 / 1.0469 | 671780 / 346764 | .8441 |
| 97306 | 18486508 | 809179 | 3.2980 / 2.6263 | 1671872 / 812668 | .8101 |

97305 reference first, 97306 candidate first. Retain 7646f7f2:
48-51% less peak memory in this step, not for the whole application.
Random differential check: 3000 cases with seed 20261221, up to 199
genes, partial partitions, strided arrays, signed int16/32/64 and list
indices, unequal lengths, float32/64 and default scores; byte-identical.
31 targeted tests passed after correcting an initial test expectation:
NumPy reduceat need not match a left-to-right Python sum.

97309 native four-core bacterial Phy vs base-3-phy-raw: match with
--require-raw (1458013 candidate scores, 20495 significant hits, expansion,
620 files); panel_check matched all 1424 files. Wall 64.97 s, CPU 239.93,
peak RSS .313 GiB, search 8.58, expansion 1.86, refinement .045, Phy
53.47 s. Shared-host diagnostic only. Portable 97310: 1881 unit tests
passed, 3 skipped, 21 integration passed, 5964/6474 lines (92.12%).

### Viterbi packing and width experiments

viterbi_proteomes.py ARCHIVE REF CAND NEW_DIR --count N --threads T,
7646f7f2 build and source as reference. Four alternating timing pairs
per direction, both arms checked against scalar, band 64. See
tile_trials.tsv; checked source and score digests on readback. Median
paired candidate/reference CPU ratios, query order 008931845,
025152405, Caenorhabditis, Canis. Overlapping development subsets.

| Job | Variant | N | T | Pairs | Ratios |
| --- | --- | ---: | ---: | ---: | --- |
| 97312 | interval | 240 | 1 | 83408 | .9876, 1.0601, .9732, .9886 |
| 97315 | prefix | 240 | 1 | 83408 | .9809, .9866, .9780, .9847 |
| 97316 | prefix | 480 | 4 | 166180 | .9735, .9802, .9809, .9960 |
| 97320 | combine | 240 | 1 | 83408 | .9944, .9983, .9971, .9755 |
| 97322 | masked | 240 | 1 | 83408 | .9707, .9604, .9926, .9833 |
| 97325 | plan64 | 240 | 1 | 83408 | 1.0032, .9983, 1.0001, 1.0085 |
| 97326 | masked | 480 | 4 | 166180 | .9653, .9632, .9587, .9684 |
| 97329 | masked | 960 | 4 | 330024 | .9770, .9706, .9154, .9576 |
| 97330 | e8928e30 | 480 | 4 | 166180 | .9826, .9723, .9667, .9936 |

- Interval: replace two comparisons by unsigned column-left <= right-left.
  Reject the mixed result.
- Combine: pack adjacent groups of >32 total targets when the spread
  plus twice the band is at most 255. Use signed saturating byte scores
  with zero at -128 and retry any lane reaching +127 using the int32
  column scan. Plan64 instead extends the existing cost planner to 64
  under that limit. Insufficient benefit for a new scoring path; do
  not ship either. Passing sampled comparisons does not establish
  exhaustive overflow correctness or how frequently retries occurred.
- Transpose two tiles of 16 residues by 16 targets with AVX2 unpack
  instructions on the 32-lane backend. Initial 97313 failed scalar
  comparison (column order); discard. Prefix: only complete common
  tiles, scalar remainder. Masked: use bounded loads also when some
  targets have ended. Keep the latter as e8928e30 after factoring it
  into a helper and remeasuring. No changes to bands or recurrence.
  These gains are for scoring only, not total search or CLI runtime.

narrow_stress.py 97319 (prefix), 97327 (masked), 97331 (committed
source) each matched 20473 scalar scores. Compile pack_columns_check.c
as indicated in the file against e8928e30: 512 equal/unequal batches
with separate target allocations matched under ASan and UBSan. Focused
native and fallback tests: 646 passed, 2 skipped.

97353 native four-core bacterial Phy, e8928e30: --require-raw vs
base-3-phy-raw matched all 1458013 candidate scores, 20495 significant
hits, expansion and 620 selected files. panel_check matched all 1424
files; 79.06 s wall, 270.55 s CPU, .315 GiB peak RSS, search 10.68 s,
expansion 2.41 s, Phy 64.55 s. The spread relative to 97309 illustrates
why these correctness checks cannot establish a timing advantage.
Research tests against this build: 92 passed. Local portable coverage
job 97354 started, 1887 unit passed and 3 skipped at last check.

97354 clean portable e8928e30 completed with 1887 unit tests passed,
3 skipped, 21 integration passed, 5964/6474 lines (92.12%).

### Fresh canonical bacterial alignment comparisons

Verify the full alignment comparison on the three-proteome panel before
using it on OrthoBench. As in PROTOCOL.md under canonical confirmation,
size 3, --cores 4, e8928e30, Kalign 3.4.0, MAFFT 7.525, FastTree 2.2.0
double, one Slurm allocation per arm, afterok dependencies. These four
development runs are instrumented and not part of the primary timings.

compare_profiles.py parity-97353 apol-97356 --require-raw reproduced
all 620 files and score fingerprints, and panel_check.validate matched
the 1424-file digest. canonical_alignment.py ARCHIVE apol-97356
apol-JOB ARM: all four arms have 6432 genes, the same 1458013 candidates
and raw scores, 20495 significant hits, same profile expansion, graph,
seed and candidate evidence and identical marker and family inputs.
All had 201 reconciled families, 200 marker alignments and the same
rooted species topology. Kalign had no fallbacks. Changed alignments
compare per-token aligned sequences after normalizing case, wrapping
and row order. Pairs compared with MAFFT --auto. Changes in confidence
are counted only for shared pairs.

| Job | Policy | Changed gene / marker | Groups | Pairs shared / lost / added | Changed confidence |
| --- | --- | --- | ---: | --- | ---: |
| 97356 | exact | 0 / 0 | 4653 | 1630 / 0 / 0 | 0 |
| 97357 | kalign | 199 / 192 | 4659 | 1452 / 178 / 137 | 9 |
| 97358 | fast_mafft | 201 / 192 | 4636 | 1517 / 113 / 200 | 3 |
| 97359 | retree_two | 198 / 179 | 4654 | 1509 / 121 / 117 | 6 |

| Job | Wall s | Phy wall s | Peak RSS GiB | Summed gene alignment / tree s | Summed marker alignment / species tree s |
| --- | ---: | ---: | ---: | --- | --- |
| 97356 | 84.99 | 71.03 | .298 | 161.56 / 27.56 | 88.89 / 3.07 |
| 97357 | 26.35 | 12.68 | .301 | 5.20 / 34.18 | 2.80 / 3.31 |
| 97358 | 80.59 | 65.59 | .300 | 101.57 / 32.53 | 121.41 / 2.97 |
| 97359 | 83.46 | 71.25 | .299 | 133.62 / 28.36 | 116.75 / 2.34 |

Summed durations overlap. No errors or gains against biological truth
can be inferred from disagreement. Kalign shifts most of the family
work from alignment to tree inference on these inputs; do not change
FastTree settings on the basis of this observation. Do not promote
without full accuracy evaluation. Research tests: 96 passed.

### Rejected prefix-minimum scan

Scratch prefilter against e8928e30, source digest
e016707d9aebca00f7bc89f01ab5fea4bc1dea706132501c1e7ace6719939d9e.
For packed symmetric scores only, replace the four local SCAN_SHIFT
steps by a signed saturating 16-byte prefix sum, four prefix-min
shifts including zero and a saturating subtraction to form the best
suffix. Keep the two cross-lane merges, carry and exact retry. Negative
sums bounded below by -64 within a tile. 97360: extension_stress.py
--packed matched 50000 pairs (15586 saturated). prefilter_trial.py
with four alternating pairs and exact ordered candidates/offsets:
97361, 480 queries forward one thread, median paired CPU ratios
1.0635 bacteria and .9966 OrthoBench; 97362, 960 reverse four threads,
1.0345 and 1.0349. No consistent gain; leave application unchanged.

### Candidate cap and sensitivity diagnostics

Hypothesis: a smaller initial candidate cap could reduce HMM work.
Check before changing any application setting. candidate_ranks.py
ARCHIVE --count 960 under e8928e30, four cores. Jobs 97374 and 97375
produced identical records. Same bidirectional, evenly spaced
real-proteome samples as the 960-query scoring trials. Rerun the
indexed search at cap 50 vs 100, k=4, minimum four hits, BLOSUM62,
64 band. Verify retained target and query IDs, normalized scores and
E-values are exactly the first 50 results per query or all if shorter.
Count significant hits with E < 1e-4, not reference ortholog pairs.

| Query | Scored | Skipped | Significant | Lost | Queries losing hits / all hits |
| --- | ---: | ---: | ---: | ---: | ---: |
| 008931845 | 79072 | 36269 | 475 | 76 | 57 / 29 |
| 025152405 | 61106 | 25028 | 314 | 62 | 42 / 18 |
| Caenorhabditis | 94979 | 47273 | 1788 | 311 | 104 / 12 |
| Canis | 94867 | 47047 | 1930 | 449 | 140 / 27 |

Of 330024 candidate scores, 155617 would be skipped, but 898 of
4507 significant hits would be lost, leaving 86 queries without any
significant hit in that direction. Reject cap 50 as an exact speed
change. These are candidate counts, not elapsed time savings or an
estimate of orthology errors.

Conversely, an earlier relaxed search (protected union of separately
capped four-hit and one-hit lists, not the uncapped probe below) already
failed the OrthoBench development gate. See benchmark_tools/results/
protected_union_stage_diagnostic_20261016/readback.json: final F1
-.6972, precision -1.0055 and recall -.4744 percentage points. This
does not establish statistical inferiority (see independent_readback.json
under protected_union_ob_uncertainty_20261016). Do not repeat that
policy or infer better accuracy merely from broader exposure.

candidate_limits.py ARCHIVE sim-96582 routes-97367.jsonl NEW_TABLE
on one core, e8928e30. 97372 and 97376 reproduced limits-97376.tsv
byte for byte. The 70 variable-length development simulations have much
smaller target sets than real proteomes. With minimum four hits and
unchanged frequency filtering, caps 50, 100 and all targets give the
same work and true-pair exposure in every case. Total 2431149 candidate
scores, including both directions and same-species searches. For
one hit without a cap, 22950139 potential scores (9.44 times as many).
This last count comes from the prefilter only; no relaxed scoring or
downstream inference was run. No truth labels enter the filter.

Among completed cases, the mean fraction of true ortholog pairs
present in either direction at four hits versus one uncapped was
83.16% vs 94.84% overall, 39.67% vs 80.10% for divergent, and 40.71%
vs 81.13% for divergent plus turnover. Candidate exposure is not final
recall. In particular the small simulations alone would not detect the
large loss of significant hits with cap 50 in the real-data samples.

### Repeated protein sequences

Use profile_cli.inputs and SimpleFastaParser over each input filename.
Count all uppercased sequences after the first exact occurrence,
resetting the set at each file for within-proteome repeats and retaining
it for panel-wide repeats. This is not a count of equal IDs or a bound
on runtime. Do not remove distinct genes or change target frequencies.

| Proteomes | Proteins | Residues | Within-file repeats / residues | Panel repeats / residues |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 6432 | 2102883 | 0 / 0 | 0 / 0 |
| 4 | 73266 | 36474860 | 1241 / 310177 | 1292 / 320379 |
| 8 | 165168 | 81374087 | 3955 / 1250703 | 4327 / 1325789 |
| 12 | 251378 | 127798408 | 7268 / 2556353 | 11755 / 3983394 |

Defer caching entire query results by sequence identity: within-file
repeats account for at most about 2% of residues on these inputs.
This is separate from reuse of target indexes across queries.

### Where simulated true pairs leave the pipeline

97368 and 97367: simulation_routes.py ARCHIVE sim-96582 NEW_JSONL with
376c0a70 (base) and e8928e30 (tiles7), one physical CPU each. Replay
all searches for the 70 existing development cases, not the confirmation
seeds. Recompute initial search results through the production indexed
scorer at fixed settings. Confirm directed significant-hit indices
and normalized scores against the four-core CLI checkpoints byte for
byte, and total scored candidate counts against the metrics. Reaudit
the earlier original/exact/FAMSA CLI outputs via read_case with legacy
receipts. This is not another full CLI run with e8928e30.

audit_routes.py ARCHIVE sim-96582 parity-97353 routes-97368.jsonl
routes-97367.jsonl --table development_routes8.tsv checked identities
of the builds and all case records, including digests of ordered
candidate IDs, normalized scores and E-values. All matched. Direct
evidence means either search direction. Together means membership
in the same expanded pre-alignment family, not a prediction of orthology.
Means over completed cases only, in percent:

| Condition | Cases | Scored directly | Significant | Together | Final recall |
| --- | ---: | ---: | ---: | ---: | ---: |
| All | 67 | 83.16 | 82.97 | 89.14 | 88.62 |
| Divergent | 9 | 39.67 | 38.76 | 57.52 | 57.30 |
| Divergent and turnover | 8 | 40.71 | 40.06 | 62.08 | 61.55 |

Across 153776 true pairs in those cases, 131874 TP, 531 FP, 21902 FN.
These pooled counts are descriptive, not independent observations or
the denominator for case-mean recall. Of the FN, 21112 (96.4%) are
between different expanded families: 20577 lack direct candidate
evidence, 292 were directly scored but nonsignificant, 243 had a
direct significant hit. Only 790 FN fall within a candidate family.
No predicted pair crossed family boundaries. A different aligner alone
cannot recover between-family misses under this reconciliation scheme.
Direct hits are not necessary either: 11813 TP lacked one. Do not
attribute all errors to a single stage or assume relaxed filtering
would correct them.

No scores for cases 57, 59 and 66. In 57 and 59 the two unplaced taxa
shared 101 single-copy families but no family with any remaining taxon.
In 66 one family bridged the unplaced taxon to others but was multicopy.
No connected single-copy marker was available in any of the three.
100 research tests passed, including missed-pair accounting, absent
scores, placement evidence and a non-prefix cap change.

### Process-tree sampling and installed CPU wheel

Before application 7f74d7e0, the Linux RSS sampler read only the thread
leader's children. With one persistent ThreadPoolExecutor worker starting
a Python process holding a 48 MiB bytearray until stdin release, e8928e30
reported 11010048 bytes for both parent and tree, omitting the 58195968
byte child. Reading all live task children with process-level deduplication
gave 9437184 + 58195968 = 67633152 in the repeat. Nineteen metrics tests
passed. This only affects optional monitoring. At 32 persistent workers,
each starting one waiting Python interpreter, sample 150 times per arm
in ABBA order (process_time). Median CPU ms/sample A=.073, B=4.282,
B=4.308, A=.070. A found 0 children, B all 32. This is not an estimate
of application runtime. Both arms in the timing panel include opt-in
monitoring, so allow for differential sampling overhead.

Build a clean 7f74d7e0 checkout with ORTHOHMM_CPU_TARGET unset and a
CPU-only PATH (/usr/bin:/bin; absolute Python 3.10), pip wheel
--no-build-isolation --no-deps --no-cache-dir, then pip install
--no-index --no-deps --target into a fresh directory. All three
loaded libraries (HMM, prefilter and pair alignment) were under this
installation. Maximum compiled multipair width 32. Fresh profile_cli.py
3 phy --cores 4 using that prefix (97401) matched 96735 with
--require-raw on all 9 comparisons, 1458013 ordered candidates, 20495
hits and expansion. All 1424 scientific files matched. Wall 76.59 s,
CPU 256.71 s, Phy 64.23 s. Phy sampled RSS 0.608 GiB vs 0.239 in 97353
before the monitor fix. Do not compare old and new internal memory
estimates as evidence of an inference regression or improvement. The
panel's independent task cgroup observations cover both versions.
Summed RSS may double count pages and miss transient peaks.

### Common band interior (not adopted)

In batch32 split the column loop at floor(i*longest/L)-bw and after
min(shortest, floor(i*shortest/L)+bw). Between those boundaries all
lanes are active. Use unmasked match and gap instructions there only.
Scratch C source 7cd811286951fffd4804d88eba4e8f2dc8eee10da1830d056500292802ecdc8b
vs 7f74d7e0, viterbi_proteomes.py as in the packing trials, four
alternating pairs, same query order. All scores matched scalar.
97402 (240 queries, one thread, 83408 pairs) median paired CPU ratios
.9825, .9865, .9957, .9921. 97403 (480 queries, four threads, 166180
pairs) .9814, .9863, .9962, .9980. The largest two datasets gained
under 0.5% in this substep, insufficient to maintain separate loops.

### Development simulation alignment comparison

97105 and 97110, audit_policies.py as specified above. See dev_spol.tsv
(280 rows). Fresh exact control and three alternatives; all 70 development
cases accounted for. Same three disconnected marker failures 57, 59 and
66 in every arm, no new failures or alignment fallbacks. No reserved
seeds used. Mean over the same 67 completed cases, fractions except the
final column. Compare unordered ortholog sets as for term_spol.tsv.

| Policy | Precision | Recall | F1 | Changed pair sets | F1 change (points) |
| --- | ---: | ---: | ---: | ---: | ---: |
| MAFFT auto | .996641 | .886212 | .923616 | 0 | 0 |
| fast_mafft | .996492 | .886246 | .923587 | 10 | -.00284 |
| retree_two | .996651 | .886353 | .923777 | 2 | +.01614 |
| kalign | .996623 | .886348 | .923772 | 3 | +.01559 |

All three passed the mean simulation F1 gate. No condition mean crossed
the 0.5-point review threshold. Uneven sampling showed no loss here.
Under divergence alone, fast_mafft lost .0650 points of recall and
.0735 of F1; in divergent + turnover, precision fell .1384 points,
including 15 fewer TP and 30 more FP in case 10 (F1 -.7586 points).
This loss merits caution even though the primary simulation rule is
over cases. Both retree_two and kalign changed scores only in divergent +
turnover. Most of the gain was in case 52 (+27 and +30 TP respectively).
A leave-one-case-out diagnostic, dropping the largest gain from each
mean, yields F1 changes of -.01713, +.00095 and -.00095 points for the
three alternatives. No robust accuracy gain established. Still require
OrthoBench, QfO and independent validation before any default change.

### Twelve-proteome search costs

Local baseline CPU coverage 97400 on 7f74d7e0: 1889 unit tests passed,
3 skipped, 21 integration passed, 5964/6474 lines (92.12%).

96152 search only, base-12-phy-nohp 376c0a70, 32 physical cores. Sum
the same seven worker CPU timers as 96151 through each filtered result.
All 144 directed pairs, 298209630 candidates (raw counts agreed), all
via native multipair max width 8; 18486508 hits, matching checkpoint.
Of 94426.23 CPU s, 62075.23 (65.74%) Viterbi, 31547.36 (33.41%)
filtering, 687.95 parsing/encoding, 58.40 indexing, 49.77 profiles,
4.90 E-values, 2.62 significant hit selection. Not total elapsed time.

Diagnostic: sample_search.py ARCHIVE NEW_DIR --count 240 with four
physical cores (48-51), four OpenMP threads, CPU only. Sample 240
evenly spaced queries per proteome, full target at offset five modulo
12 in filename order. Fresh interpreter each time. A = same native
376c0a70, B = native 7f74d7e0 wheel above. audit_sample_search.py
ARCHIVE A1 B1 B2 A2 checked all traces, input and code digests within
arm, ordered candidates, raw and normalized scores, E-values and hits.
All matched, 284719 candidates, 15696 significant hits; native multipair
maximum widths 8 and 32 respectively. Summed worker CPU seconds:

| Job | Arm | Parse/encode | Index | Filter | Viterbi |
| --- | --- | ---: | ---: | ---: | ---: |
| 97408 | A | 46.90 | 5.16 | 31.41 | 56.51 |
| 97412 | B | 4.26 | 2.97 | 5.15 | 8.29 |
| 97413 | B | 4.71 | 3.52 | 5.75 | 9.01 |
| 97414 | A | 40.61 | 4.42 | 26.75 | 50.15 |

Combined filtering + scoring CPU A/B 6.54 and 5.21 in the two adjacent
pairs. Viterbi still accounts for 61-62% of these two components in B.
The full input is parsed and indexed but only a subset is scored, so
do not use these data for stage fractions in full inference or as
elapsed-time comparisons. Shared host, no OrthoFinder arm here.
102 research tests passed including rejection of repeated directories,
changed binaries, altered raw scores and incomplete comparisons.

### Simulation reproducibility and Seq parity design

97458 / 97459: baseline and divergent 20261101, already used in
development. With Zombi at 8db13ee4ba007f46c17f38586d31e5aa617c1647
and the original zombi_env_v1 Python 3.10.13, no user site or PYTHONPATH,
PYTHONHASHSEED=0 and OMP, MKL, OpenBLAS threads 1, repeat
prepare_simulation_panel.py --source ZOMBI --variant variable_length_v2
--output NEW_DIR at research 050c0a86. Rerun only these two labels via
run_simulation_generation.py with --panel NEW_DIR --manifest
NEW_DIR/manifest.json --manifest-sha256 HASH --run LABEL --evidence
NEW_DIR/execution/LABEL. Local manifest SHA256
8fff2683a17599af76198065d8485b9bd2bbccf59d63821aa033d09a79e8c62f.
No reserved seed was used.

verify_simulation_histories.verify_generation checked both receipts.
compare_histories: all 437 biological history files matched between
baseline and divergent and against both archived histories. All 36
input FASTAs identical for these and missing20, uneven_taxa and
taxon_count_control. All five truth records identical after removing
only family_length_assignment.absolute_path on the native inputs;
first verify the paths point to the respective family_lengths/20261101.json
and both match b235d5ea180556c046abfe3d82c8bb03cfcd1e810c2b65d4a1668a765b9c2f4d.
Against publication_variable_generation_v2 the generation sources match
apart from benchmark_production.py (CLI changes, not file_record) and
the historical protocol now includes the runtime correction notice.

97462 and 97463: profile_cli.py ARCHIVE NEW_DIR 8 seq --cores 4
--prepared-input SIM/prepared/divergent_20261109/input. Use the base
376c0a70 and rss9 7f74d7e0 prefixes. simulation_sequence.check_case
matched both arms on all 64 directed searches, 40400 candidates including
raw scores, 2754 significant hits, expansion and eight files. Both
reproduced the archived Seq F1 of 0.592798. This is case 57, historically
missing connected markers in Phy. Run the entire Seq panel as job 97467
including a fresh repeat of case 57. No confirmation cases here. 106
research tests passed.

### Variable taxon counts and slow alignment trials

97467 stopped after index 18. The profile driver allowed six but not
five species for a prepared dataset. Argument parsing failed before the
first inference of index 19. Keep the scaling whitelist unchanged;
for --prepared-input require the actual number of staged proteomes
and at least two. The 30 derived inputs contain 12 sets of five,
8 of six and 10 of eight. With c00f33b9, before changing the driver,
verify manifest.json against that driver and both build inventories,
repeat check_case on the first 19 rows and require exact equality to
each recorded checked.json, plus no other completed cases. All passed.
Continue with simulation_sequence.py as above in a new directory,
--indices 19 through 69 inclusive (enumerated), 97492. Keep exactly one
paired comparison per index, excluding the earlier case-57 smoke.

For the completed 4/8 profiles, classify each candidate_fastas entry
using alignment_screen.alternative_command with method kalign. Sum
the corresponding trace seconds for stage alignment. Count the fallback
as a subset. No changes to the length or alphabet criteria.

| Profile | Families | MAFFT s | Require MAFFT fallback | Fallback s |
| --- | ---: | ---: | ---: | ---: |
| 96150 | 3951 | 36378.1 | 6 | 152.4 |
| 96151 | 7121 | 24634.2 | 24 | 180.5 |

The six slowest alignments in each trace all met Kalign eligibility.
97493 then 97494, alignment_pilot.py ARCHIVE NEW_DIR --slow-profile
base-N-phy-nohp --families 6 --slow-kalign KALIGN, N=4 then 8,
7f74d7e0 wheel on one CPU, single-thread MAFFT, Kalign and FastTree
as above. Use six permutations of the three challengers. The reference
is the archived MAFFT result on each family, measured with concurrent
workers. No cross-run speed ratio or formal timing. Check alignment
width, identities and residues, raw tree hashes and the reference
species tree. Compare calls before membership constraints, not against
truth. These are selected outliers, not a representative sample.

### Leiden memory trial design

97495, one core; use accuracy.load_accuracy_checkpoint and
build_rbnh_edges on the frozen 4, 8 and 12 profiles. On the 12 input
graph (1803122 edges), process CPU seconds for remapping and stacking
were .310 vs .003 for stacking directly. Graph creation 2.843, weight
attachment .104, find_partition 31.282, collecting and sorting groups
.421. The main hypothesis is reducing memory retained during optimization,
not a large speed gain. Test passing weights directly instead of storing
a second copy on igraph, releasing the temporary edge matrix before
partitioning and using global endpoints directly when all genes are
vertices. Retain edge order, CPM .1 and seed 4.

leiden_trial.py PROFILE REF CAND NEW_DIR, using the 7f74d7e0 CPU prefix,
one physical core, igraph 1.0.0 and leidenalg 0.11.0. Rebuild the initial
graph from hits once, then run ABBA in fresh processes with fixed input,
verifying cluster files byte for byte. Wall and CPU cover the in-process
clustering call only, peak includes the child interpreter and input.
97506 on 8 proteomes: clusters identical, reject memory evidence. All
four ru_maxrss values exactly matched the graph preparation process
(544676 KiB). A separate 80 MiB parent-allocation test gave 90624 KiB
ru_maxrss vs 7680 KiB VmHWM after exec. Use /proc/self/status VmHWM
in fresh children instead. Jobs 97507 (12) and 97511 (8). No use of
this counter in the matched panel, which monitors task cgroups.

### Graph results and application 6cb1dd05

A = 7f74d7e0, B = 6cb1dd05. Trial source and committed externals.py
matched byte for byte. SHA256 A 5304b4190b01a53c7c4e3235f9d1df9e7eff1f01d09633d07750103487268115,
B 908f6b0b0c9144c498bc22016b0a0f0ebd5843ef175e1114cea444dcc7f3cc37.
For 97517 swap the two arguments to repeat the smaller trial in reverse
order after a CPU ratio reversal. Times in invocation order, seconds.
Rechecked the stored digests against every cluster file and both modules.

| Job | Edges | Order | Wall | CPU | VmHWM KiB |
| --- | ---: | --- | --- | --- | --- |
| 97507 | 1803122 | ABBA | 28.640,27.955,27.857,29.322 | 28.616,27.935,27.844,29.321 | 508612,457332,457336,508796 |
| 97511 | 595751 | ABBA | 13.641,16.114,12.914,13.294 | 13.641,16.114,12.913,13.293 | 286380,252580,252944,286376 |
| 97517 | 595751 | BAAB | 14.159,13.973,14.571,15.541 | 14.158,13.971,14.569,15.540 | 253056,286392,286384,252936 |

All partitions identical within graph. Retain for approximately 10%
and 12% lower isolated clustering process peaks on 12 and 8 inputs,
respectively. Paired CPU B/A median .963 on 12 and 1.040 on 8 with
the latter ranging from .971 to 1.181. No speed claim or inference
that these are improvements to whole-pipeline peak memory. Monitor the
full-panel stages separately.

97510: NumPy default_rng(671981), n=2,3,4,9,16,50,120,400 in order,
int(n*f) edges for f=0,.25,1,3, isolates False/True, resolution .1
then auto, seed 0 then 4. Per combination draw a (2,edges) int32 matrix
of endpoints in [0,n-1), then weights from [0,.001,.05,.5,.9999,1].
Both cluster bytes and auto-resolution messages matched across 256
cases. 37 focused app tests passed. Validate actual candidate on the
clean four-core, three-proteome MAFFT CLI 97515 vs 96735: 1458013
candidates, 20495 hits, raw scores and expansion, all 1424 scientific
files identical. Wall 84.64 s, CPU 267.25 s, sampled RSS .602 GiB.
These are instrumented development runs only.

### Development validation readback

Portable coverage 97516 on 6cb1dd05: 1893 unit passed, 3 skipped,
21 integration passed, 5966/6476 lines (92.12%). Research: 108 tests
plus 13 generation, parameter and history tests passed.

Sequence: use simulation_sequence.py --read on the second split (97492).
For a joint readback, verify both driver hashes (c00f33b9 for 97467,
the corrected driver for 97492) and both package inventories. Re-run
check_case and compare to checked.json at indices 0-18 in the first
directory and 19-69 in the second, checking directories and indices
for unique coverage. See sequence_development.tsv. Exact comparison
of 376c0a70 and 7f74d7e0 (before the Leiden change). 70/70 completed,
3788 directed comparisons, 2431149 candidates, 333220 significant hits,
identical raw and normalized scores, E-values, expansion, graph and
partitions (560 files). All 70 archived Seq scores reproduced. Recheck
the exported TP/FP/FN ratios independently and join on condition, seed
and index to the exact rows in dev_spol.tsv. Per-case means:

| Cases | n | Precision | Recall | F1 |
| --- | ---: | ---: | ---: | ---: |
| All Seq | 70 | .925941 | .859336 | .866328 |
| Seq where Phy completed | 67 | .925677 | .878740 | .878960 |
| Seq where Phy lacked markers | 3 | .931840 | .425969 | .584209 |
| Phy where Phy completed | 67 | .996641 | .886212 | .923616 |

Do not compare different missing-data denominators as if paired. These
are development cases, not the confirmation set. Seq co-membership and
Phy reconciled pairs have different prediction semantics.

Slow-family diagnostics 97493/97494: see slow_challengers.tsv. Recheck
all tool and FASTA hashes, ordered family selection, width and residue
preservation. Rerun analyze against the saved alignments and trees with
only subprocess execution replaced by reading the recorded durations,
checking reconciliation outcomes and counts against each receipt. All
36 matched. Selected MAFFT alignment times summed to 3488.89 and
1030.12 worker-seconds in the original concurrent 4 and 8 runs. The
new one-core sums below do not provide matched speedups or accuracy.

| Size | Policy | Align s | Tree s | Changed groups / pairs (of 6) | Lost / added pairs |
| --- | --- | ---: | ---: | ---: | ---: |
| 4 | fast_mafft | 9.53 | 44.86 | 5 / 6 | 156 / 101 |
| 4 | retree_two | 98.90 | 50.78 | 5 / 6 | 91 / 91 |
| 4 | kalign | 5.05 | 32.39 | 5 / 6 | 152 / 99 |
| 8 | fast_mafft | 17.87 | 58.02 | 5 / 6 | 132 / 637 |
| 8 | retree_two | 197.53 | 58.66 | 4 / 5 | 132 / 294 |
| 8 | kalign | 11.63 | 43.93 | 5 / 5 | 139 / 520 |

FastTree exceeded alignment time for both Kalign and one-pass MAFFT
in each selected subset, unlike two-pass MAFFT. Keep the same reference
tree settings throughout the planned whole-panel alignment screens.

### Completed 12-proteome frozen baseline and order effects

96152 base-12-phy-nohp, 376c0a70, canonical high sensitivity plus
satellite_v2, 32 physical cores, 128 GiB, 0 reused tree checkpoints.
5211.70 s internal wall, 143669.65 s CPU, sampled RSS 11.963 GiB
during expansion (original monitor, see caveat above). Search 3221.10 s,
clustering 60.23 s, profile expansion 332.58 s, refinement 11.78 s,
candidate expansion 18.28 s, Phy 1553.15 s. Profile construction
124.21 s, filter 67.66 s, native scoring 48.50 s within expansion.
Diagnostic shared-host observations, not panel replicates.

compare_profiles.inspect: verified 144 comparisons including raw hashes
and both expansion batches (5014697 and 206929 rows), 26060 selected
files. panel_check.validate: 251378 genes, 59770 groups, 966439 ortholog
pairs, 43824 scientific files including marker alignments, digest
79dbf2d8f40e8c22064712dc6b8c52665386a62b28c039c925759e5eaa9a85b0.
200 marker alignments and species-tree inference separate. For 8681
reconciled candidate families the alignment and gene-tree sums were
37494.53 and 7686.43 s, respectively (82.99% alignment). As above,
93 families would require MAFFT fallback in the Kalign screen.
schedule_replay.py from the fresh Phy folder: 1443.01 s observed span,
1442.65 original modeled, 1416.77 decreasing residues, 1416.63 oracle.
The residue sort increased simultaneous residues from 2094698 to 4513293
for under 2% modeled reduction. Do not adopt from this evidence.

O24 vs this fresh baseline: verify proteomes and global gene and species
tables; apply order_replay.canonical to O24 hit arrays. All 18486508
hit records then reproduce the fresh arrays by dtype, shape and payload
hash, also matching job 97300. Source / canonical each reproduce their
respective 97300 stage-0 / stage-1 candidates, seeds and merge files
byte for byte. One graph endpoint differed as in the eight-proteome
comparison. FBpp0308599 at score 0.1646990045695685 remains a singleton
in both candidate and final groups. The fixed O24 graph replay already
reproduced the fresh candidates once hit order was canonicalized.

Set differences of sorted memberships: 14 of 54445 candidate families
replaced, spanning 253 genes, including 4 reconciled families (243 genes).
Identical rooted species tree. Four final groups replaced (172 genes).
evaluate_replay.compare_pairs with FASTA-derived species: 966426 shared,
13 lost, 13 added, no changed confidence among shared pairs. All 17
changed-pair endpoints fall among the 172, none on the changed graph
edge. This is not byte equivalence to historical arrival order.

Check the scored cluster partition hash against the materialized output.
run_membership_hillclimb.score_orthobench with official and independent
readbacks, identical references and evaluate_replay.assessment: on both
orders, weighted F1 74.1061%, precision 81.7705%, recall 67.7553%,
15 exact groups, all 70 group F1 values unchanged. This does not relax
the exact-output requirement between frozen and optimized canonical runs.

### Confirmation safeguards (development inputs only)

Checked the previous 40 runs and 70 derived/native labels per manifest
for fixed v1, variable v2 and zdev9 in the simulator environment. All
120 stage parameter seeds per panel agree with their run labels. This
is not the final prior-use audit. Prepared zdev11 via the existing
variable_length_v2 CLI, no simulation execution. Compared the entire
manifest with zdev9 after normalizing the output path and excluding
the size and hash of prepare_simulation_panel.py itself: identical,
including 120 parameter sets, length maps and 20 history checks.
run_simulation_generation.py --check-only for baseline_20261101 passed.
No reserved panel or length maps created. Keep the original research
revision with each older manifest for workflow-source verification.

### Four-proteome wide16 parity and QfO scorer validation

96369, b8db5ff3 wide16-4-phy-nohp, 32 physical cores, canonical,
MAFFT auto, same native diagnostic setup as 96368. compare_profiles.py
against base-4-phy-nohp --allow-legacy (96150; raw and expansion hashes
unavailable there) and scheduled-4-phy-raw --require-raw (96811). All
16 comparisons, 29041192 candidates, 1315469 significant hits, 11870
selected files, no reordered hits. Raw scores and both expansion batches
(1459858 and 43684) matched 96811. panel_check.validate for all three
gave 20174 scientific files and the same inventory digest
2f13b4b3060e79ddfc83c62070ac1f40263abce52cfff386e38c1e766d093d93,
including all 51644 ortholog pairs and their confidences.

96369 profiler: internal wall 659.06 s, CPU 14135.29 s, search 138.09 s,
expansion 70.02 s, Phy 436.11 s, original sampled process peak 4.674 GiB.
3951 family alignment and gene-tree calls each (7926.42 and 1148.58
summed seconds respectively; 87.34% alignment). Family0000313 alone
383.4 s here, 533.7 s in 96811 and 1495.2 s in 96150. One-minute
load averages at launch: 99.0, 149.9, 232.0 respectively. Despite
longer search and expansion than 96811, this older build had less total
wall time. Do not rank builds by those unmatched diagnostics.

97559, replay_qfo.py --preflight as 97033. Rechecked the historical
pair conversion (5959560 mapped without loss), all 48 native records
including 18 SwissTrees families, challenge axes, participant, native
aggregates and saved raw GO/EC/FAS data. All prior 97033 inputs and
F scores reproduced. Recheck via audit_scores on corrected_factorial_4
and corrected_factorial_7 using each corresponding corrected factorial
pairs results.json participant and retained_pairs, and summarize scores.
All six aggregates for both historical cells agreed. No new inference.

| Archived cell | Submitted | GO scored | EC scored | FAS sampled | GO | EC | FAS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| p1_c0_r0 | 9032719 | 145619 | 185664 | 38158 | .4722711 | .93203769 | .77658504 |
| p1_c1_r1 | 5959560 | 84211 | 117460 | 175357 | .49034928 | .96565050 | .76299331 |

FAS sampled 0.42% and 2.94% of submitted pairs respectively. GO and EC
means are conditional on assessed pairs, FAS on its unseeded sample;
neither the samples nor the eligible sets are assumed comparable. Use
the same native and raw-file checks on every new replay. These verify
score arithmetic, not annotation correctness or sampling independence.
113 campaign tests and 56 targeted native and functional tests passed.

### Alignment cost distribution and automatic refinement cap

Read per-family alignment seconds from each trace, requiring one match
per family to the gene-tree timers. The ten longest alignments account
for 12.12%, 6.20% and 6.00% of summed alignment time in 96150, 96151 and
96152. In the two other four-proteome profiles 96369 and 96811, 15.52%
and 13.87%. Family0000313 alone took 383.4 and 533.7 s, respectively.
The larger panels have more distributed work.

MAFFT 7.525 --auto takes the high-refinement local distance branch at
<100 sequences and maximum ungapped length <3000. Using the saved
candidate FASTAs, this branch represents 3905/3951 (94.73% of summed
alignment seconds), 7026/7121 (94.14%) and 8491/8681 (91.34%) in the
three frozen profiles. As a post hoc diagnostic, take the recorded
local_two results of 96893 only for this branch and keep auto otherwise.
Recheck all input hashes and sizes using the installed countlen. 47
of 48 affected; Family0011847 (36, max length 4390) retains auto.
Combined alignment + tree wall sums in the same sample: reference
283.56 s, mixed 232.79 s, 17.9% lower. Groups changed in one family,
pairs in two. This is a projection from existing pilot rows, not an
independent timing or a biological score. Below the 25% screen for
alternative aligners; do not pursue this additional policy now.

### Rejected posting-list prefetch trials

In phase_a_score of 6cb1dd05, reuse the next posting interval rather
than encoding the next k-mer again. In scratch only: start with an empty
interval; at each step first compute and prefetch the new interval
(empty for invalid, high frequency or past-end k-mers), then count
the prior interval. Flush at end. Four-ahead uses the same rule with
four pairs of int64_t offsets in a ring, four flushes instead of one.
One-ahead SHA256 33b5e47cb6c420a419b6079f955c54386c0d69c8885d77e3a34848610918e0aa,
four-ahead 4bf92defab1e5a4dfe90322cbc0db082f5f893d2a90ad350faad879d11a8f176.

prefilter_trial.py ARCHIVE REF CAND DEST --count N --threads T, compact
index, BLOSUM62 and four alternating pairs, --reverse for R. Ordered
candidates and offsets matched the reference throughout. Median paired
candidate/reference CPU ratios, only the prefilter, overlapping samples.

| Job | Ahead | N | T | Order | Bacteria | OrthoBench |
| --- | ---: | ---: | ---: | --- | ---: | ---: |
| 97583 | 1 | 480 | 1 | F | .8992 | .9300 |
| 97584 | 1 | 960 | 4 | R | .9748 | 1.0457 |
| 97585 | 4 | 480 | 1 | F | .8604 | .9640 |
| 97586 | 4 | 960 | 4 | R | .9996 | 1.0553 |
| 97587 | 1 | 1920 | 4 | F | .9720 | 1.0427 |
| 97588 | 4 | 1920 | 4 | F | .9540 | 1.0233 |

The first one-thread pairs varied widely (OrthoBench .875 to 1.665).
Neither approach improved the four-thread OrthoBench medians in either
direction; reject both. No claim about unsampled sequence equivalence.

### Full alignment replay audit

Use a single core, e55ea301 and the screening environment. From the same
working directory as the recorded relative commands, run:

```sh
python "$TOOLS/audit_family_replay.py" "$ARCHIVE" "$REPLAY" "$ARM" spol-97110/manifest.json
```

Check dispatch and program hashes against the cross-policy simulation
receipt, the actual pipeline source against the recorded input, alignment
inputs against run_24 and ungapped outputs against those inputs. Verify
all tree products against their checkpoint digests and family ownership.
Recompute the paired comparison and both OrthoBench scores. Checkpoints
are post-run integrity evidence, not reused calculations. The pilot
hashes verify present tool files; the MAFFT driver hash by itself cannot
establish identity of every helper binary at execution time.

97579 control replay-mafft-96292 exact: all 8881 alignments, 8681 tree
triplets and 966439 pairs including confidence matched the expected
inventories; no changed marker or family alignments, partition, species
topology, pairs, confidence or per-group F1. Alignment inventory digest
e0ef356f553c4bf2892cc305eb892407f0c313533a05fc79b5f2f9e137a0867b,
tree inventory 1838a4f2008c67621effae46af34e516fc881b8794bef4532527584a11db8410.
Queued 97580/97581/97582 after the two-pass MAFFT, Kalign and one-pass
MAFFT screens respectively. Do not use a screen before its audit passes.

### Two-pass MAFFT screen outcome and next checks

96928 completed. 97580 audited retree-96928 retree_two as above.
All 8881 alignments present, zero fallback; changed gap placement
on 8350/8681 gene families and all 200 markers. Species topology
unchanged, species-tree file different. Of 966439 reference pairs,
923287 shared, 43152 lost and 51530 added, 46992 confidence changes
among shared pairs. These are prediction differences, not truth errors.
All 8440 constraints present; 2620 detached vs 2588. Command log SHA256
027e26d84fe9303646f4a9bb2fa1af79d74034bc7483709fe929bf545366626a,
tree inventory 14a2dfbfdfac1bda3ebcb24ce095230fb0f8e85481ab229495b7b8719d7aef4a,
alignment inventory 517a489268f497f1504c7c31a7a7f584e2c228af86ae79625f75e48cfc418814.
769.96 s stage only. Do not infer a matched speedup from 96292.

| OrthoBench | Reference | Retree 2, two iterations | Change (points) |
| --- | ---: | ---: | ---: |
| Weighted F1 | 74.1061 | 74.2849 | +.1789 |
| Precision | 81.7705 | 82.3515 | +.5810 |
| Recall | 67.7553 | 67.6577 | -.0976 |

Per-group F1: 56 unchanged, 10 improved, 4 declined. Exact recovery
fell from 15 to 14 groups. Sensitivity check on the two replay.json
score.details.refog_records arrays: sum TP, FP and FN divided by
(genes - 1) per family. Compute precision, recall and harmonic F1,
matching both full scores; recompute 70 times omitting each group
in turn in both arms. F1 change ranged from -.808 to +1.562 points,
one omission below -.5, precision from -2.266 to +4.060, recall from
-.268 to +.163. Pass the prespecified all-family development gate,
but the sign is not robust. No tuning against individual groups and
no accuracy improvement claim. No default change.

Queued after 97128, sequential 32-core, 128 GiB inference jobs:

- 97593 e55ea301 replay_qfo.py ARCHIVE qret-97593 --aligner mafft
  --retree-two. 97594 offline scoring on eight cores after success:
  replay_qfo.py ARCHIVE qsret-97594 --score qret-97593.
- 97595 e55ea301 replay_ygob.py ARCHIVE yret-97595 --retree-two.
  May overlap offline scoring; no eligible timings.
- 97596 and 97597 fresh canonical profile_cli.py ARCHIVE DEST 12 phy
  --screen-policy exact and retree_two respectively on native 6cb1dd05,
  four threads per search worker. 97600 compare_profiles.py vs frozen
  base-12-phy-nohp --require-raw; 97599 canonical_alignment.py on the
  two completed diagnostic runs. See PROTOCOL.md. These runs check
  upstream identity, actual alignments and end-to-end accuracy before
  any aligner choice, not final timing.

115 campaign tests on 6cb1dd05; 32 focused tests also passed under
the actual e55ea301 replay build.

### Four-proteome raw Seq readback

96997 and 96998 completed as specified above, 32 physical cores each,
canonical collection, high sensitivity through infer, shared Threadripper.
All 16 comparisons, 29,041,192 candidates and raw scores, 1,315,469 hits,
two expansion score passes (1,459,858 and 43,684), eight checked files
including final groups matched with no reordering. 73,266 genes, 111,201
network edges, 35,242 groups. Additional Seq vs Phy check: summarize
all three traces for base-4-seq-raw, scheduled-4-phy-raw, wide16-4-phy-nohp.
Comparisons, raw scores and expansion matched; input hashes verified,
checkpoint hit arrays (queries, targets, scores) and network edges
byte-identical. Phy-specific outputs not compared to Seq.

| Diagnostic | Frozen 376c0a70 | Combined 6948937e |
| --- | ---: | ---: |
| CLI wall seconds | 326.56 | 83.10 |
| Search wall seconds | 236.80 | 52.20 |
| Profile expansion wall seconds | 78.57 | 19.55 |
| Clustering wall seconds | 7.48 | 7.55 |
| CLI CPU seconds | 9033.83 | 1638.32 |
| Search Viterbi worker CPU seconds | 4710.9 | 892.6 |
| Search prefilter worker CPU seconds | 2236.7 | 516.7 |
| Sampled process tree peak RSS GiB | 4.583 | 3.826 |
| Starting 1-minute load | 108.5 | 97.6 |

Single instrumented observation per revision. Observed ratio 3.93,
not timing eligible, not attributable to any one code change and not
an OrthoFinder comparison. Profile categories can be nested. Scoring
and prefilter remain the two largest search CPU costs.

### Eight-lane AVX2 lookup (f486dcca)

Hypothesis: avoid two gathers per cell without requiring AVX-512.
Pack two byte shuffle controls and one signed insert emission per lane,
once per column, in the existing workspace. No change to arithmetic,
banding, batching, the VBMI branch or scalar fallback. Read exactly
the 20 match bytes, split at 16, masking both lookups on unknown input.
AVX2 restriction applies to the Viterbi library only. This is not a
different physical processor or a claim about all AVX2 machines.

Use the same graph10 native 6cb1dd05 Python environment as above,
REF and CAND pointing to the Viterbi C sources at 6cb1dd05 and
f486dcca. Both compiled with GCC -O3 -march=x86-64-v3 -mavx2
-fopenmp -shared -fPIC. Pin one or four physical cores. Run:

```sh
python "$TOOLS/kernel_trial.py" "$REF" "$CAND" "$OUT1" --arch x86-64-v3
python "$TOOLS/viterbi_proteomes.py" "$ARCHIVE" "$REF" "$CAND" "$OUT2" --count 160 --threads 4 --arch x86-64-v3
```

Initial 32-byte stride prototype with _mm_loadu_si32 (97606, 97607)
matched scalar scoring, median paired CPU ratios .534-.789 on synthetic
shapes and .712-.759 on real directions. Prefer the 24-byte layout and
memcpy of the final four bytes to avoid newer compiler intrinsics.
97608 (one core): all 9,212 synthetic scores identical; eight alternating
pairs per shape. Median paired CPU ratios .811, .761, .761, .788, .786,
.762. 97609 (four cores): both report width 8; all 55,390 real scores
identical to scalar, all four hashes match archived 96967. CPU ratios
in folded_gaps.tsv query order .712, .692, .704, .594. No claim of a
stride-only improvement. Scripts now reject --arch x86-64-v3 unless
both widths can be verified; native trials still accept older sources.

97620 repeated the real test on one core with --threads 1 and the
width check. Same two binary digests and score hashes as 97609, median
paired CPU ratios .572, .601, .777, .784. See avx2_packed.tsv for all
real pairs, in seconds; measured direction order alternates by replicate.

97611/97612: copy graph10 separately and install the 97609 ref.so or
candidate.so as orthohmm/search/csrc/hmm_viterbi.so, respectively.
No other manifested code difference. Use each as PYTHONPATH for
profile_cli.py ARCHIVE NEW_DIR 3 phy --cores 4 in successive physical
four-core allocations. Both dispatched nine comparisons, width eight.
Compare each to base-3-phy-raw using compare_profiles.py --require-raw:
1,458,013 candidates, 20,495 hits, raw scores, expansion and 620 files
identical. panel_check.validate(..., "new-phy") on all three returned
1,424 scientific files, SHA256
3cc51bc78cf19f2cd88d499dda797a0e28e43a03019476489b8633e897d2e654.

| Diagnostic | AVX2 reference | AVX2 packed |
| --- | ---: | ---: |
| CLI wall seconds | 101.73 | 87.90 |
| CLI CPU seconds | 392.56 | 331.44 |
| Sampled process tree peak RSS GiB | .587 | .576 |
| Search wall seconds | 45.89 | 29.61 |
| Search Viterbi worker CPU seconds | 174.37 | 112.12 |
| Expansion wall seconds | 4.25 | 3.59 |
| Phylogeny wall seconds | 50.56 | 53.65 |

Retain for AVX2. Single shared-host diagnostic pair, not a primary
measurement. Do not add these savings to the 32-lane native results.
417 focused native tests and 116 research tests passed.

97615 clean f486dcca checkout with baseline CPU libraries, make
test.coverage: 1,896 unit tests passed, three skipped, 21 integration
tests passed, 5,966 of 6,476 statements covered (92.12%).

### Kalign OrthoBench screen: reject

97013, independently read back with 97581 (audit_family_replay.py
ARCHIVE kalob-97013 kalign spol-97110/manifest.json). Complete inventory:
8,881 alignments, 93 MAFFT fallbacks, 8,681 gene trees. 8,435 changed
gene-family alignments and 200 changed marker alignments, same rooted
species topology. All 8,440 constraints, 2,596 detached vs 2,588 before.
892,927 shared predicted pairs, 73,512 losses and 51,873 additions, with
58,782 confidence changes among shared pairs. Stage elapsed 390.56 s
from existing candidates; not a matched runtime. Log SHA256
1dcad9bb0ada842237e634e2e64ecec7d50c33828e30957f0d5b4bb4bc642845,
tree inventory 90c484f6cfba65ba15f665d5699d5abb28850e549ac35a44e27b3e97ff829834,
alignment inventory 80d8c5aaa9df886e96c48a759a83de1723f99bfc9b6f6d434dee6d55626cb89e.

| OrthoBench | MAFFT auto | Kalign policy | Change (points) |
| --- | ---: | ---: | ---: |
| Weighted F1 | 74.1061 | 73.4754 | -.6307 |
| Precision | 81.7705 | 82.1011 | +.3306 |
| Recall | 67.7553 | 66.4898 | -1.2655 |

Exact groups remained 15. Per-group F1 unchanged for 51, worse for 13,
better for 6. Same 70 paired omissions as for retree_two: F1 change
-.938 to -.120 (67 below -.5); recall -1.804 to -.538 (70 below -.5);
precision -.090 to +.500. Reject on the full weighted score, despite
the simulation mean passing. No further transfer screens, no retuning.

### Transfer family inventories

Under the e55ea301 replay environment use audit_transfer.py ARCHIVE
PANEL with one physical CPU. Require the original frozen hashes and
score preflight, family file counts, gene-tree triplets against all
checkpoints, marker identities and placement subsets against the
species checkpoint, supermatrix and rooted tree digests, species set,
residue-preserving alignment rows and ordered cross-species pairs with
their confidence and species assignments. These are retained evidence
checks, not independent truth or freshly inferred controls.

- 97660 ygob: 16 taxa, 7,623 candidates, 1,565 gene families, 200
  markers, no extra placement families, 533,892 predicted ortholog
  pairs. These are not the pairs used in the root HOG agreement score.
  Trees 5a850ab38e33aa84044ea946c3338b95da44dcee58f6bcbe7a44efac8de732a0;
  alignments 52c46da5313a5dfa41280ebd9466143ff82204cec5ddf5bdc3309fe9fd133c5b.
- 97661 qfo: 78 taxa, 351,739 candidates, 24,264 gene families, 26
  markers including one placement family, 5,959,560 predicted pairs.
  Trees 239a304d4969b4c550fc8b816c5ef642b4270bfd7b6fc3b02e8d0278203d25ab;
  alignments 2da636fce699f1e2d71f4a8f5de0af0668fa936abe138feab8842da74ea41eb8.

97665/97666 queued after 97593/97595 respectively. Append --folder
qret-97593 or yret-97595 --arm retree_two --pilot spol-97110/manifest.json
to the corresponding audit. Require both transfer audit and endpoint
readback before interpreting alternative-policy scores. No inference
reused from the historical trees. 118 campaign tests passed and 34
focused tests also passed using e55ea301.

### Paired input audit: development data only

97675 then 97681, one physical core, graph10 environment. Run
audit_simulation_inputs.py ARCHIVE/benchmarks/work/publication_variable_simulation_panel_v2
806aa1e5f6976c323ff2f6641dd88e25264e7417749e7d77565294666aee776b
NEW_INVENTORY.json --development. Recheck all T/G history pairs and
execution outputs via verify_inputs. Both inventories SHA256
cb6337afe0ce151c34b924980bda7597b78555763429ccb4a9c413fcf82f506b.
20 history pairs, all 70 cases ready. Across cases, 508 proteome files,
51,241 sequence records, lengths 101-500, 163,527 truth pairs. These
counts include repeated histories and projected subsets. Not independent
observations. No methods scored here.

The initial development check used check_history, which correctly
refuses reserved labels in older panels but would also refuse those
labels in the intended confirmation panel. Separated check_panel
(structure and simulator parameter labels) from the older-panel
collision check. 97681 repeated the inventory on this revision.
Tested the distinction using label-only records, no reserved lengths
or datasets created. 120 campaign tests passed.

### One-pass MAFFT OrthoBench screen: reject

97028 fastma-97028 (MAFFT --retree 1 --maxiterate 0), 97582 independent
audit_family_replay.py readback as above, arm fast_mafft. 8,881 alignments,
no fallback, different alignment in 8,482 of 8,681 gene families and
all 200 markers. Same rooted species topology, 8,440 constraints, 2,604
detached. 912,946 shared pairs, 53,493 lost and 57,721 added, 49,744
confidence changes among shared pairs. Log SHA256
094414b7180ecb11b996940247660cb04554c5fe9088ab30baa987d84f088383,
trees 09d1d3154fbb27d1ebce01925ed18a1f6d58f8c991bf5e8ef3d33c33d674bf6e,
alignments c0a14d1aac25e0c00adebfb9de3e4df751ff54756975a7797c143c76bc21af48.
Stage wall 491.84 s. Unpaired diagnostic only.

| OrthoBench | MAFFT auto | One-pass | Change (points) |
| --- | ---: | ---: | ---: |
| Weighted F1 | 74.1061 | 72.6696 | -1.4365 |
| Precision | 81.7705 | 80.4219 | -1.3486 |
| Recall | 67.7553 | 66.2805 | -1.4748 |

Exact recoveries fell from 15 to 14, per-group F1 unchanged in 58,
improved in 4 and worse in 8. Reject under the unchanged full-panel
margin. Neither one-pass MAFFT nor Kalign advances to transfer. Do
not select based on the relative timings or retune the iteration count.

Reproduce all three sensitivity checks (e55ea301 environment):

```sh
python "$TOOLS/family_sensitivity.py" replay-mafft-96292 retree-96928 kalob-97013 fastma-97028
```

Recomputes weighted aggregates from the 70 group records and omits
each paired contribution once. Does not remove genes from predictions
or reassign false positives. One-pass F1 changes -2.502 to -.089
points (69/70 below -.5); precision -4.113 to +2.034 (69/70 below
-.5); recall -1.635 to -.933 (all below -.5). Reproduced the earlier
Kalign and retree_two ranges. Diagnostic sensitivity, not confidence
bounds. Tests: 121 campaign and 35 replay-environment tests passed.

### Expansion memory and timing monitor readback

97067, 32-core expansion_trial.py scheduled-4-phy-raw pool-97067
--cores 32, folded 6948937e, 32/16/16/32 builder processes. Wall
11.822/10.639/10.785/11.592 s, builder wall 5.216/4.382/4.337/4.975 s,
expansion peak process-tree RSS 3.837/2.164/2.184/3.857 GiB. Fewer
builders helped on this old build but do not extrapolate to the
current workers or larger panels.

97099, builder_memory.py scheduled-4-phy-raw anon-97099 folded
slim-builder --cores 32. All 32 builders, ABBA, 6948937e vs beca8f2c.
Peak sampled anonymous memory 1.978/1.196/1.168/2.007 GiB. Median
reduction 40.7% in this isolated replay. Expansion wall seconds
11.288/11.344/10.855/11.112, not a reliable runtime gain. All eight
result.json records identical with workers and source fields removed:
8,294 profiles, 1,459,858 candidates, 147,657 hits, 5,157 profile
edges, both ordered score digests and weighted edge arrays identical.

97126 pilot-new-seq-97126 completed. Rechecked panel_design.recheck
and recheck_resources against the three bacterial inputs and eight
samples; matched panel_run.py digest, 32 unique CPU IDs, 128 GiB limit,
6,432 genes, 4,644 groups and eight scientific files. 6.732 wall s,
53.167 CPU s, 776,159,232 peak anonymous bytes, no affinity or OOM
violations. 73.54 outside busy core equivalents, including 4.11 on
SMT siblings. Bacterial diagnostic only, never timing-panel eligible.

### Three Kingdoms supporting transfer

Use the same e55ea301 replay environment as QfO, fixed-candidate
screen only. 97694 replay_three.py ARCHIVE tkcheck-97694 --preflight
and 97695 audit_transfer.py ARCHIVE three (one physical core each).
Verified 12 input proteomes, 443,217 proteins, 143,382 candidate
families, 21,444 constraints, 18,458 reconciled trees, 28 marker
alignments, 1,253,269 inferred ortholog pairs. Tree inventory SHA256
bbe183d53ae1d3e4576c4a2ea97d0416693d9759ab1fdb2e8f0b57339951a799;
alignments a16cc82b6aef5a77e578444203bf55765a5b0df33a6ec0fbe0c7de2cd8b59919.

Verified archived Seq and Phy partitions against their native outputs,
the historical panel and score files. 97698 reran score_three_kingdoms
on each archived orthogroups.txt; pair enumeration agreed with the
independent partition-intersection counts including all denominators.

| Archive | TP | FP | FN | Precision | Recall | F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Seq | 5176 | 0 | 2176 | 1 | .704026 | .826309 |
| Phy | 5685 | 0 | 1667 | 1 | .773259 | .872133 |

Only co-membership among 2,035 reference genes in 255 BUSCO groups,
all represented. Zero FP here does not imply genome-wide precision.
Use no reference-specific tuning or ranking based on these markers.

Queued 97705 after 97597: replay_three.py ARCHIVE tkret-97705
--retree-two, 32 cores, 128 GiB. 97706 after successful replay:
audit_transfer.py ARCHIVE three --folder tkret-97705 --arm retree_two
--pilot spol-97110/manifest.json. Require both score and family checks.
123 campaign tests and 37 replay-environment tests passed.

### Four-arm confirmation workflow: development pilot only

97721, four cores, PYTHONPATH graph10 plus the research tree:
confirmation_cases.py ARCHIVE/benchmarks/work/publication_variable_simulation_panel_v2
dev-inventory-97681.json confirm-dev-97721
cb6337afe0ce151c34b924980bda7597b78555763429ccb4a9c413fcf82f506b
--development base graph10 --indices 0 57. 97726 repeated with --read.
Base 376c0a70 and native 6cb1dd05, MAFFT auto. Both cases matched
through candidate scores, expansion, graph, Phy candidates and constraints
across the applicable arms. compare_profiles.py --require-raw separately
on each completed base/new pair found zero differences:

- baseline_20261101: 64 comparisons, 42,702 candidates, 6,684 hits.
  Seq F1 .994483 (8 files); Phy .999480 (56 checked files).
- divergent_20261109: 64 comparisons, 40,400 candidates, 2,754 hits.
  Seq F1 .592798 (8 files); no connected markers for either Phy arm.
  Do not impute F1 for Phy or remove the Seq pair.

130 research tests passed, including the paired readback of the
previous 70-case Seq and 67-complete-case MAFFT auto vs retree_two
development tables. The latter is an aggregation test, not a new
comparison of frozen builds. Inapplicable projections, joint failures,
new failures and recoveries are distinct. No reserved data generated.

### Spawned profile worker dispatch

Hypothesis: amortize submission and pickling on short profiles. Use two
isolated copies of native 6cb1dd05, retaining the unmodified one (A).
In B, in profile_expansion._execute_profile_build_tasks, lazily group
the task iterator in order until either four tasks or 16384 total
residues (sum of lengths in task[2]) would be exceeded. Run larger
tasks alone. Submit each list to msa_profile._build_profile_batch,
returning [_build_profile_worker(task) for task in tasks]. Keep
FIRST_COMPLETED, consume all returned (id, profile) tuples, refill
one batch per completion, no serial change. B keeps twice as many
futures as workers. Follow-up C: cap at two tasks / 8192 residues and
one future per worker, restoring A's bound on in-flight task count.

Reproduce with builder_memory.py PROFILE NEW_DIR FIRST SECOND --cores N
and one worker per core. As before, run FIRST SECOND SECOND FIRST with
fresh child processes. N=4 on base-3-phy-raw, 8 on scheduled-4-phy-raw,
16 on base-8-phy-nohp. First arm A except 97709 (B). Each value
is the mean of two measurements; order of columns always A then variant.
Worker and expansion wall seconds, sampled job anonymous GiB. These are
nested timers, not independent or end-to-end estimates.

| Job | Proteomes | Trial | Workers | Expansion | Peak anon |
| --- | ---: | --- | ---: | ---: | ---: |
| 97707 | 3 | B | .887 / .656 | 1.985 / 1.648 | .188 / .187 |
| 97708 | 4 | B | 6.946 / 6.269 | 24.863 / 24.473 | .600 / .588 |
| 97709 | 8 | B | 10.801 / 9.590 | 39.601 / 39.658 | 1.791 / 1.904 |
| 97732 | 8 | C | 11.162 / 12.737 | 43.177 / 43.876 | 1.824 / 1.807 |

All expansion counts, ordered scores and weighted edges matched within
each job. The largest case has 14,475 profiles, 3,293,929 candidates,
372,376 hits and 13,529 profile edges. B saved 11.22% worker wall
there but increased whole expansion wall .14%, CPU 1.24%, sampled
anonymous peak 6.28% and process-tree RSS 5.07%. For C those changes
were +14.11%, +1.62%, -2.74%, -.92% and -.49%, respectively. The first
A run on three proteomes was 2.339 s vs 1.631 s on the repeat, so even
the small-input advantage is uncertain. Do not ship either variant.

Scratch-only SHA256, msa_profile.py B/C:
643eadb68fc7f966e2b234398341f525e2f9c1ffb27e3e032df14c12d9aec47a;
profile_expansion.py B:
73e68e6c2951450f569817ce9807a959e362b2edbe49e3266929074d1c7d7647;
C: d980908fee2a95bc0d1ef28b107747c3714337088c469ab09cd01aebfbbb53b7.

### Eight-proteome combined equivalence

97127 lean-8-phy-raw (beca8f2c) vs 96151 base-8-phy-nohp (376c0a70).
Canonical production high sensitivity plus satellite_v2, MAFFT auto,
FastTree, 32 physical cores, 128 GiB. No tree checkpoint reuse. Reran
compare_profiles.py BASE LEAN --require-raw (21380 identical files,
none reordered), panel_check.validate on both (36024 files each, both
matching the 96151 SHA256 above). Verified the 64 directed comparisons,
130172247 raw scores and candidate IDs, 6918235 significant hits, both
expansion score sets (3293929 and 126670), hit arrays, network edges,
seeds, merges and candidates. 165168 genes, 56918 groups, 340183 pairs.

| Instrumented diagnostic | 376c0a70 | beca8f2c |
| --- | ---: | ---: |
| Wall s | 3036.12 | 1127.00 |
| CPU s | 77759.06 | 29359.60 |
| Sampled process-tree RSS GiB | 9.266 | 2.832 |
| Search s | 1749.92 | 217.33 |
| Search Viterbi worker CPU s | 31219.67 | 3867.21 |
| Search filter worker CPU s | 15307.12 | 2327.81 |
| Expansion s | 250.42 | 51.09 |
| Clustering s | 26.21 | 26.04 |
| Candidate expansion s | 6.90 | 6.00 |
| Phy s | 988.11 | 814.64 |

97127: maximum width 32 vs 8, 349 Viterbi calls vs 64 with identical
counts after batching. Phy now 72.3% of internal wall. Summed durations
across 7121 alignments 21278.67 s (84.5% of combined family times)
and trees 3904.68 s, separately 238.97 s across 200 markers and
42.91 s for species inference. Different host conditions may affect
all stages including the unchanged external inference. Shared host,
one observation each; neither the 2.69 wall ratio nor the sampled
RSS difference is a final performance estimate. Both use the earlier
process monitor; no isolated effect for any individual optimization.

### AVX-512 restart (application 03a733c1)

Hypothesis: remove one maximum per cell by ensuring the horizontal
gap always supplies a local restart. Start I at zero. The narrowed
model has nonpositive gap transitions and insertion emission -1, so
no negative extension can recover to a positive value. Subtract
1 - t_II (1 to 32768) with unsigned saturation. The other argument
to the signed maximum is still a signed open from M. Thus I stays
in [0,32767] by induction, and max(I,D) already includes zero. Outside
the band the joint masked contribution remains zero. No new storage,
no change to the retry on positive saturation or to the wide kernels.

Reproduce as for the packing trials: graph10 environment with
viterbi_proteomes.py ARCHIVE REF CAND NEW_DIR --threads T --count N,
native builds f486dcca and 03a733c1, both width 32. Verify source
SHA256 b518d3e776e18fd483530b85e432848944aaf1813459c9e3f6b9aa7d160d46c6
and 7bfa58fdc813e125e9a7cab3ac88f61c13d6eb921854b0514bb0ccd197ff8868,
all outputs vs scalar and overlapping score hashes vs tile_trials.tsv.
97758 narrow_stress.py REF CAND NEW_DIR: 20473 matched. New regression
checks include a negative prefix and the unsigned cost 32768; nine
tests passed before the change, 610 focused tests after.

Median paired candidate/reference CPU ratios by query in order
008931845, 025152405, Caenorhabditis, Canis; four alternating pairs.
Last column is the ratio of total CPU times over those sixteen pairs.
Do not pool overlapping subsets. See local_restart.tsv for individual
CPU and wall seconds, including reversals.

| Job | T | N | Pairs | Median ratios | Total ratio |
| --- | ---: | ---: | ---: | --- | ---: |
| 97759 | 1 | 240 | 83408 | .9813, .9617, .9677, .9677 | .9694 |
| 97760 | 4 | 480 | 166180 | .9737, .9799, .9626, .9767 | .9711 |
| 97762 | 4 | 960 | 330024 | 1.0268, .9674, .9736, .9477 | .9685 |
| 97771 | 1 | 960 | 330024 | .9645, .9800, .9683, .9707 | .9540 |

Keep for further validation. First direction in 97762 had three of
four CPU regressions; all four faster in the one-core follow-up.
The source of the variation is unresolved. These are kernel timings
only, not an end-to-end speedup or a general CPU claim.

97772 native 03a733c1, four cores, three bacterial proteomes, Phy MAFFT
auto vs frozen base-3-phy-raw. compare_profiles.py --require-raw:
all 1458013 candidate scores, 20495 hits, expansion and 620 selected
files identical, panel_check matched all 1424 scientific files. Wall
93.17 s, CPU 286.56 s, search 8.80 s, expansion 2.34 s, Phy 80.94 s,
sampled RSS .605 GiB.

### Timing settings audit before freeze

A consistent invocation across replicates could still hide a wrong
effective setting. panel_run.check_timing_settings checks OrthoHMM
metrics before accepting a timing and again during panel_design
readback. Pin the 8 x 4 search allocation, canonical built-in search,
filter limits, substitution matrix, profile, clustering and tie settings.
For Phy also require internal species inference (no supplied tree),
satellite_v2, overlap and pair rules, matching tree-stage provenance
and the manifested external tool paths. This checks reported settings,
not CPU instruction dispatch. OrthoFinder continues to use the independent
3.1.5 stage audit.

Read back the manifests and metrics for 96392 (older FAMSA diagnostic,
not a policy choice) and 97126. Also tested settings against base-4/8/12
Phy, base-4 Seq, lean-8 Phy and the scheduled, combined and wide16
four-proteome Phy profiles, substituting tool lists from their metrics
for these instrumented checks only. No diagnostic is timing eligible.
131 tests on 03a733c1 and 37 in the e55ea301 replay environment passed.
These include deliberate worker, mode, ordering, cap, tree source and
missing tool discrepancies.

97773 portable CPU kernels, clean 03a733c1 checkout: 1905 unit tests
passed, 3 skipped, 21 integration tests passed. Coverage 5966/6476
lines (92.12%). Local CI reproduction, not a GitHub Actions result.

### Functional-pair coverage and QfO conversion check

Use the same e55ea301 environment as replay_qfo.py, 1 physical core,
8 GiB. 97800 qfo_coverage.py ARCHIVE qcov-97800.json --archived-seq;
97802 repeated as qcov-97802.json adding the independent native Phy
conversion check. Both reports SHA256
f702899ad03388313d6eaaedfa2f3e3bb72fefe3b1a9ae1e8de4c2963b9a54f7.
Verify frozen conversion records and native assessments, and reproduce
the complete accession stream digest from all 5959560 Phy pairs. Trace
each scored relation in both submitted tables; reject any missing from
its own submission. Recompute overlap and differing-score counts by
independent SQLite join. No score reruns or benchmark changes.

Archived corrected QfO cells: left p1_c0_r0 (9032719 group-derived
pairs), right p1_c1_r1 (5959560 reconciled pairs). These differ in
both candidate expansion and reconciliation, not alignment alone.
"Only" counts scored pairs absent from the other submission; "unscored"
counts pairs submitted by both but scored only on the indicated side.

| Metric | Both scored | Left only | Right only | Right unscored (left scored) | Left unscored (right scored) |
| --- | ---: | ---: | ---: | ---: | ---: |
| GO | 74994 | 70625 | 9217 | 0 | 0 |
| EC | 110604 | 75060 | 6856 | 0 | 0 |
| FAS | 575 | 17921 | 33515 | 19662 | 141267 |

Zero differences in serialized scores among shared assessed pairs
for each metric. GO/EC differences in rounded means here reflect
different assessed pairs. FAS compares two unseeded realized samples,
not full predicted sets. Low sample overlap need not imply different
predictions. Do not infer equivalence, independence or a causal effect.

97803 queued after both 97594 and 97665 succeed. Use qfo_coverage.py
ARCHIVE qcov-97803.json --replay qret-97593 qsret-97594. Left will be
the alternative alignment replay; right remains the historical Phy
control. Supporting evidence only. 135 campaign tests on 03a733c1 and
41 replay-environment tests passed.

### Filter crossover design

Initial pair trials of three exact filtering proposals showed substantial
host variability and conflicting directions. Screen all three against
native 03a733c1 across 12 development proteomes rather than selecting
the best single comparison. These are process CPU microbenchmarks, not
end-to-end estimates or accuracy evaluations.

filter_crossover.py ARCHIVE NEW_DIR REF MASK FIRST LANE with native
restart17. Compile like prefilter_trial.py. REF kmer_prefilter.c SHA256
20d97c3fee40e240e20d8e7f0c77305d1b26aeb3c50f3624a54d8da25fe510a0.
All edits relative to REF, independent, unchanged data buffers and
scalar fallbacks. Scratch variants:

- MASK 23b96ce7dfbacad451804ffa5af22bd63a3163c256bf4a7754216991f907ae65:
  compare 32 int16 counts to max(cutoff, 0) in one AVX-512 instruction,
  masking short tails. Extract set bits in order with ctz; keep tie rule.
- FIRST 8fca86ebe81cbb0fcd947b98f45b03578680a58b3a72b46308625ddd3ab17b44:
  on entry to scan_scores add incoming to value byte 0 with signed
  saturation. Remove final high-half value merge and incoming update.
- LANE 15225c7c1f30b4194214e5c79e55a49d44279c0d7b6ecd882ac397892db566f3:
  instead update best with max(best, maskz_adds_epi8(0xffff, value,
  incoming)) after the four local shifts, before odd-lane merge.
  Omit the same final steps as FIRST.

Use targets at offsets +5 then -5 in filename order. Run first one
thread forward then four reverse, 8 blocks of 96 interleaved queries
per input. Use a balanced four-treatment order, each arm twice in every
position within input. If any candidate shows lower total CPU and
median within-proteome ratio below .98 on both, repeat in complementary
directions before considering adoption. Otherwise reject. Require all
ordered candidate IDs and offsets to match. No overlapping job in this
experiment series. Host is shared; separate 97128 is not eligible timing.

### Initial filter comparisons

Apply each patch independently to 03a733c1, for example
`patch --quiet -o MASK "$REF" filter_mask.patch`. Reconstructed all
three and verified the hashes above. extension_stress.py C_FILE DEST,
with and without --packed: FIRST 97815/16, LANE 97817/18, all 50000
scalar comparisons per run passed, 11374 and 15586 saturations,
respectively. No changes to extension scoring in MASK.

prefilter_trial.py ARCHIVE REF VARIANT NEW_DIR --threads T --count N,
--reverse for R, 4 alternating pairs, index prepared outside timing.
Matched ordered IDs and offsets for every call. Candidate/reference
median paired CPU ratios. Overlapping samples. N capped by proteome size.

| Job | Trial | N | T | Order | Bacteria | OrthoBench |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| 97810 | MASK | 960 | 1 | F | 1.0395 | .9644 |
| 97811 | MASK | 1920 | 4 | R | 1.0842 | .9537 |
| 97812 | MASK | 1920 | 4 | F | .9853 | .8393 |
| 97820 | FIRST | 1920 | 4 | F | .9334 | .9688 |
| 97822 | LANE | 1920 | 4 | F | .9896 | .8748 |
| 97823 | LANE | 1920 | 4 | R | 1.0641 | 1.0467 |
| 97824 | FIRST | 1920 | 4 | R | .8151 | .9414 |
| 97827 | MASK | 3840 | 4 | R | .9431 | 1.0505 |
| 97828 | MASK | 3840 | 4 | F | .9108 | .9634 |

97811 OrthoBench ratios ranged from .882 to 1.265. Treat these as
screening only. 97829/97830 are the planned balanced crossover runs.
In each, compute the CPU ratio within each proteome by summing its
eight block times for each arm, then take the median of those twelve
ratios. Also report the ratio of CPU sums over all 96 blocks.

### Crossover outcome and carry validation

97829/97830 then complementary 97849/97850. See filter_crossover.tsv
for per-direction sums. Read back all four reports against input and
source hashes, schedule, settings and per-block CPU times. Reproduced
the ratios below from the exported table. 9216 queries per job. Identical
candidate and offset hashes across thread counts on all 96 blocks for
each direction (910058 candidates forward, 911300 reverse). All four
arms in each block matched elementwise.

| Job | Threads | Direction | MASK | FIRST | LANE |
| --- | ---: | --- | --- | --- | --- |
| 97829 | 1 | F | .9866 / .9871 | .9253 / .9233 | .9386 / .9497 |
| 97830 | 4 | R | .9465 / .9559 | .9359 / .9450 | .9522 / .9563 |
| 97849 | 4 | F | 1.0099 / 1.0064 | .9863 / .9696 | .9832 / .9870 |
| 97850 | 1 | R | .9757 / .9963 | .9684 / .9752 | .9671 / .9804 |

Cells: ratio of CPU totals / median of twelve within-direction CPU
ratios. MASK missed the initial gate. Both carries advanced; only FIRST
met the same criterion in both complementary comparisons. FIRST reduced
CPU in 10, 12, 7 and 9 of 12 directions respectively. It is not a
universal gain. Retain FIRST for whole-CLI verification, not MASK or
LANE. These alternatives share subsets; do not combine or use the
individual blocks for significance tests.

025fe44a adds a comment to FIRST, no buffer changes. A nonnegative
carry affects only suffixes starting at byte zero. Seeding it there
reproduces the scalar first step before the remaining scan. A saturating
result still reaches the accumulated maximum and triggers the original
full-width retry. Recompile filter_carry_check.c separately against
03a733c1 and 025fe44a csrc with GCC -I DIR -O2 -fopenmp -march=native
-fsanitize=address,undefined -fno-sanitize-recover=all. 97852/97853,
one core each. All 8323072 initial states (carry 0..126, all signed
first and second bytes with fixed resets and sublane probes) matched
through the first saturation, with 3218815 requiring retry on each.
No sanitizer findings. This checks retry detection; the full-width
result itself is checked by extension_stress.py and the application
tests. New boundary cases passed on both versions; 296 focused passes
on the candidate.

### Distinguish the two historical QfO order experiments

The September candidate-only experiment (candidate_hit_order_policy.py,
qfo_order_replay_readback_22328.json, qfo_canonical_comparison_20260927)
lexsorts gene pairs for candidate expansion. Only two groups replaced.
Its unchanged VGNC and SwissTrees F1 values do NOT establish invariance to
the current CLI canonical collection option.

October run_canonical_downstream.py sorts complete query/target filename
blocks before graph construction, retaining within-block order as in
_collect_search_hit_arrays. See canonical_qfo_stage_membership_contrast_20261014
and canonical_qfo_native_contrast_frozen_20261014: the first retained
partition already differs. This is a downstream replay, not a fresh
search. Do not attribute all differences to a particular mechanism.

97857 failed at import; 97859 in e55ea301 replay environment, adding
speed_campaign to sys.path, one core. In benchmarks/results use
canonical_qfo_scoring_recovery_r1_v1_20261014 and
canonical_downstream_r1_v1_20261014/QfO/canonical/native/orthohmm_phylogeny.
Pin results.json a0868cd292420b8b9ac1b0daf29151c8f67bd767d6a4e541f48e19bcf35890b2,
scoring_preflight.json 6b5cc2868e69c43e0d44854e08cc6099b415e3ddb851a7c441b0fa7eb65d9150,
provenance_manifest.json bdc912ebb214d5280d7df85c9dc40d0ebb95511a273f294b8393e1eb9f7a6d48.
Matched saved native summary to provenance, written, submitted and
retained counts all 5953050. Check stage.filtered_pairs and use
qfo_coverage.verify_conversion with the native pair file and preflight
plus its stage. replay_qfo.audit_scores with qfo_scoring, stage
participant, submitted count and results.scores verified all endpoints.

| October | Precision | Recall | F1 | F1 points vs 97559 |
| --- | ---: | ---: | ---: | ---: |
| VGNC | .999340 | .822052 | .902068 | +.0378 |
| SwissTrees | .954648 | .736255 | .831348 | -.2166 |
| TreeFam-A | .959331 | .453406 | .615778 | +.0914 |

GO .49023637 (84021), EC .96538176 (118067), FAS .76372471
(176307 sampled). SwissTrees recall -.3086 points, precision -.0529.
The 16-core historical run reused 20528 tree checkpoints. Accuracy
context only, no timing. The scheduled historical-candidate alignment
screen is not a substitute for comparing policies on matched canonical
candidates before a default change. Neither order experiment is
evidence of a score change caused by the CPU optimizations.

### CLI readback of application 025fe44a

Native 97851 parity-97851 was built immediately before commit, 97855
seq18-97855 from a clean 025fe44a checkout. files_in inventories match
except for the unused CUDA binary (CUDA disabled); identical Python
and CPU kernels, kmer_prefilter.so SHA256
76a98faa69220dcbaea1c1ecdc8a85c8a6631b25c2a40becb4846359dc0538dd.
Both use canonical high sensitivity, four threads per search worker.
compare_profiles.py --require-raw vs 32-core 376c0a70 controls and
panel_check.validate. No differing or reordered scientific outputs.

- 97851 four-core bacterial Phy vs base-3-phy-raw: 9 comparisons,
  1458013 scored candidates, 20495 hits, both expansion passes, 620
  selected files and 1424-file inventory equal. Wall 99.35 s, CPU
  286.86 s, search 9.79 s, expansion 2.47 s, Phy 85.88 s, sampled
  peak process RSS .598 GiB.
- 97855 eight-core Seq vs base-4-seq-raw: 16 comparisons, 29041192
  scored candidates, 1315469 hits, both expansion passes and all
  eight files equal. Wall 221.73 s, CPU 1501.93 s, search 177.53 s,
  expansion 31.74 s, sampled peak process RSS .779 GiB.

Correctness diagnostics at different core counts, not timing replicates.
97854 clean portable CPU CI: 1919 unit tests, 3 skips, 21 integration
passes, 5966/6476 lines (92.12%). 138 campaign tests passed on the clean
native build. Historical GitHub research run 50800630003 for b6807dde
failed fetching the Microsoft Ubuntu repository (HTTP 403) before tests;
retry of only the failed job passed, attempt 2. Not CI for 025fe44a.

### Twelve-proteome combined equivalence

97128 lean-12-phy-raw (beca8f2c) vs 96152 base-12-phy-nohp (376c0a70).
Canonical high sensitivity, satellite_v2 and inferred phylogeny,
MAFFT auto and FastTree, 32 physical cores / 128 GiB, no checkpoint
reuse. Shared Threadripper. compare_profiles.py BASE LEAN --require-raw:
144 comparisons; all 298209630 raw candidate scores and IDs, 18486508
accepted hits, both expansion batches (5014697 and 206929), graph edges,
family seeds, candidates and merges matched. 26060 identical selected
files, none reordered. panel_check.validate: 43824 scientific files
per arm, same SHA256 as 96152 above. Also checked 200 marker inputs and
alignments, species alignment and trees, all 8681 raw, rooted and
reconciled trees byte for byte. 251378 genes, 59770 groups and
966439 pairs.

| Instrumented diagnostic | 376c0a70 | beca8f2c |
| --- | ---: | ---: |
| Wall s | 5211.70 | 2241.57 |
| CPU s | 143669.65 | 59548.59 |
| Sampled process-tree RSS GiB | 11.963 | 4.044 |
| Search s | 3221.10 | 569.02 |
| Search Viterbi worker CPU s | 62075.23 | 9830.16 |
| Search filter worker CPU s | 31547.36 | 6377.20 |
| Expansion s | 332.58 | 102.41 |
| Clustering s | 60.23 | 59.44 |
| Candidate expansion s | 18.28 | 15.12 |
| Phy s | 1553.15 | 1472.78 |

97128: maximum scoring width 32 vs 8, 812 vs 144 Viterbi calls.
Phy now 65.7% of internal wall. Alignment summed over families
37555.86 s (83.1% of combined alignment and gene-tree durations);
tree inference 7616.09 s. Separately 383.46 s across marker alignments,
103.40 s for species inference. Concurrent durations are not additive
wall times. The 2.33 wall ratio is a single development observation
on different host loads, not a final performance estimate. Both arms
used the earlier memory sampler. Not a test of changes after beca8f2c
or a comparison with OrthoFinder.

### Canonical QfO reconstruction before fresh large-scale diagnostic

97864 canonical_qfo.py ARCHIVE order19-97864; one core, 48 GiB limit,
clean native 025fe44a first-clean18, research Python with the application
imported before the historical helpers. Frozen October results.json
4094edabe97de658603a9346178f0952a67957346fb73ecd4de6bc463b5fbe48
records the original Darwin path-length failure after native inference.
See 97859 for the separate, completed scorer recovery. No scores taken
from the failed attempt. Use that report for the pinned upstream records.

Checked the corrected panel's 78 source files, FASTA ownership across
984137 genes, and both checkpoint manifests and arrays. Traversed
all 6084 distinct contiguous blocks from the original matrix in
query/target filename order. The October canonical matrix preserved
90687327 accepted hits including exact row order and float bits within
each block. From its refined seed partition and hit arrays, regenerated
satellite_v2 with 391680 seeds and 40291 merges. Parameters, counts
(including 40903686 directed relations), 351389 candidates, copied
partition, seed sidecar and constraints matched the October files.
This tests order transformation and expansion, not fresh HMM search,
graph construction, alignment, inference or scoring.

97898 canonical_qfo.py ARCHIVE qsrc19-97898 --stage-only validated the
78 links against both manifests, excluding staging_manifest.json.
97900 queued afterany:97705, 32 physical cores / 128 GiB, 20 h limit,
first-clean18, four threads per search worker, same CPU-only environment
as 97596: profile_cli.py ARCHIVE qa19-97900 78 phy --prepared-input
qsrc19-97898 --screen-policy exact. No checkpoint input. Compare the
new hit arrays, seed and candidate artifacts, submissions and markers
before attributing any discrepancies to a policy. A matching file
count alone is insufficient. Independent of the historical-order
97593 MAFFT treatment screen. Not a timing panel observation.
145 campaign tests passed, including six canonical order/expansion
tests and the staged-input tampering and duplicate-gene test.

### Isolated-target Viterbi: more columns per scan

97909 viterbi_breakdown.py ARCHIVE SOURCE DEST --count 480 on
025fe44a. One core, BLOSUM62, band 64; measured CPU seconds for
singletons and tails vs total instrumented scoring: .150/.605,
.096/.513, .377/1.145 and .409/1.468, in the same four directions
as local_restart.tsv. Totals include probe overhead. In the larger
97128, parsing/encoding, indexing and profile generation together used
about 138 CPU s vs 9830 scoring and 6377 filtering. Prioritize scoring
over more cross-worker caching.

viterbi_proteomes.py ARCHIVE REF CAND DEST --count N --threads T.
Four alternating pairs per direction. See column_scan.tsv; reread
compiled binary and source digests, matched all scalar scores,
verified coincident hashes against local_restart.tsv. Query order:
008931845, 025152405, Caenorhabditis, Canis. Median paired CPU ratios
by direction, plus total candidate CPU / total reference CPU over
all 16 comparisons within job. Shared host. Overlapping samples:
do not pool jobs or generalize the kernel ratios to CLI runtime.

| Job | Variant | T | N | Pairs | Direction ratios | Total |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| 97915 | lift | 1 | 240 | 83408 | .9663 .9733 .9475 .9627 | .9476 |
| 97925 | shift | 1 | 240 | 83408 | .9169 .9387 .9011 .9108 | .9129 |
| 97928 | perm | 4 | 480 | 166180 | .9189 .9448 .8976 .8846 | .8974 |
| 97930 | perm | 1 | 480 | 166180 | .9299 .8973 .9047 .9119 | .9098 |
| 97933 | plan | 4 | 480 | 166180 | .9199 .9343 .8537 .8838 | .8787 |
| 97942 | aligned | 4 | 960 | 330024 | .9329 .9326 .8907 .9099 | .9113 |
| 97945 | aa190722 | 4 | 480 | 166180 | .9134 .9314 .8623 .8975 | .9004 |
| 97947 | planner only | 1 | 320 | 111673 | .9821 .9887 .9673 .9795 | .9788 |
| 97948 | planner only | 4 | 480 | 166180 | .9281 .9884 .9530 .9797 | .9645 |

97915-33 vs 025fe44a. Lift (1a5fad88) keeps 16 columns, adds lane
times extension cost before the prefix maximum and subtracts it
afterwards; reduces repeated adds but smaller gains. Shift (6b74ea1f)
uses 32 signed int16 scores with a single permute and four alignr
shifts. Perm (21392b73) uses five masked permutes, avoiding the
immediate-shift macro. Plan (a8a7a585) adds 6 * ceil((2*bw+1)/32)
rather than 5 * ceil((2*bw+1)/16) as the cost of a singleton in the
planner, accounting for the extra scan depth. No scientific band
changes. Do not use these experimental builds in production.

97935 ASan/UBSan faulted on the temporary penalty table in perm
(GCC 13.3.0, vmovdqa64 from stack). Align the table to 64 bytes
explicitly. 97936 then exposed signed overflow at center + INT_MAX
in the existing scalar reference. New regression before fix:
46/78 scores differed at this width vs full band. 224ebf70 checks
the remaining length before adding in affected CPU and CUDA loops;
429 tests passed; CUDA compiled but not run. Ordinary widths such as
64 on these proteins were not affected.

97942/45 vs 224ebf70. Aligned = aa190722 with old 16-column
planner costs (source 95fdaed897423c248afd8144f1c05de56bd6fc5fe14eb38e907d17fa451483ec).
97947/48 compare aa190722 directly with aligned; keep the new costs.
In aa190722 only compatible nonpositive gap models and lengths up
to 32767 use the new path. Combine gap return with opening. No
negative gap can beat restarting at zero. Clamp running contributions
by unsigned saturating subtraction; costs above 32767 cannot be paid
by a representable score. Positive saturation can only arise on a
match; recompute that whole pair in scalar int32 using existing space.
No extra dynamic allocations.

narrow_stress.py matches all 20473 scores on 97929 perm, 97943
aligned and 97946 aa190722. Compile column_scan_check.c against the
specified source as in its header (also -no-pie, -fno-omit-frame-pointer).
97940 aligned and 97949 aa190722: 3780 matching cases each including
129 saturation cases under both sanitizers. 327 new or extended
insertion and saturation cases on 224ebf70 and all 992 focused tests
on the updated checkout (unit test_native_viterbi_banding.py,
test_native_prefilter.py, test_native_pair_align.py, test_search*.py).

97955-58 sample_search.py ARCHIVE DEST --count 960 on 48-51,
4 threads, BLOSUM62, k4, cap 100. A=224ebf70 ref20, B=candidate20
built before commit. A B B A. audit_sample_search.py checked 12
directed comparisons at offset +5, 1137677 raw and normalized scores,
E-values and candidate identities and 63974 hits; identical. Native
width 32, Viterbi CPU 32.20, 27.62, 28.77, 34.63 s, adjacent B/A
.858 and .831. Filtering CPU 18.91, 18.19, 19.16, 20.32 s; host load
varied. No stage timing here includes alignment.

97953 cb20-97953 bacterial Phy (candidate20, 4 physical cores)
vs base-3-phy-raw: compare_profiles.py --require-raw, 1458013
candidates, 20495 hits, both expansions, 620 selected files.
panel_check.validate reproduced all 1424 files. Wall 78.33 s, CPU
257.04 s, sampled RSS .598 GiB, search 9.57 s, expansion 2.35 s,
Phy 64.93 s. Do not attribute differences in external inference to
Viterbi. Clean aa190722 native-aa190722 rebuild matches candidate20
hmm_viterbi.so SHA256 f2551ba662b81ef3674b0c7cc735ee9e87451873df8e51e25f4d2b96fe63f810.

### QfO species tree sensitivity: fixed gene trees, before reconciliation constraints

97959 and 97960 on the same e55ea301 as the historical-candidate
screen; marker_topology.py CONTROL TRIAL reproduces the inventory
and comparisons. CONTROL = ARCHIVE/benchmarks/results/
qfo_corrected_factorial_v1/cells/p1_c1_r1/orthohmm_phylogeny,
TRIAL = qret-97593/orthohmm_phylogeny. Read completed species-tree
products during gene-family processing. Require the same 78 taxa, 26
selected marker inputs and order, one placement family, 39 minimum
core taxa, matching ungapped supermatrix residues, verified tree
and matrix hashes. Twenty-five marker alignments differ; supermatrix
width changes from 40035 to 41321. Rooted clades lost/added: 33/33.

Count each nontrivial bipartition once using its smaller side (break
equal sizes by sorted leaf labels). Compare named rooted species trees
to the original FastTree splits after mapping raw species tokens by
sorted taxon names. Of 75 unrooted internal splits per tree, 42 shared,
33 distinct on each side: the difference cannot be explained by
re-rooting. Shared-split median FastTree support 1.0 on both sides
(34 vs 36 at least .95); unique-split medians .768 and .754
(8 vs 11 at least .95). No reference species topology scored here;
support is not a measure of orthology accuracy.

97962: marker_effect.py ARCHIVE qret-97593 mark20-97962. Use the
completed trial species tree, not any trial gene trees. Require raw
gene trees and per-family control reconstructions against their stored
hashes, including the full annotated reconciliation. For every
archived reconciled family, repeat minimum-duplication-loss rooting
and reconciliation with each species tree. Count changed files,
root groups, pair sets and confidence assignments. Do not equate
file changes with topology changes. Diagnostic before satellite
membership constraints; not final reported pairs, new accuracy
scores or eligible runtime. Keep 97593 plus scheduled scoring and
audit independent. No default policy change based on this contrast.

### Repeat scoring check on QfO and frozen OrthoBench CLI

97979-82 sample_search.py ARCHIVE DEST --qfo --count 240,
audit_sample_search.py ARCHIVE --qfo DEST1 DEST2 DEST3 DEST4.
Use all 78 corrected proteomes (984137 proteins); for each file in
sorted order, evenly sample 240 queries, take the entire file five
positions ahead cyclically as target. A=ref20 (224ebf70),
B=native-aa190722. BLOSUM62 k4 band64 cap100, four physical cores
16 GiB. ABBA, cores 54-57 except last A on 49-52. All 1701908
candidate records (including raw scores) and 13492 hits identical.
Native width 32, Viterbi CPU 43.667, 36.452, 39.599, 44.294 s,
adjacent B/A .835 and .894. Prefilter CPU 19.30, 17.84, 21.38,
19.38 s. This is a sampled component check across taxa, not
all-vs-all inference, an accuracy evaluation or a timing panel.

97967 profile_cli.py ARCHIVE seq20-97967 4 seq --cores 8
(32 GiB, native-aa190722). compare_profiles.py base-4-seq-raw
seq20-97967 --require-raw: vs frozen 376c0a70 at 32 cores,
16 directed blocks, 29041192 ordered candidate scores, 1315469
significant hits, both expansions and all eight output files match.
panel_check.validate also matches seq18-97855 (025fe44a), all
35242 groups, digest
81a60afffc93129a3ae0466a22ac844ccbc4398c6ca3f79afa5e8d41eca5570c.
Single shared-host 8-core diagnostics 97855 vs 97967: wall
221.734 -> 213.655 s, CPU 1501.93 -> 1408.77 s, sampled RSS
.779 -> .802 GiB, search 177.53 -> 165.52 s, profile expansion
31.74 -> 34.65 s. Viterbi CPU 834.01 -> 707.85 s over 80
width-32 calls. Not matched-resource final measurements.

Reject local CI attempt 97966 (incorrect PATH omitted FAMSA and
MCL, eight integration skips). Clean portable build from aa190722,
corrected PATH 97977: 2159 unit passed, three skipped, 21/21
integration passed. Combined 5967/6476 = 92.14% vs 5966/6476
for 025fe44a. One extra covered statement, no denominator change.

### Changing the species tree alone

97962 COMPLETED. mark20-97962/contrast.json SHA256
e8a01b48ee77d2da5ec8d6ad389870a4851fe8dedfba4cc454ec14d3cbe5dcb7.
Control tree inventory matches 97661. All 24264 historical raw gene
trees reproduced the control rooted and annotated hashes. Replacing
only the inferred species tree changed 2525 rooted files, 23574
annotated files and zero root-group assignments. These counts measure
different things: tree serialization can change without altering calls.

Before membership constraints, pair sets changed for 1068 families.
5860444 control pairs, 70388 removed, 72220 added, 5862276 trial
pairs. Of 5790056 shared pairs, 353629 (6.11%) changed confidence,
across 4565 families. The count does not indicate whether confidence
improved. These are not final submitted pairs, nor a scored comparison.
The contrast motivates the marker protection protocol, fixed before
97593 completed, with roughly 1% of summed alignment time attributable
to markers in the separate 12-proteome 97128 diagnostic. The cost
fraction is not a forecast of wall time on QfO.

### Preserve species marker alignment: conditional gene-tree replay

Use e55ea301 (as for 96928), MAFFT 7.525, FastTree 2.2.0. Run
protected_markers.py ARCHIVE orthobench retree-96928
spol-97110/manifest.json proto21-98019 (98019, four physical cores,
24 GiB), then append --readback on one core (98041). Always audit
the retree_two donor, including every alignment command, candidate,
alignment, checkpoint and tree inventory. Copy only the raw unrooted
gene trees and corresponding checkpoint JSON into a new directory.
The original production command metadata alone would not describe the
research override; see donor_audit and diagnostic in replay.json.

Generate markers from FASTAs using MAFFT auto, infer the species
tree and reroot and reconcile all donor trees. Apply all membership
constraints. Require direct reuse for every raw gene tree and no
remapping; verify every new tree triplet and the checkpoint binding
to the freshly inferred species tree. Compare marker inputs,
alignments, matrix, raw and rooted species trees with all-auto.
This is a controlled comparison at fixed candidates, NOT a timing
or a fresh all-stage CLI result.

98019: 403 marker and species files (200 markers) matched all-auto,
inventory 47b008de1055a1693f6b662ceda0c1eaf0bbcc55ea49fc2ae80c2c196d9aead2.
8681 gene tree triplets matched all-retree_two, inventory
14a2dfbfdfac1bda3ebcb24ce095230fb0f8e85481ab229495b7b8719d7aef4a.
Of 8440 constraints, 2620 detached. All 974817 final pairs and their
confidence, and the entire clustered partition, matched 96928 exactly.
Vs all-auto, 923287 pairs in common, 43152 lost, 51530 added and
46992 changed confidence. Weighted OrthoBench F1 74.1061 -> 74.2849,
precision 81.7705 -> 82.3515, recall 67.7553 -> 67.6577, exact
recoveries 15 -> 14. Both scorers agree within official rounding.
The same sensitivity caveat as 96928 applies. Not independent
evidence of better accuracy. Replay SHA256
e63bf8c53f4a273fcf6d2a51a618244e2887c3fe73df59d1d7a68a4ab25c5dee.

Queued for historical corrected QfO after the 97593 donor audit 97665
and OrthoBench readback: 98048 same commands with qfo qret-97593
spol-97110/manifest.json protq21-98048; four cores, 96 GiB, then
98049 --readback on one core. 98050 after 98049 and 97594: eight
cores, 128 GiB, replay_qfo.py ARCHIVE pqscore21-98050 --score
protq21-98048. 98051 after scoring: qfo_coverage.py ARCHIVE
pqcov21-98051.json --replay protq21-98048 pqscore21-98050. Same
offline environment, mapping and native assessment checks. Not
the canonical QfO treatment or a substitute for it.

### Protected-marker development simulations

Use the original beca8f2c slim-builder with its 38-file package
inventory checked against each development donor manifest. No cached
inference input. Four physical cores and 16 GiB. protected_cli.py
switches the MAFFT command by pipeline role only; require residue
preservation and log actual commands, not just base CLI settings.
screen_protected.py validates the previous controls with audit_policies
and requires identical upstream graph and candidate files, identical
marker inputs, alignments, matrix and species trees to auto, and
identical gene inputs, alignments and raw gene trees to retree_two.
Recompute the pair scores and scientific file inventory, including on
--read (one core). Preserve missing-marker failures.

- 98038: screen_protected.py ARCHIVE sim-96582 slim-builder spm21-98038
  spol-97105 spol-97110 --indices 57 0. Documented no-connected-marker
  case and successful case both reproduced. 98040 --read passed.
- 98039: same, spm21-98039, --indices 1 through 69 excluding 57
  (enumerated). 98043 --read after completion.
- 98042: screen_protected.py ARCHIVE sim-96646 slim-builder spm21-98042
  spol-97104 spol-97111 --terminal-indels. 98044 --read. Separate
  sensitivity check; do not pool with ordinary development cases.

158 campaign tests and 56 focused replay tests passed. No reserved
confirmation inputs used.

98041 passed independent readback, including the donor audit, updated
triplets, marker files, final pair and confidence tables, partition
and both OrthoBench scores.

### Canonical QfO: distinguish recorded markers from retained files

Before reading 97900, test audit_canonical_qfo.py ARCHIVE
qread21-JOB.json on the October control (first-clean18, one physical
core, 24 GiB). Reject 98066: an inventory based on directory contents
alone found 51 marker inputs and 51 alignments, not the 25 recorded
in the canonical species checkpoint. Preserve all original files.

98068: all 26 extra inputs and their 26 alignments matched the
historical p1_c1_r1 marker inventory byte for byte. Historical
inventory SHA256 (including species products)
9fee55de413663446a452be8d0adc652b513d8dd351b2cdf0688e2743fa0fb07.
Require disjoint IDs, exactly the union of the two marker sets and
no unidentified extra or missing files. Independently reconstructed
the canonical 39292-column matrix byte for byte from the 25 selected
alignments in checkpoint order, mapping gene tokens from the candidate
partition to species, including gaps for missing taxa. Verified the
25 input and alignment pairs, matrix and trees as a 53-file read-only
projection, plus the original provenance and checkpoint. This archival
exception does not apply to fresh inference.

98068 output SHA256
b1e8d23132f002aca11cecb87c0820581030e4f60252d0b89310142635ea57ed:
90687327 accepted hits and all five checkpoint files validated,
391680 seeds, 351389 candidates, 40291 merges, 5953050 reported pairs
and canonical final partition
35b2222cb228cd9b4fc0df2e70523a3814b197ced6c091235899e316b2c39712.
Historical checkpoint reuse: 20528. The October scorer launch failure
remains excluded; this is a native inference and file check only.

98070 scheduled after 97900. Same audit with --run qa19-97900,
strict full fresh tree and marker inventory, 32-core CLI control,
trace and expansion checks. Inspect changed fields and pair comparison;
a successful readback is not itself an equality claim. Compare only
retained upstream products: the October run does not provide raw
Viterbi traces or the complete original graph. Smoke tested fresh()
with cores=4 on apol-97356: 1458013 candidates, 20495 hits, 401
alignments, 4653 groups, 1630 pairs. 162 campaign and 67 focused
tests passed including score changes, missing inventory, marker
ordering and incomplete taxon occupancy.

### Historical QfO all-retree_two inference completed

97593 completed in 46:43 Slurm; stage_wall 2783.50 s on retained
candidates. 24264 reconciliations and 26 markers, no reuse, 24290
alignment commands, 40169 constraints including 11335 detached, all
984137 genes retained, 5989800 pairs. Not an end-to-end timing.
97594 scoring, 97665 transfer audit and 97595 YGOB started. No
accuracy decision from counts alone.

### Transfer provenance and protected-marker full runs

97665 independently audited 97593 (3:35). All 351739 candidate
families, 78 taxa, 24290 alignments, no fallback. Changed 23652 of
24264 gene and 25 of 26 marker alignments, changed species topology.
5492171 shared, 467389 lost, 497629 added pairs; confidence changed
for 764622 shared pairs. Assignment changes are not accuracy scores.
97594 scoring and 98048 protected-marker diagnostic still in progress.

Exclude YGOB 97595. Readback 97666 rejected source/input provenance.
The input manifest matched preflight; importing the legacy YGOB
assembler first put the research checkout ahead of the selected build
(phylogeny_pipeline.py SHA256 dadb747b536dce2a0d706b3f9b52d32bdfb60090ed4d99fbe372e40c4d7701ea
instead of align-e55ea301 dce2745f5480f252904e74642a7f9823a2c97d6871f58ddfbc5687e5f0d3893e).
Reproduced for Three Kingdoms before 97705 started. Load the selected
application before either legacy import. Verified in clean interpreters;
subprocess regression coverage includes QfO. Fresh 32-core, 128 GiB
YGOB 98089 after 97597, audit 98090, Three Kingdoms 97705 waits for
98089 as well. No reuse from 97595.

Research wrapper profile_protected.py retains MAFFT auto for species
markers only and records a distinct trial identity. 98074 on tiles7,
4 cores, 16 GiB, protected22-98074 3 phy --cores 4, audited against
apol-97356 (auto) and apol-97359 (retree_two) with audit_protected.py.
Identical upstream results including 1458013 candidates, 20495 hits,
graph and both expansions. 401 fresh commands; all 200 marker alignments,
matrix and rooted species tree identical to auto. 198/201 gene alignments
changed from auto; all gene inputs, alignments and raw trees identical to
retree_two. All 1626 pairs and confidences matched retree_two. Versus
auto: 1509 shared, 121 lost, 117 added, 6 changed confidence, 4653 to
4654 groups. Single diagnostic under varying load: auto/protected/retree
internal wall 84.993/65.611/83.462 s, phylogeny 71.030/52.667/71.254 s,
sampled RSS 0.298/0.303/0.299 GiB. No runtime conclusion.

98076/98077 and audit 98078: nested 4 OrthoBench development comparison
on native-aa190722 with 8 cores, 32 GiB. Not part of the timing panel.
166 campaign and 71 focused tests passed.

### Pair table write cost (application c324393f)

Hypothesis: the 7.31 s / 6.78 CPU s writer in 97128 constructs
a global set of pairs plus a separate confidence dictionary. Sort
references to the existing triples, verify both lists stay parallel,
and retain the final confidence on duplicates. No change to inference.

98087 scratch prototype on output_trial.py grouped by first gene
(already sorted; optimistic): 6.52 vs 2.33 s medians. Did not use it
as the adoption test. 98097, final change, one fixed physical core,
8 GiB, three alternating paired processes, command:
output_trial.py replay-famsa-96291/orthohmm_phylogeny native-aa190722
native-w23 ww23-98097 --family-order. Reconstructed pair-bearing rows
in source family order via root HOGs, including families without pairs.
No node rendering or root-group data in mock outcomes. SHA256 matched
the two original 955800-row tables in all six trials.

| Writer | Wall s | Process peak KiB |
| --- | --- | --- |
| aa190722 | 4.359, 4.272, 4.030 | 399708, 399704, 399704 |
| c324393f | 2.316, 2.062, 2.296 | 263780, 266676, 266680 |

Ratio of median writer times 1.86. Peak includes input preparation,
not total application workload. 98098 fresh 4-core phylogeny vs
base-3-phy-raw (32 cores): compare_profiles.py --require-raw passed,
9 comparisons, 1458013 candidates, 20495 hits, expansion, 620 files,
no reordering. panel_check.validate matched 1424 scientific files,
6432 genes, 4653 groups, only stage timing differed. 98096 clean
portable build 2162 unit passes, 3 skips, 21 integration passes,
5976/6485 covered lines (92.15%). Pipeline SHA256
e9a9adbd8de057235c3ad17200cc4f8d53a16db8653767e546679f0d83f20f52
in native and test builds. Do not extrapolate to whole workflow speed.

### Marker-protected simulation outcomes

98039 finished; 98043 independent readback passed. Run
summarize_protected.py spm21-98038 spm21-98039 after the two readbacks.
All 70 ordinary cases accounted for; same three missing-marker cases
(57, 59, 66) in each arm. No imputation. Means over 67 shared successes:

| MAFFT | Precision | Recall | F1 |
| --- | ---: | ---: | ---: |
| Auto | .99664071 | .88621204 | .92361564 |
| Auto markers, two iterations on genes | .99664368 | .88625560 | .92366462 |

Mean paired F1 change +.00490 points, within development margin.
Each metric unchanged in 65 cases, improved in two, worse in none.
Both changes in divergent_turnover: 20261104 F1 .600315 to .600943;
20261108 .465001 to .467654 (all-retree .475184). Mean conditional
F1 change +.04102 points for this condition, no changes in the other
six. Low absolute recall remains a limitation. No accuracy advantage
claimed. Terminal-indel trial separate. No reserved seeds examined.

98103 scheduled after 98089 with graph10 as for 97596/97597, 32 cores,
128 GiB, fresh protected22-98103 12 phy --cores 32. 98104 audit_protected.py
ARCHIVE canon-exact-97596 protected22-98103 --retree canon-retree_two-97597.
97705 also waits for 98103 to maintain sequential 32-core inference.
170 campaign and 75 focused tests passed.

### Terminal validation and fresh QfO scoring design

98042 completed; 98044 independent readback passed. Run
summarize_protected.py spm21-98042 --terminal-indels. All 14 cases
completed. Auto vs marker-protected mean precision .99637711 vs
.99633088, recall .88552207 vs .88547587, F1 .92713278 vs .92708657.
Uneven_taxa_20261102 changed from 1545 TP, 0 FP, 1 FN to 1544 TP,
1 FP, 2 FN, matching all-retree_two. Remaining 13 tied. No conditions
crossed the review threshold. Supporting result only.

Fresh QfO comparison is against fresh canonical auto, **not** against
the historical-candidate replay used in preliminary screening.
98155 after 98070: first-clean18, 8 cores, 128 GiB, offline
score_canonical_qfo.py ARCHIVE qa19-97900 qcan23-98155. 98170
independent 1-core repeat with --readback qcanread23-98170.json.
Each under a separate Slurm allocation for a new preflight namespace.
Require the 32-core, 78-input reference, no direct, remapped or species
tree checkpoint hits, build identity, complete search and family audit,
unchanged submission after mapping, native endpoint and conversion
checks. Scoring is outside inference timings.

For a qualifying protected trial use the same CLI with a fresh destination
and --protected TRIAL --control-scores qcan23-98155. Repeat with --readback
NEW_FILE. Verify reference, upstream equivalence, marker identity and trial
commands, independently join functional records and compare endpoints
against the canonical control. Readback has no new FAS sampling.

174 campaign and 79 focused tests passed. Confirmed first-clean18
import path in a new process and that the full fresh() reference record
round-trips through JSON on apol-97356 with 4 cores. No QfO score from
that test.

### Marker-protected replay and direct four-proteome checks

98048 completed in 19:40 Slurm; 98049 independent readback passed.
All 24264 raw gene trees reused intentionally, fresh 26-marker species
inference, rerooting, reconciliation and satellite constraints. Historical
QfO candidates only. 365997 groups, 5979727 pairs; versus auto, 5535508
shared, 424052 lost, 444219 added, 541123 confidence changes. Versus
all-retree_two 5896441 shared, 93359 lost, 83286 added, 330174 confidence
changes. No assignment quality or runtime conclusion. Offline scoring
pending.

98076 exact22-98076 vs scheduled-4-phy-raw (96811), 8 vs 32 cores:
compare_profiles.py --require-raw passed for 16 comparisons, 29041192
candidate IDs and raw scores, 1315469 hits, expansions and 11870 files,
no reordering. panel_check.validate identical 20174 scientific files,
73266 genes, 35560 groups, 3951 gene trees, 51644 pairs. Inventory
2f13b4b3060e79ddfc83c62070ac1f40263abce52cfff386e38c1e766d093d93.
8-core profile: 1420.86 s internal wall, 176.66 s search, 1197.76 s
Phy, peak process RSS 1.842 GiB. Not a matched timing.

### Correcting scheduling estimates for prefetched families

In 98076, the wall span from candidate FASTA creation to checkpoint can
include waiting between raw tree completion and reconciliation. In 51
families that interval exceeded 1 s; maximum 1082.57 s. Do **not**
interpret summed file spans or models based on them as active worker
time after prefetch was introduced. This does not affect measured
wall times, output checks or the original external timers.

Use schedule_replay.py PROFILE/out/orthohmm_phylogeny --external.
Require exactly one alignment and one raw tree timer per family, verify
the sums and counts against the profile, and exclude species tasks.
Model scheduling of these two external steps only, without Python
overheads, species inference or reconciliation. Workers from manifest.

| Profile | Workers | Summed file spans | Summed external s | Original modeled s | By residues s | Duration first s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| base-4-phy-nohp | 32 | 41497 | 41386 | 1556.9 | 1516.7 | 1516.7 |
| base-8-phy-nohp | 32 | 29315 | 29216 | 921.1 | 913.5 | 913.4 |
| base-12-phy-nohp | 32 | 45323 | 45181 | 1438.3 | 1412.4 | 1412.2 |
| scheduled-4-phy-raw | 32 | 28873 | 13868 | 561.3 | 546.7 | 546.7 |
| lean-8-phy-raw | 32 | 54117 | 25183 | 794.9 | 787.5 | 787.3 |
| lean-12-phy-raw | 32 | 106109 | 45172 | 1438.2 | 1412.2 | 1411.9 |
| exact22-98076 | 8 | 17042 | 8888 | 1164.0 | 1111.3 | 1111.2 |

Same scheduling decision: the modeled savings at 32 cores are under 3%
while simultaneous residues on lean-12 rise from 2008047 to 4513293,
a pressure proxy, not measured RSS. No production order change. The
earlier pre-prefetch baseline estimates included Python overhead but
were close to the external-only model. 179 campaign and 105 focused
tests passed.

### Opt-in MAFFT gene strategy, application trial f9c33800

Separate perf/mafft-gene-trial-20261221 branch off c324393f. No
promotion and no changed defaults. Inference uses --mafft_gene_strategy
retree2 for MAFFT --retree 2 --maxiterate 2 on gene alignments only;
the species tree still uses --auto. New gene checkpoint hash includes
the effective strategy. Unit checks include invalid options, switching
in both directions, valid hits, family renumbering and inferred versus
supplied trees. 81 targeted tests passed. 98184 portable CPU checkout:
2165 unit passes, 3 skips, 21 integration passes; 5990/6500 covered
lines (92.154%). Also checked execute() rejects the option without
reconciliation. Compared all changed application and test sources to
pilot-p24 and ci-p24 by checksum; no differences.

Pilot-p24: c324393f native kernels with the new Python sources.
Use strategy_pilot.py ARCHIVE pilot-p24 SCREEN DEST on 4 physical
cores, 16 GiB and again with --read on one core. No research command
interception; subprocess python -m orthohmm. Verify effective modes,
input, executable and build hashes plus complete scientific outputs
against the screened donor. These runs do not themselves record raw
HMM scores. No marker, gene or species tree checkpoint hits.

| Job | Screen | Destination | Wall s | Phy s | Peak RSS GiB | Independent readback |
| --- | --- | --- | ---: | ---: | ---: | --- |
| 98172 | protected22-98074 | strategy24-98172 | 74.714 | 63.004 | .567 | 98174, 98180 |
| 98173 | apol-97356 | strategy24-98173 | 96.767 | 86.360 | .617 | 98175, 98179 |

Each arm reproduced all 1424 scientific files of its own screened
policy (not equality between arms). Single diagnostic pair, internal
wall time and sampled process RSS, shared host. Not speed evidence
against OrthoFinder. 98185 scheduled after 98078 to check
protected22-98077 vs strategy24-98185 (8 cores), 98187 --read.

Preflight only: prepare scratch-queue-24 ARCHIVE base pilot-p24 OF
--gene-strategy retree2; widths 8/32 and 54 preview commands, no
panel jobs submitted. Timing readback now checks commands and code
against the submission freeze, plus gene and marker provenance. For
a compatibility test, historical pilot-of-phy-96391 and pilot-of-seq-96390
command and code records passed verify_frozen_run after adding the
in-memory default gene_strategy=auto field; no files changed or
prior measurements admitted. 179 campaign and 105 focused tests passed.
The actual freeze, confirmation panel and all manuscript claims remain
conditional on the biological gates.

### Marker-preserving alignment: development CLI checks

Use research/confirmation-20261221 from 0d327fb0 so active jobs on the
original checkout remain undisturbed. Earlier simulation receipts
include script hashes; use the original revisions for their readbacks.
Application 376c0a70 vs f9c33800 (base vs pilot-p24). Four physical
cores, 16 GiB; as for 97721 with PYTHONPATH pilot-p24 plus this checkout:

    python "$TOOLS/confirmation_cases.py" "$ARCHIVE/benchmarks/work/publication_variable_simulation_panel_v2" dev-inventory-97681.json cfdev25-98196 cb6337afe0ce151c34b924980bda7597b78555763429ccb4a9c413fcf82f506b --development base pilot-p24 --development-strategy retree2 --indices 0 52 57

Repeat with --read on one core (98198). 98202/98203 use cfdev25-98202,
auto and --indices 52 57. All passed. Seq exact; on divergent_turnover
20261108 Phy F1 .465001 to .467654 with retree2 vs unchanged with
auto. Baseline 20261101 Phy unchanged at .999480. Divergent 20261109
no connected markers on both builds and both policies; no Phy score.
Uses production alignment strategy, not a command substitution.
CLI settings, role-specific commands and provenance checked along
with marker identity, family input equality and residue preservation.
180 campaign tests and 107 focused test executions (overlap) passed.
98208/98209 started with cfdev25-98208 and no indices for the full
development panel, retree2. Do not pool pilots. Confirmation unopened.

### Four-proteome diagnostics and 12-proteome exclusion

98077 protected22-98077 vs 98076 exact22-98076 (98078 audit): 29041192
candidates and 1315469 hits matched. Different alignments in 3778
gene families, no marker changes. 48967 shared pairs, 2677 removed,
3108 added, 448 confidence changes. Wall 1420.86 to 859.67 s, Phy
1197.76 to 654.99 s, sampled RSS 1.842 to 1.961 GiB. Single 8-core
instrumented diagnostic, not formal timing. External-time scheduling
replay: model 619.41 to 619.08 s for decreasing estimated cost, peak
concurrent residues 363555 to 651024. Keep existing order.

Exclude 97596: Python SIGSEGV after 8681 family checkpoints present;
no final metrics or validated outputs. Kernel journal and local
symbols place the fault in set_traverse during visit_decref; origin
unknown. 97600/97599/98104 canceled by dependency. Fresh diagnostic
98210 debug25-98210 after 97597 with PYTHONMALLOC=debug and
PYTHONFAULTHANDLER=1, otherwise same build and exact policy. Not
timing eligible. 98211/98212/98213 replace those audits using this
fresh reference. 98089 waits for 98210 to avoid 32-core overlap.

### Supporting transfer tests for unchanged marker strategy

Use the procedure for 98048 on align-e55ea301 with this research
checkout. No use of excluded YGOB 97595. Four cores/64 GiB, one
core readback with --readback. Queued conditional on donor audits:

- 98218/98220 after 98090: protected_markers.py ARCHIVE ygob
  yret22-98089 spol-97110/manifest.json pygob25-98218
- 98219/98221 after 97706: protected_markers.py ARCHIVE three
  tkret-97705 spol-97110/manifest.json pthree25-98219

Recompute YGOB root-HOG projections, check the full prediction universe,
independently enumerate scored pairs, and reject stale donor or new
assessments. For Three Kingdoms rerun the archived scorer on cluster
membership and independently reconstruct counts over BUSCO reference
genes only. Scores relative to historical Phy on historical candidate
families, never proposed for timing or tuning. 181 campaign and 111
overlapping focused tests passed, including pinned package selection.

### Historical QfO all-retree_two screen

97594 complete; 97803 qcov-97803.json completed. Same retained
historical candidates as 97593, not a fresh search. Submitted
5989800 cross-species pairs vs 5959560 corrected reference-run
pairs. Native endpoints and deltas (fractions vs MAFFT auto):

| Test | Precision | Recall | F1 | dP | dR | dF1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| VGNC | .99928829 | .82130024 | .90159385 | -.00005090 | -.00012534 | -.00009624 |
| SwissTrees | .95564395 | .74270882 | .83582775 | .00046720 | .00336756 | .00231453 |
| TreeFam-A | .95958048 | .46013411 | .62200630 | .00047032 | .00767005 | .00714260 |

Neither primary QfO F1 breached the margin. Retain the small VGNC
loss for review. GO .49023837 (84626 vs 84211 scored; 79310 shared);
EC .96604433 (115518 vs 117460; 106855 shared). No shared serialized
pair score changed. FAS .76292370, unseeded; just 4682 shared among
172303 vs 175357 sampled pairs. No functional superiority inference.
These are not results for protected markers or a new default.

### Saturating k-mer counter trials (not adopted)

Hypothesis: smaller random-write working sets or branchless increments
might reduce prefilter CPU. Scratch only against f9c33800
kmer_prefilter.c (15801a9d70ce224ac4836e22188be3a17f8adc05838ab121d77a2de4798769b3).
As in 97849-50: filter_crossover.py ARCHIVE DEST REF ADD BYTE BOTH.
Same production settings, direction offsets, paired blocks and adoption
criterion (lower total and median within-input CPU ratio below .98 in
both initial orders). Each variant compiles independently.

- ADD b6c6f9180af701515d04dccf08845ef63688e67ffc61356b3c16c838a6aad848:
  replace guarded increment with target_counts[tid] += (target_counts[tid] < 32767).
- BYTE 8103d1c900b2cd4028348104058f8be7b212d4ffb64043df98b1a040467b308e:
  specialize copies of phase_a_score and score_query_full for uint8_t
  counts and clipping at 255, only for the extension path. Call the
  unchanged full version instead above minimum 255 or when histogram
  cutoff reaches 255; free histogram and counts before retry. Below
  that cutoff clipping cannot change the shortlist or extension ranks.
- BOTH 90b601c667b8fef6f2e42fb7106f5a5ee581f581501fe34ddeffea608b107e02:
  as BYTE with ADD in the new loop only (threshold 255).

| Job | Threads, order | Candidates | ADD | BYTE | BOTH |
| --- | --- | ---: | ---: | ---: | ---: |
| 98222 | 1 forward | 910058 | .9946/.9996 | 1.0026/.9963 | 1.0018/1.0034 |
| 98223 | 4 reverse | 911300 | 1.0055/1.0102 | .9826/.9908 | .9869/.9849 |

All ordered IDs and pointers equal. Total CPU ratio / median directional
CPU ratio; none met the gate. 98228, 3072 additional matching query
comparisons across all variants using the 98222 libraries, one thread.
Single residue repeated, k=1, alphabet 2, freq threshold 100000,
all-ones int8 substitution matrix, cap 8, compact and packed postings.
Query lengths 1,2,3,16,255,257,32767,32768; target lengths
254,256,255,400,600,255,401,1,21,50,600. Minimum counts
1,4,254,255,256,257,32767,32768 crossed with shortlist sizes
1,2,3,7,8,10,11,30. No public code change.

### 97596 crash isolation: not timing or accuracy evidence

98241 compared partial traces to 96152 using profile_cli.summarize.
All 144 raw score and ID/hit records and both expansion batches match.
Identical SHA256 for graph, candidate superfamilies, seeds and merge
trace, marker alignment matrix, raw and rooted species trees, all 200
marker alignments, 8681 gene alignments and 26043 gene tree files.
No completed output validation possible. Do not reuse partial files.

Scratch copy debug-g25 of graph10 (6cb1dd05). Recompile each CPU
kernel in search/csrc with GCC -O3 -g -march=native -fopenmp -fPIC
-shared -fno-omit-frame-pointer -fsanitize=address,undefined
-fno-sanitize-recover=all -o NAME.so NAME.c -lm. profile_cli.py
ARCHIVE asan25-JOB N seq --cores 8. Same CPU environment as 97596,
plus PYTHONMALLOC=malloc, PYTHONFAULTHANDLER=1, NUMBA_BOUNDSCHECK=1,
ASAN_OPTIONS=detect_leaks=0:abort_on_error=1:quarantine_size_mb=64:log_path=asan-JOB
and UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1.
Preload GCC libasan.so followed by /lib/x86_64-linux-gnu/libstdc++.so.6.
Exclude 98214: ASan itself failed to resolve __cxa_throw during
matplotlib import without preloading the C++ runtime.

- 98215 (3 proteomes) vs frozen Seq 98225 tiny25-98225. 98226
  compare_profiles.py --require-raw: all 9 comparisons, 1458013
  candidates and 20495 hits matched.
- 98216 (4) vs base-4-seq-raw. 98224 same check: all 16 comparisons,
  29041192 candidates and 1315469 hits matched.
- Both matched expansion and all eight checked files exactly; no
  sanitizer reports. 98243 also rebuilt satellite_v2 on the 98216
  Seq partition using prepare_partition and verified checkpoint arrays.
  All candidate groups, seed and merge sidecars identical to
  scheduled-4-phy-raw, 35242 seeds and 3768 merges.
- 98234 (12) launched; 98244 matching the pre-Phy stages and
  re-expanding the seed partition against base-12-phy-nohp queued.
  Only custom CPU kernels compiled with sanitizers. Neither unchecked
  third-party code nor the full phylogeny path is cleared by these tests.

### Fresh protected QfO queue

Three completed preliminary challenges in 98050: compared to historical
auto, VGNC F1 -.00962, SwissTrees +.34776 and TreeFam-A +.73799 in
percentage points. Wait for full score and coverage checks. Trigger
98232 only after 98070 and 98051: as 97900 on first-clean18 but
profile_protected.py ARCHIVE protected22-98232 78 phy --cores 32
--prepared-input qsrc19-97898. 98233/98235 after 98232 and the
reference checks, as for 98155/98170 but qcan23-98233 with
--protected protected22-98232 --control-scores qcan23-98155.
This is an accuracy diagnostic, not a timed comparator.

### Four-proteome production application readback

98185 strategy24-98185 (f9c33800) and 98187 --read completed.
The real CLI reproduced the protected22-98077 diagnostic: 73266
genes, 35571 groups, identical events, pairs, tree, partition and
20174 scientific files (4f72cb4cb030fcae08f336ec479122026e930b50a4e12aa3d81ff03bd156b805).
Wall 922.085 s, Phy 704.884 s and sampled peak RSS 1.983 GiB,
eight physical cores. This is not an independent timing panel.
98245/98246: strategy_pilot.py ARCHIVE pilot-p24 protected22-98103
strategy25-98245 on 32 cores, 128 GiB, then --read on one core.
After 98103, before 97705. 33 focused tests passed.

### Fresh OrthoBench all-retree_two diagnostic

97597 canon-retree_two-97597 on native 6cb1dd05 completed with
144 directed comparisons, 298209630 HMM candidates and 18486508
significant hits. 98294 checked check_trial with no fallback,
canonical_alignment.matched_search vs 376c0a70 base-12-phy-nohp,
validated both runs with panel_check.validate(new-phy), then
score_orthobench on each final clustered file (both scorers,
identical references) and evaluate_replay.assessment. All HMM
evidence, expansion batches, graph, seeds, candidates and merges
matched. 251378 genes, 59771 final groups, 974817 pairs, no reuse.
43824 scientific files; digest
f7b907ecb72de3aa3e09b83fe876a8fee1afe29056afa30ab7b7c98f3db4962e.

Weighted F1 74.10607 to 74.28494%, precision 81.77045 to 82.35146%,
recall 67.75534 to 67.65770%, exact groups 15 to 14. Family F1
56 unchanged, 10 increased, 4 decreased. Reproduces the 96928
trade-off, not an independent gain. Still require 98212 and 98213
against fresh same-build auto and the marker-preserving strategy.

Internal wall 1461.62 s; sampled peak process tree RSS 4.375 GiB.
Search 562.14 s, Phy 659.18 s. Gene family alignment and tree
calls summed to 12808.9 and 7005.1 worker seconds (64.6% alignment),
excluding marker and species-tree calls. No formal comparison.

### Center target coordinates in the AVX-512 Viterbi kernel

At row fraction x = i/L, the previous unrounded band center for a
target of length T was xT. Move the target and its entire band by
floor((longest - T)/2) columns, adding no storage. Now the nominal
spread is |x - 1/2| times the length spread, averaging about half
the old spread. Evaluate each active cell at its original position.
Use one extra column on each side of the common bounds for rounding:
floor(xT) + floor((longest - T)/2) differs by at most one from the
floor of the unrounded linear function. Both ends of each target
are masked. No change to gap costs, restart, saturation handling,
fallback, or band width. Try updating the planner's spread term to
match, independently of the common-bound calculation.

Use viterbi_proteomes.py ARCHIVE REF CAND DEST --count N --threads T.
Reference c324393f, same kernel as f9c33800, SHA256
7352984aa34629f5f26f0f9977b7138fe8e7143e5aee49e4f51a2680edaf316a.
Native width 32, band 64, four alternating pairs. All scores checked
against scalar and corresponding earlier tile_trials.tsv hashes. See
centered_pairs.tsv for raw diagnostic observations. Center only leaves
the planner unchanged; Plan halves its length spread term as well.
Application cbd05ba7 uses Plan, simplifying the offset calculations.
Samples overlap; do not treat as independent data.

| Job | Variant | N | T | Pairs | Median paired CPU ratios (008931845, 025152405, Caenorhabditis, Canis) |
| --- | --- | ---: | ---: | ---: | --- |
| 98252 | Center only | 240 | 1 | 83408 | .8522 .8202 .8667 .8305 |
| 98253 | Plan | 240 | 1 | 83408 | .8231 .7966 .8036 .7937 |
| 98254 | Center only | 480 | 4 | 166180 | .8511 .8206 .8660 .8449 |
| 98255 | Plan | 480 | 4 | 166180 | .8073 .7953 .7993 .7845 |
| 98264 | cbd05ba7 | 960 | 4 | 330024 | .8077 .7946 .7980 .7903 |

C source hashes in the same order (Center only, Plan, application):
725f792740641d6000c05d2b966f49ee5c9c458a7056e161fca6ef0e68399c38,
67597103bbe7b361d93cbc49c94e585b603b429eec98e1787192c6f071ae3433,
eaa229c6b54a80f88a4335200359bc177ff7435ab1a5e4477e19b2e57078f3f5.
98250/51/63 narrow_stress.py: 20473 matching pairs each. 98265
kernel_trial.py: 9212 matching pairs, CPU ratios .745 to .999.
Rebuild pack_columns_check.c with ASan and UBSan for both the old
(-DLEFT_ALIGNED) and new source. Both passed 544 batches, including
32 with INT16_MAX lengths and individually allocated targets.
18 new regression cases passed on the reference (98258); 98266
excluded, nonexistent test glob. Corrected 98268 ran native banding,
kernels and search tests: 916 passes, two skips.

Clean build 98281 (cbd05ba7): make test.coverage, 2180 unit passes,
three skips, 21 integration passes; 5976/6485 lines (92.15%).
23 focused research tests passed against this build. These are
local checks, not hosted CI results.

Fresh sample_search.py --count 240, four physical cores 49/59/60/61,
16 GiB, A=c324393f, B=cbd05ba7 in ABBA order. Ratios are B/A.
Each query proteome paired with the full proteome five positions
ahead cyclically. audit_sample_search.py checked inputs, builds,
candidates, raw/normalized scores, E-values and hits.

| Panel | Jobs; audit | Candidates / hits | Paired Viterbi CPU | Paired summed stage CPU |
| --- | --- | --- | --- | --- |
| OrthoBench | 98271-74; 98275 | 284719 / 15696 | .8422, .7652 | 1.0707, .9044 |
| QfO (--qfo) | 98276-79; 98280 | 1701908 / 13492 | .8668, .8012 | 1.0719, .9310 |

Pooled Viterbi CPU ratios .8024 and .8332; pooled sum of seven
stage CPU ratios .9851 and .9976. Other stages, including repeated
encoding and index construction for only 240 queries, swamp much
of this gain. Neither sum measures end-to-end wall time.

Fresh profile_cli.py ARCHIVE sm26-98282 3 phy --cores 4 (16 GiB,
MAFFT auto; 83.14 s, 0.595 GiB sampled process tree). 98283
compare_profiles.py --require-raw vs base-3-phy-raw: nine comparisons,
1458013 candidates, 20495 hits, expansion and 620 files identical.
panel_check also matched all 1424 scientific files including alignments.
Diagnostic runs only, not manuscript timings.

### Four-proteome centered Seq diagnostic (cbd05ba7)

Fresh profile_cli.py ARCHIVE DEST 4 seq --cores 8, 32 GiB. B=cbd05ba7,
A=c324393f. 98285, 98306 and 98298 readback against base-4-seq-raw:
29041192 candidates and raw scores, 1315469 hits, expansion, graphs
and all eight scientific files identical across the four runs. Verified
settings, builds and non-overlap. Shared host; cores 59-66 on the
first run and 49,59-65 on the other three.

| Job | Arm | Wall s | CPU s | RSS GiB | Search s | Viterbi CPU s | Filter CPU s |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 98284 | B | 183.55 | 1221.80 | .799 | 140.63 | 562.11 | 469.27 |
| 98295 | A | 201.58 | 1399.86 | .811 | 162.44 | 712.84 | 499.22 |
| 98296 | A | 201.20 | 1340.94 | .779 | 148.90 | 684.50 | 430.66 |
| 98297 | B | 189.45 | 1260.44 | .810 | 143.21 | 565.31 | 498.98 |

Adjacent B/A elapsed ratios .911 and .942. No general speed claim.
viterbi_breakdown.py one-core diagnostic 98286/87 (480 queries):
isolated dispatch CPU s .224/.126/.693/.713 to .059/.041/.177/.191,
under varying host activity. Subsequent viterbi_proteomes.py as for
98255, now relative to cbd05ba7, 166180 matched pairs per job:

| Job | Planner trial | Median paired CPU ratios |
| --- | --- | --- |
| 98312 | cost 4 instead of 6 per singleton block | 1.0513 1.0207 1.0540 1.0550 |
| 98313 | cost 8 | .9850 .9928 1.0177 1.0085 |
| 98314 | cap band cells by first length and batch half-column costs by twice last length | .9956 .9815 .9785 .9747 |

Retain existing planner: first two regress or mix, last modest and
inconsistent on wall time, not worth extra complexity for now.

### Combined production trial 13c846ce and completed development gates

98300: 2183 unit passes, three skips; 21 integration passes; 5990/6500
lines covered. 98302 fresh 4 phy --cores 8 --gene-strategy retree2
(32 GiB), readback 98304. 815.35 s, 5648.99 CPU s, 1.936 GiB,
143.71 s search. Same 29041192 candidates and 1315469 hits, raw
scores and expansion as protected22-98077. Matched all 20174
scientific files vs that run and strategy24-98185.

98210 retry with debug allocator completed. Against frozen 12:
98211 confirmed 298209630 candidate scores and IDs, 18486508 hits,
expansion and 26060 files. 98234 sanitizer Seq and 98244 reconstruction
passed (62885 seeds, 8440 provisional joins, see readback). This
does not identify the cause of 97596. 98212 confirmed all-retree_two
comparison. 98103 protected (retree2 for genes only) and 98213 audit
vs 98210 and 97597: 8350 gene alignments changed vs auto, zero marker
changes. Versus auto: 923287 shared pairs, 43152 removed, 51530 added,
46992 changed confidence. Same 974817 calls and confidence as 97597.
OrthoBench weighted F1 74.1061 to 74.2849, precision 81.7705 to
82.3515, recall 67.7553 to 67.6577; exact families 15 to 14. F1 up
in 10 groups and down in four, unchanged in 56. No aggregate failure,
but disclose exact-family and recall losses. 98245 production f9c33800
and 98246 readback matched 43824 scientific files from 98103.
Instrumented development observations, 32 physical cores, 128 GiB:

| Job | Method | Wall s | Search s | Phy s | Sampled RSS GiB |
| --- | --- | ---: | ---: | ---: | ---: |
| 96152 | Frozen auto | 5211.70 | 3221.10 | 1553.15 | 11.963 |
| 97128 | beca8f2c auto | 2241.57 | 569.02 | 1472.78 | 4.044 |
| 98210 | auto debug allocator | 2192.29 | 545.92 | 1427.35 | 5.250 |
| 98103 | protected screen | 1264.54 | 491.51 | 605.94 | 4.196 |
| 98245 | f9c33800 retree2 | 1263.01 | 413.10 | 696.88 | 4.156 |

Different revisions, loads, instruments and policies. None eligible
as frozen timing replicates. Do not add centered kernel gains on top.

98208/09 development simulation readback. Seq exact in 70/70. Both
Phy arms completed 67/70, F1 .923616 to .923665, P .996641 to
.996644, R .886212 to .886256. Two improved F1 (divergent turnover),
none declined. Conditional: missing connected markers for divergent
20261109 and divergent turnover 20261109/10 in both. Confirmation
remains unopened.

Historical protected replays only. 98050/51 QfO F1 (change in points):
VGNC .901594 (-.00962), SwissTrees .836991 (+.34776), TreeFam-A
.622244 (+.73799). GO .49018632, EC .96569641, FAS .763448.
Shared scored pairs GO 79786, EC 108999, shared FAS sample 4708.
YGOB 98089/90 then 98218/20 F1 change +.14012 points, precision
+.23100 and recall +.05728. Three Kingdoms 97705/06 then 98219/21
pair F1 .870921 (-.12125 points), precision unchanged, recall
-.19042 points (14 fewer true positives). No timing inference from
replays. Fresh QfO and independent confirmation still required.

### Numerical workspace and worker limits (22e4bf1d)

workspace_check.c: gcc -I CSRC -O2 -g -fopenmp -march=native -no-pie
-fno-omit-frame-pointer -fsanitize=address,undefined
-fno-sanitize-recover=all; omit -march=native for portable. To exercise
the smaller team case add -DPROBE -Wl,--wrap=GOMP_parallel,--wrap=aligned_alloc.
This diagnostic deliberately limits both regions to one worker and
checks the requested team bound, not an observation of varying team
sizes in production. -DPROBE also rounds allocation sizes for diagnostic
purposes. Four CPUs, 36 lengths, 129 calls' worth of pairs per length
per backend. Reference cbd05ba7: 98339 without sanitizers found 600
unrounded sizes and 216 uncapped second teams in 432 regions.
98340 strict allocator rejected the 308-byte allocation at length 61.
98338/41 instrumented probe: GCC 13 aligned load from the local pad
array in batch32 despite loadu intrinsic. Set explicit 64-byte
alignment for all four tables. 98342/98660 then found an unused read
of target[T] in the standalone int16 path. Both single-target AVX2
implementations now prepare emissions only through j_hi - 1.

98664/65 native and 98666/67 portable passed with and without probe
(432 and 360 regions respectively when probed). 98663 native banding,
pair alignment, kernels and search: 949 passed, two skips. These
findings do not establish a cause for 97596.

### Reuse the first suffix sum in the filter (91021813)

filter_crossover.py ARCHIVE DEST REF PAIR LATE FULL; same blocked
design, directions and gate as 97829/30. REF kmer_prefilter.c
15801a9d70ce224ac4836e22188be3a17f8adc05838ab121d77a2de4798769b3.
PAIR reuses the adjacent saturating sum both as the total and one
of three possible suffixes (zero, current byte, pair). LATE instead
delays clamping negative suffixes to zero until the return. FULL
uses the original scan but distinct loops for complete unmasked
vectors and the one partial vector. All relative to REF. SHA256:

- PAIR d29cef370390f6c770e39b129279d666bbbe2f7c9b127219b820ddd7cc95f927
- LATE 90a75e78c0ca09b4d0610cf91db647aaf1c264184be2265be4969c5d2c4afaae
- FULL 87407b99c0ca0190fa196d76bd670dc456610eb8a6a8ae2740c58dc371e4f424

| Job | Threads/direction | PAIR | LATE | FULL |
| --- | --- | --- | --- | --- |
| 98308 | 1 F | .9751/.9683 | .9997/.9779 | 1.0148/1.0110 |
| 98309 | 4 R | .9678/.9693 | .9717/.9700 | .9839/.9830 |
| 98315 | 4 F | .9682/.9676 | .9664/.9579 | .9835/.9774 |
| 98316 | 1 R | .9721/.9751 | .9869/.9720 | 1.0121/1.0119 |

Total CPU ratio / median of twelve within-direction CPU ratios.
Exact candidate order and offsets in each block and identical hashes
across thread counts for each direction. 910058 and 911300 candidates.
Retain PAIR (lower CPU in 11,12,11,10 directions respectively). LATE
also met the gate but is less consistent in total CPU and has a less
direct equivalence argument. FULL missed the gate. 98317/18 PAIR and
LATE filter_carry_check.c passed, 8323072 cases and 3218815 saturation
retries each under ASan and UBSan. 98319-24 extension_stress.py each
50000 exact matches, 11374 saturation retries or 15586 with --packed.
Application PAIR differs only in a comment: 98674 repeated carry check,
98673 prefilter, search and kernel tests 402 passed, two skipped.

### Where the protected MAFFT trial saved time

98712 post hoc development comparison: debug25-98210 versus
protected22-98103. Read both sets of trace/*.jsonl as for
schedule_replay.external_tasks, validating each against profile.json.
Join by family after checking all candidate FASTA hashes match. Count
records from FASTA headers. Sum only alignment timers per bin. Median
ratios are of per-family trial/reference durations, not ratios of sums.

| Family size | Families | Trial faster | Auto s | Trial s | Median ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Up to 8 | 1390 | 983 | 1205.536 | 924.536 | .7762 |
| 9-16 | 3473 | 2535 | 4665.113 | 3211.929 | .7632 |
| 17-32 | 2581 | 2310 | 10713.590 | 3959.474 | .4845 |
| 33-99 | 1151 | 1134 | 17931.354 | 2991.372 | .2358 |
| 100+ | 86 | 84 | 1952.335 | 468.386 | .2425 |
| All | 8681 | 7046 | 36467.928 | 11555.698 | .6207 |

The 33-99 bin accounts for 60.0% of the observed summed savings.
Overlapping elapsed times, not CPU or end-to-end seconds. Separate
runs on a shared host with a debug allocator in the reference only.
Do not infer a routing threshold or adopt an alignment policy from
this diagnostic. The 200 species-tree markers remain on MAFFT auto.

98677 clean 91021813: 2285 unit passes, three skips, 21 integration
passes, 5976/6485 lines covered. 98678 profile_cli.py ARCHIVE DEST
4 seq --cores 8 on fast27, 98679 readback vs base-4-seq-raw:
all 29041192 candidate scores and 1315469 hits, expansion and eight
files identical. Wall 170.71 s, CPU 1153.12 s, RSS .798 GiB. Not a
paired estimate of the latest filter change.

### Combined build and adaptive refinement decision

4a4270e2 combines the protected marker trial with 91021813. 98713:
937 focused passes; 98708 clean suite: 2288 unit passes, three skips,
21 integration passes, 5990/6500 lines. 98710 fresh 4 phy --cores 8
--gene-strategy retree2; 98711 matched 29041192 raw scores, 1315469
hits, expansion, graphs and 20174 files vs protected22-98077 and
the corresponding output inventory vs strategy24-98185. 751.17 s,
5293.62 CPU s, 1.963 GiB process tree. Diagnostic only.

Research 428a6bb5, application 4a4270e2, one core, 12 GiB each,
OMP_NUM_THREADS=1. Use adaptive_refinement.py ARCHIVE PROFILE DEST
on protected22-98103 then protected22-98077. See PROTOCOL for the
fixed thresholds. No species inference or group-dependent selection.
Each fresh gene tree was rooted and reconciled against its panel's
unchanged species tree. Timings below sum alignment + FastTree for
48 paired families per panel. C=retree 2, maxiterate 2; P=same
guide setting, maxiterate 0. Diagnostic elapsed seconds, not CLI time.

| Job | Proteomes | Eligible | Eligible share | Selection s | C / P wall s | C / P CPU s | Projected saving |
| --- | ---: | --- | ---: | ---: | --- | --- | ---: |
| 98803 | 12 | 301 / 8681 | 1.61% | 2.413 | 35.47 / 27.33 | 34.63 / 26.91 | 0.357% |
| 98804 | 4 | 232 / 3951 | 4.20% | .574 | 32.13 / 22.65 | 31.25 / 22.16 | 1.227% |

98805 checked sample sizes, order, policy, inputs, tools, commands,
alignment content, saved alignment and tree hashes, original control
hashes and summaries. P faster in 46 and 47 of 48 respectively.
Median paired wall ratios .837 and .769. Alignment and raw tree bytes
differed in 31/48 and 39/48. No preliminary group changes. Pre-constraint
pairs unchanged in the 12-proteome sample; two calls lost in a single
four-proteome family, none added. Changes are not truth-based errors.
Do not promote: even eliminating the eligible work entirely would
miss the 12-proteome 2% gate. No threshold changes or further accuracy
panels for this policy. Keep protected retree2 for ongoing validation,
not as a new default. 19 focused research tests passed.

### Banded HMM scoring: running offsets and 64-target batches

Native x86-64 on bizon. Viterbi only: viterbi_proteomes.py ARCHIVE
REF.c CAND.c DEST --threads C --count N, default native compile,
band 64, 4 alternating pairs per direction. One scalar result per
direction required for both backends and every repeat. In byte_pairs.tsv
the score digests also match centered_pairs.tsv for every shared sample.
N=240/480/960 queries per direction give 83408/166180/330024 total pairs
respectively. Median paired candidate/reference CPU ratios below in
order 008931845, 025152405, Caenorhabditis, Canis. Shared host; these
are diagnostic scores, not CLI or OrthoFinder timings.

| Job | Ref source | Candidate | N | C | CPU ratios |
| --- | --- | --- | ---: | ---: | --- |
| 99457 | ffff14b9 | cf5612cc | 240 | 1 | 0.9451 / 0.9057 / 0.9660 / 0.9410 |
| 99458 | ffff14b9 | f96c975b | 240 | 1 | 0.9967 / 0.9955 / 0.9965 / 0.9969 |
| 99459 | ffff14b9 | cf5612cc | 480 | 4 | 0.9392 / 0.9464 / 0.9640 / 0.9332 |
| 99460 | ffff14b9 | 4a763456 | 240 | 4 | 0.9522 / 0.9088 / 0.9229 / 0.9089 |
| 99461 | ffff14b9 | 9c0dce5a | 240 | 4 | 0.9079 / 0.9177 / 0.9319 / 0.9261 |
| 99464 | 4a763456 | 27f97202 | 240 | 4 | 0.8786 / 0.8035 / 0.8640 / 0.8947 |
| 99469 | ffff14b9 | 87b6f8bf | 960 | 4 | 0.9102 / 0.9100 / 0.9355 / 0.9238 |
| 99474 | ffff14b9 | 066de106 | 480 | 4 | 0.8181 / 0.7555 / 0.8078 / 0.7980 |
| 99484 | 4a763456 | 066de106 | 240 | 1 | 0.8445 / 0.8191 / 0.9029 / 0.8639 |
| 99495 | ffff14b9 | 066de106 | 960 | 4 | 0.7709 / 0.7535 / 0.8336 / 0.8083 |
| 99502 | ffff14b9 | d5b4419c | 960 | 4 | 0.7979 / 0.7459 / 0.8116 / 0.7821 |
| 99503 | 4a763456 | d5b4419c | 240 | 1 | 0.8285 / 0.8239 / 0.9009 / 0.8363 |
| 99530 | 87b6f8bf | d5b4419c | 480 | 4 | 0.8377 / 0.8221 / 0.8661 / 0.8628 |

Source hashes identify orthohmm/search/csrc/hmm_viterbi.c or a development
variant. ffff14b9 = 91021813. For the other variants:

- cf5612cc6928f6ba0a0543043ade890db50bdb38cd2b11919d2d053b0761f04e
  One unsigned in-band comparison on a running relative column offset.
- f96c975be06591c4e09be1200b09886b8246b029b136646ff5f621dbb05a504f
  Just increment a broadcast column, keeping both comparisons. Negligible.
- 4a7634563abb86580c428c7795a0ece308ab91e6ee66ac807ae067d19c8b13b9
  Offset plus precompute next insertion from current match. Retain.
- 9c0dce5a60a693d29d2421338335923052389a4c05cc9dab4a4325553e99e65d
  Explicit four-way unroll on top. Mixed vs 99460; omit the pragma.
- 87b6f8bfa3be5915aab77cb645ed3979071f2958cb99f5407d739e9591f86d54
  7640a479, cleaned offset plus insertion. 99466: 18 added tests on old
  implementation; 99467: 955 focused passes, two skips. 99468: 20473
  narrow_stress.py pairs vs scalar passed.
- 27f97202186ca63b905059f9e9c366289b5ffb91b18994cf8ab033adce35fea5
  Prototype two 32-lane half tiles feeding one signed byte recurrence.
- 066de1067cfa37a3087c621da545e1a1700c2ec841e9ee39358ae29b7ec773f0
  Shared 32/64 geometry and bounded scratch space; retry every lane
  reaching 255 independently in the column kernel. 99476 exact stress.
  99477 instrumented 128962 of 166180 pairs in byte batches, 558 retries.
  Reject unconditional individual retries: in kernel_trial.py, uniformly
  sampled emissions from -4 to 11 create high-scoring profiles. CPU ratios
  for four high-saturation cases: 3.6675/3.6416/3.1897/2.8299 (99486).
- d5b4419c1cca0f836d699ff97290f48d0fd16161c98acfe1a28c926e9c72a2e0
  1c28c96a. Every 32 rows and at the end, if at least 12 real lanes
  have saturated, discard the attempted batch and replan the unprocessed
  suffix of this query at 32 lanes. Otherwise retry saturated lanes only.
  The cutoff affects work, not results. No lower threshold, narrower band,
  loss of candidates, or altered search mode. Same synthetic cases
  1.0158/.9746/.9374/.9389 (99500); all six cases exact. 99511:
  viterbi_breakdown.py ARCHIVE SOURCE DEST on 480 queries per direction,
  128411 of 166180 pairs completed at byte width; 407 individual retries,
  seven suffix replans. Withdrawn attempts not counted as completions.

99501 narrow_stress.py REF.c CAND.c DEST, 20473 pairs. 99528 adds
--byte (28880 total) with transitions at byte boundaries, partial groups,
mixed lengths up to 32768, ambiguous residues, tile boundaries, query
runs of up to 257 targets. No score changes. 99504: 994 focused tests
passed, two skips. workspace_check.c native ASan/UBSan (99505 and
99508 with allocation and worker probes) passed for 36 lengths, zero
invalid allocation sizes or oversubscribed teams in 432 probed regions.
11 research tests passed (viterbi_proteomes, sample_search, profile_cli).

### Initial search and Phy readback (1c28c96a)

sample_search.py ARCHIVE DEST --count 240 on OrthoBench (os30),
then --qfo on 78 QfO proteomes (qs30), one directed comparison per
proteome. Four physical cores with 16 GiB, in ABBA order for each.
A = fast27 (91021813), B = wide30 (1c28c96a), native builds.
audit_sample_search.py ARCHIVE A B B A with the same --qfo toggle
(99516/99521) checked builds, inputs, comparisons, raw hashes,
candidate and significant-hit arrays. OrthoBench 284719 pairs and
15696 hits; QfO 1701908 pairs and 13492 hits, unchanged. All times
below are summed worker CPU seconds for instrumented search calls.

| Run | Arm | Max width | Viterbi | Prefilter | All calls |
| --- | --- | ---: | ---: | ---: | ---: |
| os30-99512 | A | 32 | 6.270 | 5.236 | 19.498 |
| os30-99513 | B | 64 | 5.428 | 5.523 | 21.111 |
| os30-99514 | B | 64 | 4.672 | 4.907 | 17.665 |
| os30-99515 | A | 32 | 5.859 | 5.400 | 19.849 |
| qs30-99517 | A | 32 | 28.680 | 14.933 | 73.250 |
| qs30-99518 | B | 64 | 21.359 | 13.855 | 61.179 |
| qs30-99519 | B | 64 | 21.206 | 13.492 | 59.606 |
| qs30-99520 | A | 32 | 27.998 | 15.581 | 73.913 |

B/A ratios of sums: Viterbi .833 and .751; all recorded calls
.985 and .821. These small samples pay the startup and index costs
for every comparison. There was variation in unmodified stages.
Do not infer total wall-time savings from these figures.

profile_cli.py ARCHIVE DEST 3 phy --cores 4, physical cores and
16 GiB. MAFFT auto at 1c28c96a (sm30-99534) vs base-3-phy-raw,
then --gene-strategy retree2 on a6b98ae2 (sm30-99536) vs protected22-98074.
99535/99537 compare_profiles.py REF NEW --require-raw: nine directed
comparisons, 1458013 scores, 20495 hits, expansion and 620 files
identical in each. 99545 panel_check.validate(path, "new-phy") excluding
stages_wall_s: all 1424 scientific files matched within each strategy,
including alignments, event and pair tables. The two strategies differ;
no cross-strategy equality assumed. Diagnostic CLI seconds / sampled
process-tree peak GiB 73.31/.597 and 113.31/.601, not a timing pair.

Clean make test.coverage: 99522 1c28c96a 2342 unit passes (3 skipped),
21 integration passes, 5976/6485 lines as before. 99538 a6b98ae2
2345 unit passes (3 skipped), 21 integration passes, 5990/6500 lines.

### Sixteen-target AVX2 scoring (96270e43)

For CPUs without AVX-512 VBMI, pack two 16-byte shuffle controls per
column in the same 32 bytes used by the previous eight-target path.
Reuse the centered band geometry, combine the return gap penalties,
advance insertions and retain only two score rows. Saturated results
retry in the original eight-target 32-bit kernel, also used for models
outside the guarded range. No change to candidate limits, scores,
the AVX-512 path or baseline builds. Native hmm_viterbi.so SHA256
6e78fd7bb5b0dc617613fcb5c402ec24a1f7c56125c42cd294d75e1682dcc201
at 1c28c96a, a6b98ae2, 96270e43 and 0f420f67.

The same host with -march=x86-64-v3 for the scoring library only.
The reference is 1c28c96a, maximum width eight; new width 16.
viterbi_proteomes.py ARCHIVE REF.c CAND.c DEST --count 160
--threads C --arch x86-64-v3. All 55390 real pairs in four directions
matched scalar and avx2_packed.tsv digests, see avx2_words.tsv.
Median paired CPU ratios, direction order as for byte_pairs.tsv:

| Job | Candidate | C | CPU ratios |
| --- | --- | ---: | --- |
| 99563 | test version 805da2c9 | 4 | .3626 / .3486 / .2941 / .2514 |
| 99571 | 96270e43 | 4 | .3321 / .3759 / .3117 / .2933 |
| 99572 | 96270e43 | 1 | .2911 / .3331 / .2846 / .2590 |

Candidate C SHA256 415ab75577a1b590f3df352243441a5385cea72fb3d154b7e5304fab3778661b.
99573 kernel_trial.py REF.c CAND.c DEST --arch x86-64-v3 ratios
.9908/.9873/.2978/.3047/.2934/.1557; the first two have nonstandard
insert scores and retain the eight-lane path. 99587 narrow_stress.py
REF.c CAND.c DEST --byte --arch x86-64-v3: 28880 exact scores. 99589
and 99590 workspace_check.c ASan/UBSan and team probes passed at v3.
99574 1003 focused application passes, two skips. 11 research tests
passed after updating the old width-only assertion to cover both
valid restricted widths and reject absent, scalar, 32 and 64.
AVX2 and AVX-512 are alternative paths. Do not multiply these gains.

### Full inference diagnostics for the new HMM kernels

Native: profile_cli.py ARCHIVE sq30-ID 4 seq --cores 8 in separate
32 GiB allocations on bizon, in BAAB order. A fast27 (91021813),
B wide30 (1c28c96a), native host compilation. The production CPU
HMM library is identical between B and 96270e43. Confirm no
scientific cache reuse, match base-4-seq-raw with compare_profiles.py
--require-raw, verify the partition and inventory via panel_check and
check_cli_settings, input digests, executable code, CPUs, settings,
and non-overlapping starts and finishes (99527). Search and total
times are wall seconds through --stop infer; CPU columns are summed
CPU seconds. RSS is sampled process-tree peak in GiB. Load = host
one-minute load average at the start, not a count of competing jobs.

v3: profile_cli.py ARCHIVE ap30-ID 3 phy --cores 4 (MAFFT auto)
in successive 16 GiB allocations on identical cores 29,61,62,69.
Two copies of native 96270e43 with just search/csrc/hmm_viterbi.so
changed to ref.so (A, 1c28c96a) or candidate.so (B, 96270e43) from
99571. This constrains Viterbi only; the machine supports AVX-512.
99594: same compare_profiles and panel_check as 99545; both match
base-3-phy-raw for 1458013 raw scores, 20495 hits, 113078 expansion
scores and 1424 scientific outputs. Observed maximum widths 8 and 16.
Phylogeny stages 116.24/122.71 s; a single diagnostic pair.

| Job | Arm | Load | Total | Search | Total CPU | Search Viterbi CPU | Filter CPU | Expansion Viterbi CPU | RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 99523 | native B | 108.3 | 223.68 | 174.65 | 1207.20 | 496.39 | 510.57 | 39.71 | 0.811 |
| 99524 | native A | 109.1 | 245.84 | 190.38 | 1522.15 | 675.83 | 619.48 | 40.95 | 0.796 |
| 99525 | native A | 138.5 | 222.13 | 172.28 | 1426.67 | 674.12 | 534.46 | 45.17 | 0.780 |
| 99526 | native B | 145.3 | 204.76 | 146.76 | 1305.68 | 552.76 | 516.12 | 42.65 | 0.824 |
| 99592 | v3 A | 143.8 | 173.45 | 49.41 | 418.66 | 128.63 | 2.89 | 10.54 | 0.591 |
| 99593 | v3 B | 145.0 | 145.59 | 18.03 | 328.09 | 40.38 | 2.70 | 2.24 | 0.612 |

99527 passed. Each Seq run matched 29041192 raw candidate scores,
1315469 hits, 1503542 expansion scores, all eight checked files and
35242 groups covering 73266 genes. Mean native Viterbi CPU fell from
674.97 to 524.57 s (-22.3%); search wall 181.33 to 160.70 s (-11.4%),
total wall 233.99 to 214.22 s (-8.4%). Native B/A adjacent wall
ratios .910 and .922. Peak sampled RSS averaged .788 vs .817 GiB
(+3.7%); the native worker scratch allocation did not increase.
Unchanged prefilter CPU also varied substantially. Two runs per build
on eight cores with competing work are not a frozen 32-core timing
panel. Do not attribute all elapsed change to Viterbi, compare different
datasets or extrapolate to superiority over other tools.

99591 make test.coverage at 96270e43: 2351 unit passes, 3 skipped, 21
integration passes, 5976/6485 lines. 99595 at 0f420f67: 2354 unit passes,
3 skipped, 21 integration passes, 5990/6500 lines. Research suite 99602
uncovered four failures with the trial's gene_strategy keyword in an
alignment override. 5cd8cfc0 accepts auto, rejects conflicts. 99607
and 99608 against trial30 and word30: 187 passes and 99 subtests each.
These are local checks, not GitHub Actions results.

## Exact k-mer prefilter: batch the ungapped extensions

100972: prefilter_breakdown.py ARCHIVE CSRC/kmer_prefilter.c DEST
at 96270e43. One core, 480 queries in each direction, indexed k=4,
cap 100. Instrumented ordered IDs and offsets agreed with control.
Extension plus heap took .0712/.0312 s on bacteria (148181/62271
extensions), .6393/.7902 s on OrthoBench (1477088/1425063), or 86-88%
of the OrthoBench stage sums. Hypothesis: share each query score row
across many targets rather than changing which candidates get scored.

Same crossover design and CPU gate as 97829/30: filter_crossover.py
ARCHIVE DEST REF ARM1 ARM2 ARM3 --threads T [--reverse for R].
Each run covered 12 OrthoBench proteomes x 8 blocks x 96 queries,
target offset +5 (F) or -5 (R). Ordered results identical in every
block (910058 candidates F, 911300 R). Source SHA256 prefixes and
CPU ratios vs row reference (total / median within proteome); see
prefilter_batches.tsv for individual times. Require total below 1 and
median below .98 in both directions and complementary thread settings.

| Job | T Dir | Ref | Arm 1 | Arm 2 | Arm 3 | Ratio 1 | Ratio 2 | Ratio 3 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 100977 | 1 F | 2cd51345 | 3fa68a76 | 7aea3f52 | 77a70e18 | 0.9862/0.9693 | 0.9810/0.9724 | 0.9850/0.9738 |
| 100978 | 4 R | 2cd51345 | 3fa68a76 | 7aea3f52 | 77a70e18 | 0.9882/0.9838 | 1.0002/1.0004 | 0.9879/0.9769 |
| 100990 | 4 F | 2cd51345 | 3fa68a76 | 7aea3f52 | 77a70e18 | 0.9812/0.9837 | 0.9938/1.0018 | 0.9750/0.9839 |
| 100991 | 1 R | 2cd51345 | 3fa68a76 | 7aea3f52 | 77a70e18 | 0.9769/0.9781 | 0.9894/0.9918 | 0.9722/0.9775 |
| 100994 | 4 R | 2cd51345 | 42a7fa36 | a3e89a0e | de879f60 | 0.6104/0.5943 | 0.6042/0.5873 | 0.6224/0.6031 |
| 100995 | 1 F | 2cd51345 | 42a7fa36 | a3e89a0e | de879f60 | 0.6319/0.6275 | 0.6315/0.6211 | 0.6859/0.6836 |
| 101002 | 4 F | 2cd51345 | 42a7fa36 | d0818f5a | de879f60 | 0.6367/0.6366 | 0.6326/0.6291 | 0.6592/0.6581 |
| 101003 | 1 R | 2cd51345 | 42a7fa36 | d0818f5a | de879f60 | 0.6064/0.6027 | 0.6042/0.5984 | 0.6260/0.6175 |
| 100996 | 4 F | a3e89a0e | 2803c7ba | e8213f6c | 89b24bc3 | 0.8106/0.8218 | 0.7740/0.7704 | 0.7724/0.7748 |
| 100997 | 1 R | a3e89a0e | 2803c7ba | e8213f6c | 89b24bc3 | 0.7848/0.7857 | 0.7422/0.7434 | 0.7408/0.7498 |
| 101010 | 4 R | d0818f5a | 2803c7ba | e8213f6c | c2f0fbfc | 0.8492/0.8395 | 0.7995/0.7968 | 0.7788/0.7705 |
| 101011 | 1 F | d0818f5a | 2803c7ba | e8213f6c | c2f0fbfc | 0.8081/0.8032 | 0.7625/0.7498 | 0.7371/0.7331 |

- 2cd51345 = 96270e43. Full-byte table lookups, prefetching eight
  targets ahead and a separate shortlist compaction pass each missed
  the gate in at least one setting. Discarded.
- Targets at least as long as the query: full shortlist workspace,
  fixed 64-target buffer, or additional diagonal reordering. Keep
  the bounded buffer (a3e89a0e, cleaned up as d0818f5a = 7b942cd6):
  37-40% less CPU without the full workspace or reordering.
- Shorter targets: 64-residue bins with full batches only, 128 with
  at least 32 lanes, or 64 with at least 24. Keep the last (89b24bc3,
  cleaned up as c2f0fbfc = 0dd3ab1b). Another 22-26% less CPU.
  Negative padding preserves all three query intervals, including odd
  centers. Retry saturating scores (>=255) individually. No threshold,
  tie rule, candidate limit or HMM change.
- 41ac6c3d added 32-lane AVX2. e2396f3c restored byte-identical
  native AVX-512 output to the timed 0dd3ab1b build (prefilter .so
  SHA256 4811839bd07a94f052d3268060faef87336afcb1167140964c5bd68415b2ab44,
  also on phy merges 1b3ec287 and 420071de). No extra speedup assumed.
  prefilter_trial.py ARCHIVE REF CAND DEST --arch x86-64-v3 --threads T
  --count N [--reverse] restricted just the prefilter on this host.
  101053/54 vs 0dd3ab1b: median of four paired CPU ratios for bacteria /
  OrthoBench .415/.155 (T=4 N=480 reverse), .249/.161 (T=1 N=240
  forward); identical ordered outputs. Exclude native 101037/38 from
  AVX2 results. These are not measurements on a different machine.

101060-62: gcc -I CSRC -O2 -fopenmp -march=ARCH -g -no-pie
-fno-omit-frame-pointer -fsanitize=address,undefined
-fno-sanitize-recover=all batch_extension_check.c -o check
then ./check (ARCH x86-64-v3, native, x86-64). Each matched scalar
rankings for 76126 targets in 612 shortlists (16809 scores >=255).
Both vector builds also matched 64240 individual scores each. No
sanitizer findings. Unit tests include scratch allocation failure.

### Production CLI and transfer checks

profile_cli.py ARCHIVE sq31-ID 4 seq --cores 32, fresh runs through
--stop infer, A=96270e43, B=0dd3ab1b. Sequential, 32 physical cores,
128 GiB each, shared Threadripper. Load is starting one-minute average;
wall and summed CPU in seconds; peak sampled process-tree RSS in GiB.

| Job | Arm | Load | Total | Search | Total CPU | Search Viterbi CPU | Filter CPU | Expansion Viterbi CPU | RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 101018 | A | 85.9 | 61.20 | 35.02 | 1102.98 | 455.50 | 458.86 | 37.67 | 2.183 |
| 101019 | B | 78.2 | 54.54 | 26.38 | 840.94 | 454.95 | 224.96 | 38.44 | 2.184 |
| 101020 | B | 72.1 | 55.42 | 27.51 | 851.61 | 470.56 | 217.16 | 40.24 | 2.177 |
| 101021 | A | 79.0 | 75.08 | 39.25 | 1245.49 | 494.06 | 515.63 | 43.00 | 2.109 |
| 101022 | A | 100.2 | 64.91 | 37.58 | 1179.06 | 469.44 | 517.87 | 38.66 | 2.106 |
| 101023 | B | 81.3 | 57.87 | 25.67 | 814.65 | 446.75 | 207.02 | 38.40 | 2.168 |

101024: panel_check and compare_profiles.py --require-raw against
base-4-seq-raw. All six matched across 16 directed searches: 29041192
raw scores, 1315469 hits, 1503542 expansion scores, eight scientific
outputs and 35242 groups covering 73266 genes. Median filter CPU
515.63 to 217.16 s (-57.9%); search wall 37.58 to 26.38 s (-29.8%);
total wall 64.91 to 55.42 s (-14.6% by medians). Adjacent B/A wall
ratios .8911, .7381, .8916. Median peak RSS 2.109 to 2.177 GiB
(+3.2%), maxima 2.183 and 2.184. Concurrent jobs and load differed;
these are development timings, not a significance test or comparison
to another method.

101026-29 ABBA, sample_search.py ARCHIVE qs31-ID --count 240 --qfo.
101030 verified 78 directed comparisons, 1701908 candidates and 13492
hits per run with identical IDs, offsets and scores. Mean prefilter CPU
13.710 to 6.395 s (-53.4%); instrumented stages combined 60.15 to
52.81 s. Sample only, not a full QfO accuracy or runtime measurement.

101032/33: profile_cli.py ARCHIVE sm31-ID 3 phy --cores 4, 0dd3ab1b
MAFFT auto vs base-3-phy-raw and 1b3ec287 --gene-strategy retree2
vs protected22-98074. 101034 verified raw and expansion scores and
all 1424 scientific files including trees, events and pairs within
each strategy. No cross-strategy equivalence implied.

Local make test.coverage: 101058 at e2396f3c, 2472 unit passes,
3 skipped, 21 integrations, 5976/6485 lines. 101059 at 420071de,
2475 unit passes, 3 skipped, 21 integrations, 5990/6500 lines.
101063/64 research pytest: 187 passes plus 99 subtests per build.
GitHub Actions results are separate.

## Recenter active 64-lane Viterbi bands (09733aef)

Hypothesis: the shared column loop grows as the alignment bands for
targets of different lengths drift apart. In each block of profile rows
at midpoint x, put target T at floor(x * (longest-T)). This reduces
the mean unrounded spread from (longest-shortest)/4 to approximately
(longest-shortest)/(4 * blocks). Move live H and D and future letters
together, in place. Per-pair bounds, candidate order, local restart,
emissions, gaps, score saturation checks and wider retries are unchanged.
The update requires AVX-512 VBMI, VL and BW. No new allocations.

viterbi_breakdown.py ARCHIVE SOURCE DEST, one physical core, 480
queries in each direction. 101090 (e2396f3c) vs 101147 (09733aef).
Of 166180 pairs, 128411 vs 159555 completed in byte batches. The
planner sent 17473 vs 2577 to individual column scans before tails.
There were 407 vs 451 individual byte retries and 7 vs 8 suffix replans.
Instrumentation matched each uninstrumented build.

### Scorer trials

viterbi_proteomes.py ARCHIVE REF.c CAND.c DEST --threads T --count N.
Native GCC, band 64, four alternating pairs for each query source.
All scores matched scalar and the corresponding earlier byte_pairs.tsv
hashes. moving_bands.tsv contains raw times. SHA256 prefixes for
hmm_viterbi.c, median paired CPU ratios in order 008931845, 025152405,
Caenorhabditis, Canis; last column is ratio of sums over all timings.
Samples overlap. These are diagnostic observations on a shared host.

| Job | Ref | Cand | T | N | Direction ratios | Overall |
| --- | --- | --- | ---: | ---: | --- | ---: |
| 101097 | 415ab755 | 4609b7de | 4 | 240 | 0.7612 / 0.8092 / 0.8547 / 0.8386 | 0.8212 |
| 101098 | 415ab755 | feac85ac | 4 | 240 | 0.8139 / 0.7812 / 0.8269 / 0.7741 | 0.7983 |
| 101099 | 415ab755 | e63d80f4 | 4 | 240 | 0.8290 / 0.8168 / 0.8226 / 0.7369 | 0.7913 |
| 101126 | 415ab755 | 181177a0 | 4 | 240 | 0.7527 / 0.8016 / 0.7322 / 0.7214 | 0.7442 |
| 101127 | 415ab755 | d3ff37f0 | 4 | 240 | 0.7564 / 0.7064 / 0.6729 / 0.6450 | 0.6770 |
| 101128 | 415ab755 | e68337f4 | 4 | 240 | 0.7754 / 0.7740 / 0.7761 / 0.7514 | 0.7589 |
| 101129 | 415ab755 | 6062d377 | 4 | 240 | 0.7159 / 0.7151 / 0.6688 / 0.6509 | 0.6716 |
| 101143 | 415ab755 | 0c5bac67 | 1 | 240 | 0.7052 / 0.7095 / 0.6593 / 0.6334 | 0.6654 |
| 101144 | 415ab755 | 0c5bac67 | 4 | 480 | 0.6945 / 0.7073 / 0.6463 / 0.6192 | 0.6533 |
| 101186 | 415ab755 | 9302350b | 1 | 240 | 0.7914 / 0.7510 / 0.7755 / 0.7735 | 0.7718 |
| 101187 | 415ab755 | d2b4eb80 | 1 | 240 | 1.1123 / 1.0757 / 1.1991 / 1.1641 | 1.1460 |
| 101188 | 9302350b | 0c5bac67 | 1 | 240 | 0.8817 / 0.9403 / 0.8732 / 0.8342 | 0.8757 |
| 101189 | d2b4eb80 | 0c5bac67 | 1 | 240 | 0.6535 / 0.6622 / 0.5608 / 0.5603 | 0.5945 |
| 101194 | 415ab755 | 0c5bac67 | 4 | 960 | 0.7269 / 0.7224 / 0.6897 / 0.6576 | 0.6877 |

- 415ab755 = e2396f3c. 101097 used four blocks and the existing
  planner; 101098 four blocks and a 3x spread discount; 101099 eight
  and 6x. These variants blended whole vectors and moved all letters.
- 101126-29: move only letters from the previous band onward, discount
  only batches over 32 targets. 101126 used four blocks with 4x and
  masked stores. 101127 used eight with 6x. 101128 replaced masked
  stores with blends; slower than 101127. 101129 kept masked stores
  but used four blocks below 320 rows and eight otherwise. Retain that
  variant with a single block below 80 rows or 48 columns of spread
  or when the band covers the longest target (0c5bac67 = 09733aef).
- 101143/44 and 101194 test the final source. For the ablations, move
  only sets divisor=2 in 09733aef; group only substitutes the new
  divisor (j-i >= 32 ? 12 : 2) for 2 in the e2396f3c planner.
  101186/87 test each alone vs e2396f3c. 101188/89 compare the
  combined version against move only and group only, respectively.
  Moving alone cut summed CPU by 22.8%; grouping alone increased it
  by 14.6%. The combination saved 12.4% against moving alone. Do
  not use the grouping cost independently of the new recurrence layout.

101145 kernel_trial.py REF.c CAND.c DEST: 9212 matches in six synthetic
cases. Median paired CPU ratios 1.0044, .9759, 1.0241, .9770, .9999,
.9873. No clear gain for these high-scoring workloads. narrow_stress.py
REF.c CAND.c DEST --byte: 101125 four-block prototype and 101146
09733aef each matched 28880 scalar scores. 101195 --arch x86-64-v3
instead of --byte, 20473 matches. 101166: compile moving_bands_check.c
as in its header with -no-pie -fno-omit-frame-pointer -g, then run.
9312 scalar matches in 192 direct batches with 183 wide retries, no
ASan/UBSan findings. Tests include arbitrary lane order, empty targets,
length 32767, partial batches and profile block thresholds.

101132: 54 new tests passed on reference; 101148: 1356 focused passes
after change. Local make test.coverage (fresh CPU-only checkout kernels,
exclude nvcc from the kernel build PATH to avoid an extra CUDA library):
101160 at 09733aef, 2526 unit passes, 3 skipped, 21 integrations,
5976/6485 lines. 101161 at phy merge 4b6aefe3, 2529 unit passes,
3 skipped, 21 integrations, 5990/6500 lines. 101190/91 research
pytest: 187 passes plus 99 subtests each. Separate from hosted CI.

### Four-proteome production CLI

profile_cli.py ARCHIVE sq32-ID 4 seq --cores 32. Fresh serial runs
through --stop infer on the shared Threadripper; 32 physical cores
and 128 GiB each. A = e2396f3c, B = 09733aef. Load is host one-minute
average at start. Wall and summed CPU times in seconds; RSS is sampled
process-tree peak GiB. These are not cgroup memory peaks.

| Job | Arm | Load | Total | Search | Total CPU | Search Viterbi CPU | Filter CPU | Expansion Viterbi CPU | RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 101149 | B | 81.3 | 46.82 | 19.93 | 658.46 | 291.92 | 206.03 | 37.63 | 2.267 |
| 101150 | A | 85.3 | 55.48 | 25.83 | 852.77 | 459.55 | 216.05 | 41.84 | 2.180 |
| 101151 | A | 101.2 | 57.22 | 29.19 | 941.60 | 508.36 | 263.55 | 39.09 | 2.158 |
| 101152 | B | 126.8 | 48.37 | 21.78 | 690.24 | 301.83 | 228.59 | 38.21 | 2.116 |
| 101153 | B | 114.2 | 49.97 | 21.02 | 680.40 | 303.23 | 220.04 | 38.42 | 2.177 |
| 101154 | A | 115.6 | 55.82 | 28.15 | 853.25 | 470.55 | 220.73 | 39.77 | 2.137 |

101183 compared to base-4-seq-raw with compare_profiles (require_raw),
panel_check and CLI/resource/build checks. Identical results across all
six: 16 directed searches, 29041192 raw scores, 1315469 hits, 1503542
expansion scores, eight scientific outputs, 35242 groups covering
73266 genes. Median search Viterbi CPU 470.55 to 301.83 s (-35.9%),
search wall 28.15 to 21.02 s (-25.3%), total wall 55.82 to 48.37 s
(-13.4% by medians). Paired B/A wall ratios .8439, .8454, .8952.
Median sampled peak RSS 2.158 to 2.177 GiB (+0.9%); maxima 2.180 and
2.267 GiB. Other workloads, local tests and prefilter times varied.
This is a development comparison, not a significance test, final
scaling panel or comparison with OrthoFinder.

### QfO transfer sample

101155-58 ABBA, sample_search.py ARCHIVE qs32-ID --count 240 --qfo.
Four physical cores and 16 GiB. audit_sample_search.py with the same
--qfo switch (101185) verified 78 directed comparisons, 1701908
candidates and 13492 hits per arm and repetition. Exact ordered
candidates, raw and normalized scores, E-values and retained hits.
Mean Viterbi CPU 24.420 to 16.768 s (-31.3%); paired ratios .677
and .696. Mean CPU across instrumented calls 61.643 to 54.671 s.
Not an end-to-end QfO timing or a new accuracy estimate.

| Run | Arm | Viterbi CPU | Filter CPU | All calls CPU |
| --- | --- | ---: | ---: | ---: |
| qs32-101155 | A | 24.820 | 8.054 | 62.829 |
| qs32-101156 | B | 16.806 | 7.990 | 53.588 |
| qs32-101157 | B | 16.730 | 8.830 | 55.754 |
| qs32-101158 | A | 24.020 | 8.023 | 60.457 |

### Phylogeny readback

101162/63: profile_cli.py ARCHIVE sm32-ID 3 phy --cores 4 with 16 GiB,
native AVX-512. 09733aef MAFFT auto vs base-3-phy-raw, then 4b6aefe3
--gene-strategy retree2 vs protected22-98074. Audit 101184 verified
builds, flags, nonoverlap and compare_profiles (require_raw): each
matched nine comparisons, 1458013 scores, 20495 hits, 113078 expansion
scores and 620 files. panel_check.validate with new-phy, removing
stages_wall_s, matched all 1424 scientific files within each strategy,
including alignments, trees, reconciliation events and pairs. Do not
compare the two strategies' outputs or infer a Phy speedup from one
run each.

## Exact profile expansion experiments (2026-12-22)

Development on the shared local Threadripper. Starting point bands32
(09733aef); no changes to expansion eligibility, profile definition,
alignment bands, score thresholds, clustering or phylogenetic strategy.
The 4-proteome sq32-101152 run spent 16.08 s in profile_expansion
(including clustering), with 3.94 s building profiles and 1.68 s in
expansion Viterbi. Replayed the seed graph with expansion_trial.py
SOURCE REPLAY --cores 32 --workers 32 (4: sq32-101152 / prof33-101225;
8: lean-8-phy-raw / eight33-101226). Use these replays for seed counts
and exact checks, not timings from instrumented Python.

### Center-star alignment and profile column costs

Families below refer to out/orthohmm_phylogeny/candidate_fastas from
base-3-phy-raw, scheduled-4-phy-raw, lean-8-phy-raw and lean-12-phy-raw.
These are saved inputs for microbenchmarks, not new Phy measurements.
pair_trial.py REF.c CAND.c OUT --threads 1 --families DIR --count 180,
gcc -O3 -march=native -fopenmp; 4 alternating pairs of fresh processes.
diagonal_words.tsv includes hashes over inputs, aligned buffers, lengths
and scores (required equal). 101234/35: exploratory 4/8 at count 120,
101236: synthetic stress, before final cleanup. a6932878 (align33)
uses 32 signed word lanes on compatible AVX-512 VBMI CPUs for eligible
full center-star pairs, retrying in wide arithmetic if needed. No MAFFT
changes. Median candidate/reference CPU on the final kernel:
101243/44/45/47 (4/8/3/12) 0.486/0.448/0.463/0.443. No clear gain on
101246, four-thread synthetic stress without --families (0.994 CPU,
1.023 wall). diagonal_words_check.c (101268, flags in header plus -g)
matched scalar scores and all 17892900 trace cells over 1089 cases,
including 543 wide retries; no ASan or UBSan findings.

pssm_trial.py DIR OUT --count 240 --repeats 2 [--reference REF/orthohmm/search/msa_profile.py],
alternating order, one core. 4 then 8 in each pair of jobs, 142816
and 128882 profile columns. Baseline 101230/31 spent 2.943/3.755 s CPU
in center-star alignment, 1.187/1.079 in PSSM, 4.168/4.878 total.
101250/51 align33 vs bands32; 101262/63 cache-only prototype vs
align33; 101264/65 counts33 (0d6f76d8) vs align33 with the same
bounded value-keyed prior cache plus one blocked column histogram.
Kept scalar prior arithmetic to preserve ties. Same alignments and
profile fields. CPU seconds summed over both repeats (nested timers).

| Job | MSA ref / new | PSSM ref / new | Build ref / new |
| --- | ---: | ---: | ---: |
| 101250 | 3.8984 / 1.6353 | 1.6313 / 1.6237 | 5.5784 / 3.3067 |
| 101251 | 3.3574 / 1.7877 | 1.0362 / 1.0334 | 4.4348 / 2.8621 |
| 101262 | 1.7193 / 1.7216 | 1.6532 / 0.9679 | 3.4275 / 2.7438 |
| 101263 | 2.3086 / 2.3349 | 1.3904 / 0.8399 | 3.7597 / 3.2348 |
| 101264 | 1.4867 / 1.458 | 1.2139 / 0.52 | 2.7442 / 2.0209 |
| 101265 | 2.0813 / 2.0995 | 1.2105 / 0.5087 | 3.3459 / 2.6625 |

### Worker overhead

expansion_build_trial.py SOURCE REPLAY OUT BUILD... --cores 32,
fresh processes, listed order then reverse. Measures profile creation
including worker startup, excluding initial database and seed loading.
expansion_builds.tsv: each sample with hashes of seeds and all profile
fields sorted by cluster. One identical result per input. Means below
in arm order; RSS is sampled process-tree sum and may count shared pages
more than once.

| Job | Profiles | Arms | Wall s | CPU s | Peak RSS GiB |
| --- | ---: | --- | ---: | ---: | ---: |
| 101252 | 8294 | bands32 / align33 | 4.621 / 4.18 | 58.672 / 45.833 | 1.402 / 1.379 |
| 101256 | 14475 | align33 / bands32 | 9.135 / 10.061 | 107.514 / 162.922 | 2.361 / 2.3 |
| 101261 | 8294 | align33 / queue33 | 4.974 / 4.251 | 46.055 / 48.063 | 1.387 / 1.381 |
| 101269 | 14475 | counts33 / align33 / queue33 | 6.75 / 6.079 / 5.724 | 75.092 / 89.343 / 89.653 | 2.386 / 2.473 / 2.454 |
| 101276 | 8294 | counts33 / qplus33 / qpacks33 | 3.427 / 3.042 / 1.696 | 31.991 / 31.865 / 27.373 | 1.409 / 1.425 / 1.432 |
| 101277 | 14475 | qpacks33 / qplus33 / counts33 | 3.772 / 5.214 / 5.629 | 63.01 / 68.834 / 69.47 | 2.644 / 2.545 / 2.449 |
| 101283 | 14475 | bands32 / bound33 / qpacks33 | 12.457 / 5.623 / 5.013 | 169.169 / 82.319 / 77.297 | 2.335 / 2.588 / 2.639 |

queue33 / qplus33: completion callbacks instead of repeated wait on
all futures, applied to align33 / counts33, respectively. qpacks33
(789e5282): qplus33 with at most eight small families per submission,
16384 residue budget, larger jobs alone, two submissions per worker
allowed in flight. Faster with some extra worker RSS on 8. Halving
the queue depth (bound33) saved little RSS and took longer. The
callback-only changes were insufficient on their own. 101308 used a
pre-batching import for new tests and failed collection; corrected
in 101313 (940 passed).

### Expansion Viterbi

expansion_score_trial.py SOURCE REF.c CAND.c OUT --cores 32 using
qpacks33 and native kernels from 09733aef and 947c8de1. Long runs
missed the bounded fast planner. Process them in blocks of at most
256, retaining every pair in the original band. 916084/1459858 and
2453485/3293929 candidates belonged to runs over 256. Four alternating
paired calls per phase; every score identical. Mean candidate kernel
wall times 1.351 to 0.554 s (4, 101280), 3.174 to 1.511 s (8, 101309).
No such long runs in the member threshold phase. See expansion_scores.tsv.
Replay score and edge digests matched the corresponding original replays
(5157 and 13529 weighted edges). narrow_stress.py --byte 101310:
28880 exact comparisons. Combined targeted application tests 101314:
1121 passed. Benchmark suite 101328/29: 187 tests, 99 subtests passed
on each build. These are development comparisons, not independent
speed or biological accuracy claims.

### Matched development CLI and output audit

A = bands32 (09733aef), B = expand33 (947c8de1), profile_cli.py ARCHIVE
sq33-ID 4 seq --cores 32. AB BA AB, one fresh output per job through
--stop infer, pinned to 32 distinct physical cores, 128 GiB, shared
Threadripper. expansion_cli.tsv records per-run metrics with initial
one-minute load average and expansion subcalls from the parent trace.
The CLI timer includes inference but not optional exports. RSS is
sampled process-tree peak, not cgroup memory. Nested wall timers must
not be added. Medians of three, with B/A ratios by adjacent pair:

| Metric | A | B | B/A (1, 2, 3) |
| --- | ---: | ---: | ---: |
| cli_wall_s | 51.0395 | 43.4467 | 0.946, 0.853, 0.790 |
| cli_cpu_s | 716.3633 | 625.5717 | 0.917, 0.873, 0.829 |
| cli_rss_gib | 2.1566 | 2.1709 | 1.053, 0.999, 1.003 |
| expansion_wall_s | 16.9933 | 12.4258 | 0.807, 0.731, 0.661 |
| expansion_cpu_s | 131.2154 | 79.2856 | 0.629, 0.606, 0.530 |
| expansion_rss_gib | 1.5239 | 1.6259 | 1.044, 1.073, 1.021 |
| search_wall_s | 21.2489 | 20.6062 | 1.026, 0.970, 0.914 |
| build_wall_s | 4.644 | 1.5905 | 0.437, 0.343, 0.266 |
| viterbi_wall_s | 1.7724 | 0.8992 | 0.544, 0.544, 0.476 |
| viterbi_cpu_s | 38.9219 | 18.5302 | 0.488, 0.479, 0.463 |
| prefilter_wall_s | 1.4196 | 1.3341 | 0.919, 0.940, 0.802 |
| database_wall_s | 0.6535 | 0.6119 | 0.905, 0.936, 0.715 |

Expansion wall -26.9% (14.97-18.84 vs 12.08-12.46 s), CPU -39.6%.
Overall wall -14.9% (45.80-55.00 vs 43.35-43.54 s), CPU -12.7%.
Median expansion peak increased 0.102 GiB (+6.7%); whole-run peak
increased 0.014 GiB (+0.7%). Do not attribute the whole wall delta to
these changes: unrelated activity and test loads varied, including
during the unchanged search. These are instrumented OrthoBench subset
runs, not an independent final panel or a comparison to OrthoFinder.

101321 checked build hashes, command equivalence, CPU count, nonoverlap,
native width, panel_check.validate (new-seq, excluding stages_wall_s)
and compare_profiles with require_raw against base-4-seq-raw for every
run. Identical 16 comparisons, 29041192 candidates and raw scores,
1315469 significant hits, 1503542 expansion scores, 8 scientific
files, 73266 genes, 35242 groups.

101325/26: profile_cli.py ARCHIVE sm33-ID 3 phy --cores 4, 16 GiB.
947c8de1 MAFFT auto vs base-3-phy-raw and e45fa98a --gene-strategy
retree2 vs protected22-98074. 101327 checked each against its own
reference, not against one another: 9 comparisons, 1458013 scores,
20495 hits, 113078 expansion scores, 620 identical files in
compare_profiles, all 1424 files in panel_check (new-phy) including
alignments, gene and species trees, events and ortholog pairs.
Correctness checks only; no timing claims for Phy.

Local clean CPU builds and make test.coverage 101323/24:
2550/2553 unit tests passed, 3 skipped each, 21 integration tests
passed each, 6016/6524 and 6030/6539 lines covered respectively.
The checkout kernels intentionally target the scalar baseline. Skips:
unavailable retained recovery receipts, CUDA and multipair SIMD. The
multipair vs scalar test passed separately against the two native
builds (101334/35).

### Eight-proteome replay and remaining costs

101322 builder_memory.py lean-8-phy-raw memory33-101322 bands32 expand33
--cores 32 (48 GiB). Four fresh ABBA children; seed clustering from
the hits checkpoint, expand_profiles only for time, not the subsequent
Leiden passes. Worker and expansion RSS samplers are independent.
Anonymous memory is sampled from job task memory.stat every ~0.1 s
throughout replay, including preparation. Same complete result as
eight33-101226 after excluding the module digest: 14475 profiles,
3293929 candidate scores, 126670 member scores, 372376 profile hits
and 13529 weighted edges. Arm means: 17.679 to 12.910 s (-27.0%),
293.440 to 195.272 CPU s (-33.5%). Peak anonymous memory 2.230 to
2.392 GiB (+7.2%). Diagnostic only; not whole-pipeline memory.

| Arm | Wall s | CPU s | Expansion RSS GiB | Workers s | Workers RSS GiB | Anon GiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 17.787917 | 291.882629 | 2.717979 | 7.608821 | 2.722374 | 2.226563 |
| B | 12.746585 | 195.737394 | 2.909851 | 4.443437 | 2.921570 | 2.372124 |
| B | 13.072998 | 194.807281 | 2.835819 | 4.632753 | 2.835819 | 2.411804 |
| A | 17.570929 | 294.998333 | 2.769825 | 7.506307 | 2.784473 | 2.234047 |

After the six comparisons, added wall timers around expand_profiles
and execute_leiden in profile_cli.py. Repeated B once with the same
4-proteome command (post33-101330). Not pooled: new timers and not
paired. CLI 50.105 s; expansion stage 15.178 s, including 7.289 s in
expand_profiles and 3.637 + 3.770 s (48.8%) in the two following
execute_leiden calls. The first two calls (3.590 + 4.067) belong to
the earlier clustering stage. Read these in order in the parent trace,
not from the total for all four. Do not drop any pass without verifying
identical partitions and graph updates. Audit 101331 reproduced the
same 16 comparisons and scientific files. Updated benchmark suite
101332/33 passed on both builds (187 tests and 99 subtests each).

## Exact Leiden clustering (2026-12-22)

Hypothesis: native build choices dominate repeated optimization, with
additional avoidable endpoint conversion at the Python igraph boundary.
Keep all four high-sensitivity CPM passes in order; no component splits,
warm starts, early convergence or iteration changes. In particular the
third graph replaces singleton edges with profile edges and cannot use
the second partition as its result.

### Builds and controls

A: 947c8de1 (expand33) and the installed Linux PyPI leidenalg 0.11.0.
B: 099b4f7a (view34) with the release wheel built using e5c44d89;
the latter adds the build helper, docs and tests, not inference changes.
Both Python igraph and its C core reported 1.0.0; Python 3.10. The
three native search kernels had identical digests across application
builds. Stock and local release _c_leiden.abi3.so SHA256 respectively:

- cd22f76ac006ec5273b8177f0f1326019c0e750450114f727f552bce9e44bc7d
- 194d0b064503655b77cd8eb18c183807371a1efbbe650dc86493f6c22ad44c36

Build B with python scripts/build_leiden_wheel.py --jobs 12 in an
isolated Linux build environment (101746: GCC/G++ 13.3.0, CMake 3.31.10,
CMAKE_GENERATOR=Ninja); install the resulting wheel with pip --no-deps
--target DIR and prepend DIR to PYTHONPATH for this arm only. Helper
pins three source archive digests, links the two native libraries
statically with CMake Release, no fast math. No copies of upstream
libraries in Git. Original pilot used a full libleidenalg git history
(101714/16); shallow tag failed version detection (101715). The helper
uses the commit archive's exported version instead. Rebuilt extension
matched pilot byte for byte. These controls test complete builds, not
the effect of any one compiler flag. Stock packages may differ elsewhere.

Initial check 101719/20: identical application with stock then local
release, 14.111 to 5.484 s across four calls. Not pooled with the later
paired trials. 101727/28/31: on leiden-97511 timing graph construction
from the same ordered arrays, int64 casting or passing the complete
two-column memoryview did not clearly help. Zipping iterators over
one-dimensional native integer memoryviews avoided the temporary matrix
and NumPy scalars (~0.12 vs 0.45 s process time, 101731); zipping full
Python lists added allocation. Kept views over the original numeric
columns, with length/shape checks and non-native endpoint fallback.
Passing a float64 view preserves weight order.

### Isolated single-graph checks

leiden_replays.tsv: leiden_trial.py --trial BUILD/orthohmm/externals.py
GRAPH OUT with pinned physical core, 6 GiB, one thread. GRAPH:
leiden-97511 (8) or leiden-97507 (12) as prepared by leiden_trial.py
from the corresponding OrthoBench checkpoint. Times include the first
igraph/leidenalg imports, clustering and cluster file output. Peak
is process VmHWM, not whole-pipeline memory. Every file matched its
reference partition hash. g34 are exploratory single runs, excluded.
Other groups use two fresh children per arm; means in seconds:

| Series | Proteomes | Change | Old | New | New / old |
| --- | ---: | --- | ---: | ---: | ---: |
| big34 | 8 | Both | 11.8373 | 3.3754 | 0.285 |
| big34 | 12 | Both | 24.1786 | 6.0214 | 0.249 |
| stream34 | 8 | Loader with release | 2.8568 | 2.4595 | 0.861 |
| stream34 | 12 | Loader with release | 5.8706 | 4.814 | 0.820 |
| stock34 | 8 | Loader with stock | 10.2127 | 9.8219 | 0.962 |

These are initial graphs (595751 / 1803122 edges), not 8/12-proteome
CLI comparisons. Median of two peaks fell 457336 to 407356 KiB for 12
in big34. The small stock34 difference is not a general speed claim.
Do not combine nonconcurrent series into an additive cost model.

### Four-proteome CLI

leiden_cli.tsv: profile_cli.py ARCHIVE sq34-ID 4 seq --cores 32,
fresh directories, canonical order, through --stop infer on the shared
Threadripper; 32 physical cores, 128 GiB. Initial one-minute load average
43.5-55.0; other activity including tests on the host. 101747-52 AB BA
AB, sequential. Three per arm; medians and adjacent paired B/A ratios.
Leiden totals are per-run sums of the first two calls in clustering and
last two in profile_expansion. They are nested, not additional time.

| Metric | A | B | Paired B/A |
| --- | ---: | ---: | ---: |
| cli_wall_s | 39.9420 | 30.7017 | 0.789, 0.758, 0.783 |
| cli_cpu_s | 586.8357 | 577.0067 | 0.979, 0.985, 0.983 |
| peak_process_tree_rss_gib | 2.2107 | 2.2120 | 1.051, 0.999, 0.999 |
| clustering_stage_s | 6.1285 | 1.9751 | 0.322, 0.320, 0.348 |
| expansion_stage_s | 11.6924 | 6.6090 | 0.550, 0.585, 0.611 |
| search_s | 18.8279 | 18.4928 | 1.056, 0.974, 0.982 |
| pass1_s | 2.9581 | 0.9945 | 0.336, 0.334, 0.366 |
| pass2_s | 2.8770 | 0.6587 | 0.228, 0.228, 0.244 |
| pass3_s | 3.3014 | 0.7511 | 0.220, 0.228, 0.264 |
| pass4_s | 3.3958 | 0.7396 | 0.213, 0.222, 0.253 |
| leiden_total_s | 12.5213 | 3.1476 | 0.247, 0.251, 0.283 |

All Leiden calls combined -74.9% (11.58-12.64 vs 3.13-3.27 s), Seq
wall -23.1% (39.20-41.03 vs 30.29-32.39). Smaller aggregate CPU change
(-1.7%) is consistent with serial clustering between parallel stages.
Median sampled process-tree RSS +0.06%. Search now takes about 18.5 s
and remains the largest stage. Development timings only, not a frozen
comparison against OrthoFinder or a measure of full Phy speed.

101769 verified manifests, CPU allocations, settings, non-overlap,
panel_check.validate new-seq and compare_profiles --require-raw vs
base-4-seq-raw: every run matched on 16 directed comparisons, 29041192
candidate and raw scores, 1315469 significant hits, 1503542 expansion
scores, 73266 genes, 35242 groups and 8 files. 101782 compared all
runs including pilot vs sq34-101747 with --require-raw --require-leiden:
same name table, source IDs, target IDs, weights, settings and exact
cluster file at each pass (79054, 110023, 83679, 111201 edges).
Verified the native extension digest from each trace.

101774-76 leiden_stress.py: A, stock with new loader, release with new
loader (Phy branch). Same ordered partition digest across 240 cases,
including loops, ties, isolated vertices, empty graphs, auto and fixed
resolution and three seeds. SHA256
9c14bf8b9a5bd567cc017be1d44d9010c6ab9e270d90ba0d7e5713dc4ed3bf03.
Research suite 101778/97/98: 189 tests and 99 subtests passed each.

### Phy readback and tests

101766/67 profile_cli.py ARCHIVE sm34-ID 3 phy --cores 4 (16 GiB)
with release, e5c44d89 MAFFT auto vs base-3-phy-raw, then 2839892a
--gene-strategy retree2 vs protected22-98074. Audit 101768 matched
each to its own original strategy: 1458013 raw scores, 20495 hits,
113078 expansion scores and all 1424 scientific files in panel_check
(new-phy, excluding stages_wall_s), including alignments, species and
gene trees, reconciliation outcomes and ortholog pairs. No inference
about runtime from these two correctness runs.

Clean make test.coverage CPU checkouts 101755 (e5c44d89, stock)
and 101756 (2839892a, release): 2562/2565 unit and 21/21 integration
tests passed; 6027/6531 and 6041/6546 lines covered. Three skips
each for missing retained receipts, SIMD on the scalar checkout build
and CUDA. Diagnostic CLI runs above used the native search kernels.
For future frozen timings record which Leiden binary is in use; the
version string alone cannot distinguish these configurations.

## Four-way timing panel dispatch (2026-12-22)

Started the requested 36 measurements. This is a dispatch record, not
a completed comparison. Frozen research c86e4b8f in head35/research,
application e5c44d89 from a clean detached worktree, native build via
setup.py build_py --build-lib head35/new. Added the 101746 release
Leiden wheel with pip --no-index --no-deps --target head35/new.
All CPU search kernels match view34, width 64 verified (reference 8).
OrthoFinder --version v3.1.5. Local workflow suite 193 passed and 99
subtests passed. All following paths are relative to speed_20261221.

    export PYTHONPATH="$PWD/head35/research"
    TOOLS="$PYTHONPATH/benchmark_tools/speed_campaign"
    python "$TOOLS/panel_queue.py" prepare head35/panel "$ARCHIVE" base head35/new "$OF" --head-to-head --references .
    python "$TOOLS/panel_queue.py" dispatch head35/panel
    python "$TOOLS/panel_queue.py" dispatch head35/panel --submit

Freeze SHA256 a42b5fcfedfd5ba7d7b9b68aaf58e66b5049d3401496bda7f28007b4e73ba8f7.
Pre-optimization canonical references (376c0a70, MAFFT auto) checked
before dispatch. Seq seed counts 35242/58278/62885; Phy final counts
35560/56918/59770. The four-proteome seeds match base-4-seq-raw
exactly. Each run has a fresh directory, no scientific cache, 32
physical cores, 128 GiB and a single job dependency chain. All 36
receipts have the same freeze. new = OrthoHMM2; of = OrthoFinder.

| Block | Proteomes | Methods and Slurm jobs in launch order |
| --- | ---: | --- |
| 1 | 4 | new-seq 101903, of-seq 101904, new-phy 101905, of-phy 101906 |
| 1 | 8 | of-seq 101907, of-phy 101908, new-seq 101909, new-phy 101910 |
| 1 | 12 | of-phy 101911, new-phy 101912, of-seq 101913, new-seq 101914 |
| 2 | 8 | of-phy 101915, new-phy 101916, of-seq 101917, new-seq 101918 |
| 2 | 12 | new-phy 101919, new-seq 101920, of-phy 101921, of-seq 101922 |
| 2 | 4 | of-seq 101923, of-phy 101924, new-seq 101925, new-phy 101926 |
| 3 | 12 | new-seq 101927, of-seq 101928, new-phy 101929, of-phy 101930 |
| 3 | 4 | of-phy 101931, new-phy 101932, of-seq 101933, new-seq 101934 |
| 3 | 8 | new-phy 101935, new-seq 101936, of-phy 101937, of-seq 101938 |

101903 passed validation and the baseline comparison (eight identical
scientific files). Do not report single runs as speed estimates.
101939 follows successful completion of 101938, running
panel_design.py --summarize ARCHIVE ROOT, stdout to
head35/panel/report-101939.json and stderr to jobs/101939.log.
Require successful job exit and JSON with three sizes, four methods
and all three blocks before interpreting. Inspect every stability.json
and the readback for prediction drift, including differences that do
not affect membership. If a job fails, review jobs/JOB.log and native.log
and preserve the ledger; after dependent jobs are terminal, use the
explicit retry procedure from the frozen checkout and submit a new
readback after the last successful dependency.

## Independent transfer diagnostics (2026-12-22)

Dispatch only, not a claim of equivalence. Timing jobs 101903-07 completed;
four-proteome 101905 Phy reported no differences across 20,174 scientific
files and 35,560 groups. The 8- and 12-proteome comparisons are pending.
Do not count the external diagnostics below as timing observations.

Frozen research e366d8b9 at head35/research36; use the same head35/panel
freeze as above. The old and new production builds are 376c0a70 (stock
Leiden cd22f76a) and e5c44d89 (release Leiden 194d0b06). No experimental
alignment strategy. Each pair runs from FASTAs in two fresh directories,
not from archived hits or candidate families. Verified input inventories
and checksums against the three original phylogeny provenance manifests.
The comparison is between builds under canonical ordering, not against
historical publication scores that may have used different settings.

From WORK with PYTHONPATH set to head35/research36 (absolute), TOOLS set
to its benchmark_tools/speed_campaign, and ROOT set to head35/verify36:

    python "$TOOLS/transfer_stability.py" prepare "$ROOT" PANEL_SHA head35/panel/freeze.json
    python "$TOOLS/transfer_stability.py" run "$ROOT" TRANSFER_SHA DATASET MODE
    python "$TOOLS/transfer_stability.py" summarize "$ROOT" TRANSFER_SHA

PANEL_SHA a42b5fcfedfd5ba7d7b9b68aaf58e66b5049d3401496bda7f28007b4e73ba8f7.
TRANSFER_SHA b4ffc5455762b777eb94103414fcb453561c47c18b2836bc9fe32ab019527350.
Use the digest printed by prepare for a new destination. 196 local
research tests passed with head35/new before submission.

| Dataset | Proteomes | Proteins | Seq pair | Phy pair |
| --- | ---: | ---: | ---: | ---: |
| ygob | 16 | 83,404 | 102107 | 102108 |
| three | 12 | 443,217 | 102109 | 102110 |
| qfo | 78 | 984,137 | 102111 | 102112 |

Verified Slurm dependencies: all jobs require afterok:101939. From
102108 onward also require afterany on the preceding job so an error
cannot suppress independent evidence. Each paired job uses one task on
bizon, 32 physical cores, 128 GiB, 24 h (48 h for QfO). 102113 rereads
all six pairs on two cores with 64 GiB, stdout report-102113.json. Require
successful exits, passed=true, all comparisons and no differences. Review
timing stability separately: a successful timing audit can report drift.
Inspect jobs/JOB.err and DATASET-MODE/ARM/native.log for failures.
Preserve failed directories and use a new root for retries; do not reuse
partial runs. If 101939 is replaced, check all descendants are terminal
and rebind the chain to the new audit before submitting.

Require exact candidates, raw scores, normalized scores, E-values, hit
sets, profile expansion, all four ordered Leiden graphs and partitions,
membership and scientific files. Phy includes alignments, gene and
species trees, events and ortholog pairs. Elapsed times, paths and
provenance metadata are not scientific output. Any discrepancy needs
investigation before reusing earlier accuracy estimates.
