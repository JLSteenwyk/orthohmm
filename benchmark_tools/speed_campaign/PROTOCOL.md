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
