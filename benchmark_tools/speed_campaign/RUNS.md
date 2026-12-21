# Diagnostic log

This is development work. No entry below is a final runtime comparison.
Keep raw outputs outside Git. Application and archive point to separate
worktrees of JLSteenwyk/orthohmm. The scripts here are research-only.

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
