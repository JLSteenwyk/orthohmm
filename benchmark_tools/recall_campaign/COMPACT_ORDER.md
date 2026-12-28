# R983. Compact order costs

R946 and R957 verified identical ranks and caught all twelve numerical
contradictions. Median additional warmed ranking CPU cost fell from
0.340 to 0.244 s on the four-proteome input and from 1.807 to
1.460 s on QfO in separate comparisons. The latter is <0.001% of
total R144 CPU, but still 14% of that ranking step in its comparison.
Neither comparison establishes the difference between the two new
methods. Keep the R957 prior-offset sparse method: one 4-byte index
per target for this input, versus 12 bytes (int32 and float64) in
R946; use 64-bit indices if necessary. The extra lookup occurs only
on repeats. Unlike R946 it does not need to store any candidate
scores again. Follow through with independent numerical checks.

## R984 and R985

Only the compact sort remains in question. Hypothesis: sorting keys
directly, or requesting a stable sort, avoids much of the compact
overhead (over 3x warmed rank CPU for R957 vs the incomplete check).
Compare the **full** in-memory ranking with R957-order, stable sort
of the same packed pairs, and sorting a packed triple of query,
target and original index. Preserve actual ranking order in all
three. At most 2^20 genes and 2^23 hits fit a signed int64 with 23
bits for the row. Fall back to the ordinary pair sort outside these
bounds. Always verify repeated coordinates exactly, including across
batches and in the absence of a winning hit.

Use R957 implementation 45da20b4 with the same exact OB4 input and
rank reference as R946. Exercise duplicates and altered nonleaders,
ties, gaps, degenerate sizes and the overflow guard separately. After
one untimed warmup per implementation, time each of the six possible
orders once, no stopping for intermediate differences. Require ranks,
scores and inputs to match bit for bit. Record wall time, CPU and
process peak (cumulative, not arm-specific) for all 18 measurements.
Use paired median warm CPU savings vs R957. To justify a single line
change require a saving of 0.03 seconds and 10% or more. To justify
a second packed-key path require >=0.10 s and >=30% relative to R957
and >=0.05 s beyond stable if that qualifies. No choosing by biological
outcomes. Otherwise retain R957.

## R986 and R987 if a new variant qualifies

Repeat the entire R946 paired comparison (both datasets, fresh
receipt, hashes pinned) on the proposed code. Require the same
fingerprints for every arm/block and every challenge. Investigate
if the compact change fails to reduce median paired extra CPU
from R957 by the corresponding absolute amount, or if the unchanged
sparse check adds more than 1% of R144 CPU. Prefer R957 if the
benefit fails to replicate. This is the last component comparison,
not a pipeline timing. R959-62 are still required. Always report
absolute and relative costs and do not assume these timings transfer.

R984 and R986 use separate one-core Slurm processes with release01,
12 GiB and 90 min, 200 GiB free, <20 MiB outputs. R985 and R987
read compact tables. Do not reuse a run ID for a retry.
