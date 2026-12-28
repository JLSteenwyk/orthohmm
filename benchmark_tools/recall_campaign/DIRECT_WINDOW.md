# R1008. Paired timing with recovery and OrthoFinder in the same window

## Scope and motivation

R178b includes OrthoFinder but its OrthoHMM2 measurements have no
recovery. R179 includes recovery but no OrthoFinder. The control
time ranges do not overlap between windows (R713). Neither study can
supply the missing within-block ratio. Reuse the biological scores
and the full 4, 8 and 12 proteome studies unchanged. Do not divide
across studies or replace unfavorable observations. This additional
small-input timing experiment is not a repeat of the accuracy panel.

Four proteomes are the smallest existing nested set and where the
R179 Seq overhead exceeded its objective. This is a selected, known
input, **not** evidence for larger sizes. Compare R138 (967f2b39)
with recovery, Seq and Phy, against OrthoFinder 3.1.5 stopping at
MCL and with full phylogenetic inference. Do not substitute the
later releases; R541, R614 and R962 remain separate. Ask whether
the two recovery modes retain their relative timing advantage or
disadvantage versus the corresponding competitor on this input.
The difference in absolute times from earlier work is not a target.

## R1009. Four complete balanced blocks

Use the same four-proteome manifests (73,266 proteins), frozen
production commands, input staging, monitor and measurement boundary
as R179 and R178b. One Slurm allocation per run on the shared local
Threadripper. 32 physical cores, 128 GiB, one process before launching
the child. Require the current R138 and OrthoFinder software hashes,
empty private work, cache and temporary directories, and a new input
copy for each run. No reuse of predictions, alignments or trees.
Time startup through required inference, not staging, validation or
optional sequence exports. Retain the original thread settings per
method. Do not run GNU time outside these monitors. Maintain the
common production lock and sequential afterok dependencies starting
only after R962 and its predecessors. Do not interrupt outside work
or exclude busy periods. Retain the one-second CPU, sibling and
memory traces, clocks, log and environment metadata.

The design extends the four-treatment Williams square used in the
earlier comparison to all four rows. The schedule is fixed before
any launch. The two modes of each program are different treatments.

| Block | First | Second | Third | Fourth |
|---|---|---|---|---|
| A | OrthoHMM2-Seq | OrthoFinder-Seq | OrthoHMM2-Phy | OrthoFinder-Phy |
| B | OrthoFinder-Seq | OrthoFinder-Phy | OrthoHMM2-Seq | OrthoHMM2-Phy |
| C | OrthoFinder-Phy | OrthoHMM2-Phy | OrthoFinder-Seq | OrthoHMM2-Seq |
| D | OrthoHMM2-Phy | OrthoHMM2-Seq | OrthoFinder-Phy | OrthoFinder-Seq |

Require 200 GiB free before this series and 190 GiB per launch,
retaining the 180 GiB production floor. Based on the existing 4-way
runs (including 596 MiB full OrthoFinder), allow 10 GiB additional
storage, retain all products. Limit each to 3 hours, one at a time.
If any run fails, stop the chain, retain the attempt and diagnose.
Replace only objectively invalid runs with new IDs in the same
position before continuing. Eligibility requires successful exit,
valid resources, identical inputs, settings, software and complete
outputs. Do not filter on speed, busy cores, relative ranking, memory
or scientific agreement. Flag any biological discrepancy and withhold
claims of output equivalence. If the design cannot be completed,
report only individual measurements, no incomplete block summaries.

## R1010. Receipt audit

Reread every launch, resource trace, measurement, manifest and product
from disk; bind the inputs to the previous controls and verify the
order. For OrthoHMM2 check membership, hits, graph, pair, tree, event
and intermediate products against R179. For OrthoFinder distinguish
MCL and final partitions, raw pair and tree hashes from unordered
native pair sets and rooted topology. Compare all four replicates and
the earlier canonical references. Investigate disagreements, no
exclusion on output order. Use one CPU, 12 GiB, one hour for readback.

## R1011. Analysis without cross-window ratios

For wall time, CPU time, peak task memory, peak anonymous memory
and sampled RSS give medians, full ranges and unscaled median absolute
deviations. Preserve CPU utilization, competing busy cores and busy
siblings per run. Compute ratios **within block**, OrthoFinder divided
by OrthoHMM2: Seq over Seq and Phy over Phy, plus full OrthoFinder
over OrthoHMM2-Seq. A ratio greater than one means the corresponding
OrthoHMM2 denominator is lower. Report the four ratios, median,
range, median absolute deviation and direction counts, even when
differences are small or contrary to expectations. Different stage
clocks have different meanings. Do not equate cumulative OrthoFinder
timestamps with isolated stage times. No significance, scalability or
general superiority claims from four blocks on one shared machine.
