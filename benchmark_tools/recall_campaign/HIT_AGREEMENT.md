# R944. Exact agreement for secondary hits, including nonleaders

After R769b, R771, R836, R889b and R893. All those measurements
stand. This is a numerical consistency check on the input to
family recovery. No new biological inference or control selection.
Do not change the application or the ranking inside a running
experiment. Do not call an additional check a cure for the observed
execution failures. Never overwrite an input or waive a mismatch.

In f9409c9d both implementations detect differences on a repeated
winning directed pair. The sparse scan compares with the current
winner; the small-input path checks the final winning target. A
repeated nonwinner can disagree silently, or a different value can
overtake a former leader without the sparse check noticing. Two
scores can affect the runner-up margin. A raw hit in the reverse
direction is not a repetition. Nonpositive or self hits, which are
never ranked, are out of scope. Preserve input-order tie breaking.

## R945. Census

Reconstruct the R771 input with the f9409c9d release01 reader,
including every archived R769b supplemental hit. Require exact
source checks and output fingerprints. Check each positive nonself
repeat for equal scores independently of ranking. Count how many
in that specific successful computation were or were not leaders
on entry to the supplemental pass. Split the latter by ties for best,
runner-up or below runner-up. This is a count of positions, **not**
a rate of disagreements, false calls or errors. Classify R889b
separately. Never supply inconsistent scores to production inference.

## R946. Hardening and cost

Test a proposed additional exact equality check in the application
source tree independently of the frozen copies. Duplicates must
not be used as extra competitors. Keep first occurrence order and
unchanged scores in the ranking. Require both dense and sparse
implementations to reject different positive scores for a directed
pair regardless of the winner, order or batch. Compare valid and
invalid examples with independent code, including simulated ties,
a later promotion, two nonleaders, unequal reverse scores, ignored
self hits, empty inputs and read-only arrays. Use a sparse linear
scan without a genes-by-genes array or a general sort on large
inputs. No new configuration, score tolerance, dependency or changes
outside the ranking check and its tests and documentation.

On the successful QfO R769b arrays require R771 equality for all
four output arrays and unchanged inputs throughout. Load the
original and proposed implementations in the same process, warm
each once to exclude JIT startup, alternate order by block for
four paired comparisons on identical inputs. Record wall, process
CPU and peak process RSS (cumulative in that interpreter, not
independent arm peaks). Include an illustrative compact case; only
call the compact implementation on the defined bounded inputs.
Measure in-memory ranking, not file verification or output hashes.
Report both absolute and paired differences; these are not new
pipeline runtimes. A median QfO CPU increase over 1% of the
**entire** archived R144 CPU or over 10% of warmed ranking itself
requires investigating alternatives before retaining a change.
Distinguish compile time from warmed work. Consider incremental
memory with respect to the actual peak of the pipeline.

## R947. Decision

Require every block, the original group-aware input, unchanged
control and reference digests, unit tests, numerical parity and
the documented counterexamples. Compare against archived costs
only for scale, never divide across cohorts to estimate speedup.
No claim that unknown mismatches can now be detected (a unique
hit cannot be checked by repetition). R138 and release01 remain the
reported configurations, even on success. If validated, retain
only an integrity guard in software; no change in scientific
parameters. Keep an independent record of unsuccessful variants.

Slurm: R945 and R946 each one physical core on the shared host,
12 GiB, up to 90 minutes, at least 200 GiB disk available. Less
than 256 MiB new storage expected. One-process R947 uses only the
compact summaries. Keep the primary R541 / R614 chain intact.
