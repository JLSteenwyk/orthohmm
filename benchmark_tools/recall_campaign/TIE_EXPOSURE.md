# R895. Which name-dependent decisions move calls?

Post-selection mechanism test, not training or a new method. The
R784 and R888 tables were inspected. This test must never promote a
parameter or change a claim of external confirmation. Do not use
the reserve seeds or score a third convention for preference.

## Design

Use the *same* 80 regenerations (70 main, 10 extra) and the
registered reversible matched/genes maps only. In each direction
run a native sham and interventions with all other settings fixed:

| Package and output | R | T | RT |
| --- | --- | --- | --- |
| Seq with recovery | yes | - | - |
| Phy control | - | yes | - |
| Phy with recovery | yes | yes | yes |

R: change only the third representative's cutoff tie (or other
slots sharing that cutoff). Compute the ordinary selection on the
same family labels and lengths in the opposite gene-ID order.
Retain the original order for shared selections; fill only vacated
slots. Check the equal length distance, taxon mask and family of
every replacement. Preserve all downstream tie rules.

T: give the *same* physical tips the other set of names only during
minimum duplication/loss rooting. Return the original names before
reconciliation. Reversible bijection, fixed topology, taxon mapping,
guide, support and positions. For unchanged inputs, a differing
split must be tied in the first two objective terms. Do not change
gene order at alignment, midpoint rooting, guide inference, or the
choice of recovery constraints. Verify the actual minimum-score
inputs in unit tests. Never alter stored or reference files.

RT: both switches. Treat each intervention as a challenge, not a
prescription to use a particular orientation. The natural and
reverse directions need not give symmetric results because the
rest of the pipeline is held fixed in the local naming scheme.

## Evidence

R896: 8 cells in each direction, 1,280 fresh installed commands.
R897: cross-check every sham against R783, inputs, all hit and
edge fingerprints, intervened boundary, roots, actual scientific
products and canonical set counts against the original maps.
Require that R alone does not change any output upstream of final
recovery, T does not change any upstream of the rooting step, and
that no references inform any switch. Preserve failures. Separate
reruns of unchanged settings from counterfactuals. R898: report
changes in predictions and full symmetric differences relative to
the original **and** opposite label's sham. Count complete matches,
improvements, new discrepancies and residuals separately. Tabulate
phenotypic effects by condition and independent seed. Do not
collapse across directions, controls vs recovery, or the two
panels. Paired precision, recall and F1 are checks only. Do not
choose a winner or use reference labels to break an actual tie.
These experiments cannot alone attribute residuals or compare
speeds. Stop on reproducibility failure and preserve every attempt.

R724 clean Python on the local shared host, 4 physical cores per
command, sequential within each Slurm task; no timing claim. Allow
5 GiB total for new files (R782-p0: 249 MiB). Preserve 220 GiB
free for ongoing studies. Same general precautions as R780.
