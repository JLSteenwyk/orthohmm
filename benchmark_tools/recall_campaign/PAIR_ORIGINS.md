# R1018. Which reported pairs were in a gene tree together?

The earlier R699/R700 joint tables separate native calls from
cross-family additions. They do not distinguish two ways to receive
a high-confidence native call. OrthoHMM2-Phy can bypass tree inference
for a candidate containing one copy per species. It also assigns high
confidence at a speciation node in a reconciled tree. Conversely,
medium confidence can describe either a non-overlap mapping conflict
on a tree or a cross-family addition. Confidence is neither a
probability nor a provenance field.

The settings, predictions, earlier scores and unstratified family
counts are known. This is a retrospective explanation, not an
independent validation, optimization screen or change in the scoring
rule. Do not drop predictions, select a threshold, use fresh seeds
or compare subset scores against the ten-method panel.

## R1019. Split the two types of high-confidence calls

Use the same native Phy pairs, membership, candidate, event and
confidence files from the canonical control and the frozen recovery
build on QfO and the 70 + 10 post-lock simulations (R699/R700).
OrthoBench, YGOB and Three Kingdoms compare **groups**, not these
pairs. Do not conflate their group scores with a pair evidence class.

1. Require the same expanded candidates in both arms, the previous
   pair and confidence digests, intact membership of all candidate
   sets, and the recorded input inventories.
2. Classify each candidate from the gene to species mapping alone.
   At least two species and a repeated species require a gene tree.
   Check the exact set against the recorded reconciliation nodes.
   Check each recorded leaf set and all reported family totals.
3. Assign each reported pair to just one category: tree speciation
   (high), tree mapping conflict (medium), no-tree single-copy
   (high), joined complementary families (medium), or rejoined
   isolated copies (medium). Calls between candidates must use the
   recovery record. Within-candidate pairs must not use that record.
   Count every pair without a joint gene tree, not only joins.
4. Independently reconstruct **every** within-candidate pair from
   descendant sets, overlap, event type, and final group membership.
   Verify medium/high status and sets, not just their totals. Require
   every single-copy bypass pair to survive in both arms, and no
   calls from candidates containing only one species.
5. Tabulate the joint change in class in each direction, including
   omissions, conditional on at least one prediction. Use the paired
   simulation labels and each of the three QfO references separately,
   with the previous VGNC exclusion rule. Retain unlabelled calls.
   Keep only compact counts and fingerprints in Git.

Run separate one-core Slurm readbacks on QfO (32 GiB) and the two
simulation panels (8 GiB each), two hours per task, at least 200 GiB
free, no new inference or use for timing. Do not share scratch paths
with production. Expected new output below 10 MiB.

## R1020. Arithmetic and interpretation

Collapse tree speciation and single-copy bypass together and require
the R699 and R700 transition tables after summing over direct-hit
direction. Require matching QfO prediction counts for all three
references, agreement of cross-source counts with their evidence
records, and stable single-copy decisions. Report predictions, TP,
FP and unlabelled counts per route and the share without a joint
gene tree, including within the high-confidence subset.

In simulations pool counts within each design condition and arm
separately. Retain case-level records. These are descriptive pooled
fractions, not the manuscript's seed-averaged performance scores.
For QfO use raw counts only; a low fraction with a label is not
low precision. Do not average or add labels across its overlapping
references. Do not treat confidence as calibrated or differences
among strata as the effect of running or omitting gene trees.
