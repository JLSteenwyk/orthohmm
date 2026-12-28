# R968. Why do some differences survive the two label switches?

Post hoc study of representation, after R898. Five pair differences
remain in two cases for Phy control (T) and Phy with recovery (RT).
In both, R897 reports different unrooted topologies even though the
alignment fingerprints agree after ignoring order and identifiers.
Across 80 matched vs gene-renamed histories, three cases differed in
unrooted topology in each arm, none in the unordered alignments.
No truth or candidate accuracy criterion is used to decide which
trees to examine. R138 and all scientific decisions remain fixed.

### R969: alignment row order or token identity?

Include **every** gene-renaming comparison with a changed unrooted
tree in either arm, including instances without residual differences.
Require exact identity of candidate sets, guide topology and aligned
sequences mapped back to the original names, including the sequence
of gap columns, or fail the isolation check. Enumerate every changed
family by its membership set, not file number. Verify the archive
against R783 and R897. Count all eligible input cases and unrooted
trees separately; do not count the two arms as independent samples.

For each such family, rerun the pinned single-threaded FastTree
with -lg, presenting exactly the aligned sequences. Cross the row
order (matched vs gene-renamed) with the assignment of the anonymous
tokens to those rows (matched vs gene-renamed). Keep each protein's
aligned sequence and decode the tree using the actual assignments.
Compare the unrooted nontrivial bipartitions, not Newick order, lengths
or support. Require the two original combinations to reproduce their
respective observed topologies. Compare each crossover with *both*,
including neither. Do not select a preferred presentation by score.

### R970 and R971: test the effect on full output

For all cases selected by unrooted disagreement, run both directions
with both Phy settings. Reuse the R896 T (control) and RT (recovery)
switches. In addition, change only the row order given to FastTree
on the discordant gene families to the order of the other convention.
Use each run's own MAFFT results and retain its own assignment of
anonymous tokens, including the order within individual sequences.
Do not change species tree inputs or substitute completed trees.
Use the pinned R724 software, full independent CLI invocation and
fresh folders, no scientific caches. Compare the resulting products
to the previous T or RT, the native and opposite sham in R897.
Check that hits, graph, candidate sets, guide topology and aligned
residues match. Check each tree intervention against R969. No
requirement that trees should now agree. Record residual, resolved
and introduced differences, retaining any conflicts or exclusions.
Use restored labels for correctness checks only after inference.

### R972: scope

Audit contributions to the original residuals in both directions.
Report reference-true and reference-false changes separately and
effects on precision, recall and F1. Limit to the targeted repeats
and existing R898 records for untouched cases. Separate actual new
CLI evidence from unchanged earlier checks. Treat each case only
once per contrast. Not a new robustness sample or a scientific
selection, an argument for changing a default, a guarantee of name
invariance or a general statement about tree inference software.
Retain the previous execution failures on unrelated inputs.

R969/R971 one Slurm CPU, 8 GiB and 45 min; R970 4 physical CPUs,
8 GiB and 90 min. R972 compact tables. Budget <1 GiB, require 200
GiB free (also the R782 minimum for each command). Keep inventories,
logs and verification failures. No raw sequences in the repository.
Do not alter R895..898 or their dependencies until final readback.
