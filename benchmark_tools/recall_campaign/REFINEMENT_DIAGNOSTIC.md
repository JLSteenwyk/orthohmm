# R785. Disentangle input size and the refinement switch

This is a **post hoc mechanism check** on the existing R702 artificial
histories. R704 results and R706 parts 0-4 have been seen. The 49-to-50
contrast changes the species sample, upstream evidence, which refinement
branch is taken, and potentially numerous trees. These are not separate
randomized effects. Do not select parameters or evaluate a new predictor
here. The prior full-production R702 protocol and outcomes remain intact.

## Paired replay

Use all 32 R704 cases (eight histories, 48 to 51 taxa). On each,
restore the exact e5c44d89 directed-hit checkpoint and weighted graph.
Match the graph and checkpoint across the four application arms,
including gene order. Re-run the last CPM partition with its original
0.1 resolution and seed 4. For the same inputs to refinement, evaluate:

1. The unmodified branch (must reproduce the original Seq partition
   and Phy candidate families).
2. The ordinary, full-hit branch.
3. The graph-only broad branch.
4. The graph-only broad branch without the large-copy split, retaining
   the medium-copy rules. This is a mechanism deletion control, not
   a proposed configuration.

The production switch is at 50 taxa. Choose the two existing paths by
setting the internal dispatch bound above or below **all** observed
sizes and supplying the corresponding hit inputs. Check the unchanged
run against the matching forced path. Record eligible copy splits.
Apply the original satellite_v2 expansion unchanged in each case.
Compare the stored control and recovery candidates without counting a
candidate as a called ortholog. Require original final memberships,
candidate membership and provenance on the production branch. No
tree or recovery comparison uses hypothetical pairs as predictions.

## What to count

Project every partition onto the same 48 species within a history,
not a separately inferred 48-species subset. All true positive pairs
must be identical on these species. Count true orthologs retained and
other cross-species pairs in the same unit, families split across
groups and groups with multiple simulation founder families. Compare
new and lost positive and negative relationships between paths. A
candidate co-membership rate is a ceiling on within-tree recall here,
not actual orthology recall. The optional recovery algorithm can join
different source trees; this ceiling does not constrain it.

For the common 48 species, decompose the 49-to-50 contrast of each
quantity X that is defined at both stages. Let A, B and C denote
ordinary, broad and broad without the large-copy split.

    observed = B50 - A49
    branch = ((B50 - A50) + (B49 - A49)) / 2
    sampling = ((A50 - A49) + (B50 - B49)) / 2
    large_copy = ((B50 - C50) + (B49 - C49)) / 2
    other_branch = ((C50 - A50) + (C49 - A49)) / 2

Check both sums in every history. Also show fixed-path shifts at 48,
49, 50 and 51 taxa. Descriptive intervals use 20,000 paired resamples
of the eight histories (NumPy default_rng, seed 61785). No single
component measures an effect on the final Phy output. Do not extrapolate
error rates from the high-duplication stress design to real proteomes.
