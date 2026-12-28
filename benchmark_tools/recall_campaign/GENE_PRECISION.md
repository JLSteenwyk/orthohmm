# R1038. When gene precision and pair precision disagree

R1034 found that the sign of the OrthoBench precision change with
recovery reverses when the unit is a gene. This follow-up is fixed
after observing those summaries, before the assignment transitions.
Describe this finding; do not change the method, registered scores,
masks or selection. Earlier assignment changes in the research
record are not independent tests. Do not select cases by reference
identity, measured gains or losses, or similarity to the paper.

## R1039. Paired anonymous assignments

Use the four local OrthoHMM2 OrthoBench outputs already verified
in R827 and R1033. For each of the 1,895 reference genes, record
in each condition a = number of its reference members including
itself, e = other proteins in its group after applying only the
corresponding family mask, and s = native group size before masking.
Require complete disjoint predictions on 251,378 input proteins,
the original input, prediction and mask hashes and all R1033
intersections. Within each mode pair every labelled gene with itself
across the change and count identical transitions within each
reference. Export only anonymous counts. No orthology inference.
One core, 8 GiB, one hour. Start above 200 GiB free, expect <5 MiB.

## R1040. Accounting

Compare control to recovery within Seq and within Phy separately.
Split by the direction (lower, equal, higher) of a and e. Report
all nine cells, including zeros. Identical counts need not mean
identical genes. Count how many genes changed purity or had a
singleton record in either result. In the reading retaining every
singleton, each gene's precision is a/(a+e). Gene recall is a/n
where n is reference size. In either reading (keep all singleton
records or drop all where s=1), average over assigned members of
each reference and weight by n/N, where N=1,895, with all missing
scores zero. For a gene not assigned in a given reading its term
is zero, not an additional group. Show both readings and report
changes as recovery minus control.

For a given gene use h=(a-1)/(2(n-1)) as its weighted share of
true pairs and f=e/(n-1) as its weighted false count. Half shares
apply only to within-reference pairs. Sum h over all genes to get
H and f to get F. Attribute the change in pair precision exactly:
for each gene take [(1-P0) times change in h minus P0 times change
in f] divided by (H1+F1). P0 is H0/(H0+F0); 0 and 1 index control
and recovery. Report both contributions. This uses control as the
reference, not an assertion that these are separable causal effects.
The pair recall term is 2 times the change in h divided by N.
The pair score is invariant under singleton removal. Verify sums
before rounding and agreement with R1034 on both readings.

## R1041. Paired sensitivity

Rebuild each family's precision and recall independently from
R1033 cells, both readings. Verify both sets of point scores and
the R1040 sums. Draw 20,000 paired samples of 70 references with
replacement using NumPy PCG64 with seed 10381228, one matrix of
row indices shared by all comparisons. Recalculate rates and
differences from weighted numerators and denominators. Report
equal-tail 95% percentile intervals (linear interpolation),
frequency of negative or zero precision changes, and frequency of
opposite signs (pair gain with gene loss, and conversely).
Use zero for either rate only if its denominator is zero. Use
an absolute tolerance of 1e-12 for ties in floating point. Check
the effect of deleting each family in turn. These are descriptive
conditional sensitivity measures, not intervals correcting for
selection, dependent family relationships or sampling of species.
One process on the compact tables, below 512 MiB. No ranking based
on the alternative definition.
