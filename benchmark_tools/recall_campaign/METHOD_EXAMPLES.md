# R1006. Can a reader reproduce the distinction between a link and a call?

Supplementary Methods will document the exact, frozen recovery logic.
Use small invented scores, not any proteome, benchmark family or
new simulation seeds. This is a software example, not an accuracy
estimate, screen or timing experiment. No application files change.

## R1007. Fixed examples

Before running the examples, define the expected results:

1. Verify all 20 residues in the reduced alphabet, the upper median
   and the three-representative restriction. With two collinear
   six-letter words and a seven-residue target, support is 36/47.
   A longer target with the same matches must lose. An ambiguous
   residue that breaks both words removes the nomination. Retain
   a word with 32 occurrences but ignore it with 33.
2. Take two disjoint, intact groups A and B of two genes each,
   each gene in a different species. Give a single cross-group
   match a normalized score of 2 in both directions. The runners-up
   from outside the groups score 1.2 and 1.0. The relative margin
   is 0.4; the weight is 5.6 and the strength 2.8. Both modes join
   these groups with equal lengths. Phy marks four additional
   pairs as medium, including three without a direct match.
   Splitting B before projection must prevent the Phy join.
   If a same-species rival of the first gene scores 2.5,
   Seq instead rejects and Phy still joins. If the shorter protein
   is 60% of the other, Seq joins and Phy rejects.
3. Separate four genes of different species from a common source
   into singletons. Only consecutive pairs along the chain have
   reciprocal scores of 3, 2 and 1.5, respectively. Seq should
   recover all four. In Phy, the second edge supplies exactly one
   of two comparisons but the last only one of three. Expect a
   triple and one singleton.

Run sequentially in the frozen R138, R540 and R961 installations.
Require the source hashes in the corresponding manifest and exact
agreement on all outputs. Keep documentation tests small (one CPU,
no outside input or target search database). Distinguish calculated
example weights from values returned by the implementations. A
failed example requires correction or qualification, not a change to
the selected program. Include a standalone way to run the examples
with the matching OrthoHMM installation.
