# Stability is not proof of correctness

113793/794, structure_audit.py m on held J039 proposals and fixed
J047 nominations only. See J050.md. Counts are development observations.
J050_summary.tsv and J050_events.tsv stratify by dimension, not mutually
exclusive tables. Sum retained and not retained for J039. The joint
dimension is exposed-link stability and full-scope agreement of the
two individual score solves. Cases with only two species expose no
changed link after taxon deletion. J039 Phy is the second solve by
construction. The two fitted models are related.

Among 236 U Phy withheld edits, 199 preserved every exposed change
upon every one-taxon deletion. This stable subset would gain 8,354 TP
and remove 2,276 FP, but add 1,008 FP and lose 130 TP. Even the 142
stable cases where both fitted score solves reproduce the full
proposal would add 793 FP and lose 42 TP. All 20 retained U Phy
edits were stable and both solves reproduced them. The 74 stable
withheld U Seq edits would lose 691 TP. Do not use stability as the
sole criterion for extending the decisions.

## The type and direction of change matter

All proposed pure joins with additions only and pure splits with
removals only. Here repeated taxa are those represented in more
than one daughter within a single joining/splitting parent. A count
of zero means none of the joined parts share species. Counts below
are the intersection of direction, structure and overlap in
J050-{mode}/detail.tsv, summing both retained and rejected.

|Mode|Panel|Join: no repeat TP/FP gained|Join: >=2 repeats TP/FP gained|Split: >=2 repeats TP lost / FP removed|
|---|---|---:|---:|---:|
|Seq|D|14168/60|7123/4341|844/52873|
|Seq|U|1346/11|1174/163|891/61412|
|Phy|D|12246/141|2159/50|0/320|
|Phy|U|6071/38|1733/779|0/982|

In U Phy the last column uses 14 scopes, in D only four. U
also contains 96 pair-only additions without any membership
change (1,933 correct, 506 incorrect). Older divergence of two
copies may be more convincing when both persist in distant
taxa, but two copies within closely related taxa alone do not date
a duplication. Conversely, nonoverlap after reciprocal losses is
not proof of orthology. The J039 learned assignment may already
encode part of this signal. These observations motivate a structured
hypothesis, not direct adoption. Do not interpret repeated
observations as independent pairs or generalize to real genomes.
