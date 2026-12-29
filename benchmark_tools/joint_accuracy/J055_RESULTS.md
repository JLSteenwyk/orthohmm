# A likely source of costly Seq splits

Held D/U proposals only. split_study.py m with one CPU, Slurm
113859 and 113860. Split diagnostics precede simulated labels.
See J055.md. Per-proposal movements agree with J052 across every
view of the two controls P_R and J039 and the four split-only arms.
Each scope is considered as an indivisible revision. Recent and
ancestral refer to the simulated species-tree root. A recent
paralog is a pairwise error but can belong to the same orthogroup.

## Exterior taxa

For each pair of daughters, the shared span is the maximum usable
leave-out background HMM deficit among taxa represented in both,
divided by the maximum across the old parent. Exterior means a
taxon unique to one daughter has greater deficit to **every**
shared taxon than the greatest separation between any two shared
taxa. Use the lowest span and any exterior within each whole edit.
No explicit species tree or family age is asserted. The presence of
an exterior taxon is a risk indicator, not proof of recent duplication.

|Seq panel|Exterior|Splits|With TP loss|TP lost|FP removed|Of which recent|
|---|---|---:|---:|---:|---:|---:|
|D|yes|19|5|530|3,897|0|
|D|no|118|4|314|48,976|28|
|U|yes|31|10|838|12,291|3,332|
|U|no|94|2|53|49,121|2|

Median spans for clean vs harmful Seq revisions were .987 vs .841
on D and .953 vs .370 on U. A stricter raw HMM separation between
all within- and across-copy comparisons did not eliminate harm:
two cases on D and three on U lost 263 and 181 TP. Normalizing by
the leave-out distance did not eliminate it either. D6 contains
395 of 844 losses; U7 contains 480 of 891. The three most costly
individual edits per panel account for 521 and 480 losses.
These are correlated observations, not independent error rates.

A hindsight ceiling retaining only R-supported Seq splits without
any loss would still remove 50,763 of 52,873 FP on D and 55,581 of
61,412 on U. The J047 veto kept only 33,718 and 22,129 of these
total corrections (not necessarily clean) and lost 0 and 101 TP;
both harmful U cases had exterior taxa. J039 mixed rearrangements
outside pure R/P on D also recovered 6,483 and lost 126 true pairs.
Of the D joins involving overlapping taxa, 47 of 47 added errors,
but they gained 7,335 TP at a cost of 4,633 FP. Thus abstaining on
all mixed edits or all overlaps also sacrifices recall.

Phy does not show the same split pattern. All 4 D and 14 U R splits
were clean, removing 320 and 982 FP. In fact the four D splits have
a median of 16.5 exterior taxa. Do not extrapolate the Seq veto to
Phy. In the per-mode summary, rest rows are negative controls and
retain, supported, shared, exterior, raw and normalized margins
are separate dimensions. Missing values are not support. Base FP,
FN are on the observed interactions in the revised scope, not a
whole-proteome denominator. No new predictions selected by J055.
