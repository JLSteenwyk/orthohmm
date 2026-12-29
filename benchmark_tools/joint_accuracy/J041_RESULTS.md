# J041. Favorable changes overlap, but not completely

These figures are **diagnostic upper bounds on clean selective
acceptance** of the fixed J039 edits, not predictions of any method.
D includes the four dependent views of each of eight histories.
U has one view per history. Count whole edited scopes as clean if
they add zero false calls and lose zero true calls, using the known
answers. They may leave pre-existing errors. The last two columns
describe this subset as a fraction of the respective J039 totals.

|Mode|Panel|Clean scopes/edited|TP gains retained|FP removals retained|
|---|---|---|---|---|
|Seq|D|547/636|19,795/28,024 (70.6%)|71,494/74,712 (95.7%)|
|Seq|U|148/176|1,531/2,987 (51.3%)|56,503/66,023 (85.6%)|
|Phy|D|565/683|23,551/29,963 (78.6%)|12,187/14,833 (82.2%)|
|Phy|U|161/256|8,263/12,518 (66.0%)|2,068/3,237 (63.9%)|

Reducing the scope to the joint components of the old and new root
partitions adds just 52 Seq or 688 Phy clean TP gains on U and 195
or 428 on D. This does not evaluate event feasibility of the parts.
At this stage retain the stronger whole-scope constraint.

The 12 U Seq scopes with net TP loss lost all 891 of the J039 TP
losses; they also removed 5,831 FP. There were no true gains in
those 12 edits. Per-pair consensus alone did not identify the
errors: 546/891 losses had neither model supporting retention above
0.5. In U Phy the same midpoint test failed to flag 1,082/1,505
introduced FP, including 547 recent paralogs. The two models share
evidence and training histories. Treating them as independent
confidence tests would be inappropriate. In U Phy 235 scopes
lacked any extreme conflict, yet they introduced 818 FP. Consider
a whole-scope prediction of edit risk.

Reproduce with selectivity.py J041-{mode} {mode}. Source
78687a16. J041_limits.tsv is summed separately by panel, rate,
stratification and level. Within each stratification every edit
is represented once. Do not add across stratifications. For
support, prior and event, rows counts nonempty case strata, not
edits. For scope, part and veto it counts edited units. The
nonworse_with_swaps category plus clean gives the less strict
oracle that allows trades within a unit. All inputs are D/U only.
