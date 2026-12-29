# J026: stop after independent validation

All four prescribed LG histories and four observation masks per history
completed (64 fresh CLI runs plus 16 frozen Phy forecasts; Seq controls
only). Evaluable and paired for every history. No swapping treatments.
Average over the four views within each history, then over histories.
Production no-recovery control: 95.28% P, 93.64% R, 94.27% F1.
See V_histories.tsv for numerator counts, including shared genes.

|Phy measure|R138 %|J024 %|Change pp [paired 95%]|
|---|---:|---:|---:|
|Precision|94.248|96.309|+2.061 [1.184, 2.920]|
|Recall|98.108|98.612|+0.504 [0.286, 0.738]|
|F1|96.045|97.409|+1.363 [0.823, 1.904]|

Positive changes in P, R and F1 on all four history means. Over
16 related observations, 1,988 TP added, no TP lost, 25 FP added
and 6,853 FP removed. Mean gene-level P/R +1.352/+0.383 pp. Positive
precision and recall changes on common genes and at both rates and
sizes. These are descriptive bootstrap intervals (20,000 whole-history
draws), not independent counts of 16 histories. Size and clustered
deletion coincide in V and cannot be separated by those contrasts.

**Reject under J018/J025.** Dropout alone: mean precision from
99.12964582% to 99.12924639% (-0.0003994363 pp). Differences
V0..3 were -0.010142, +0.004040, -0.002034, +0.006538 pp. The mean
is negative at full precision. No tolerance or endpoint pooling.
Four FP added and zero removed in those views, alongside 555 TP
gained. This is not strong evidence of a meaningful overall decline,
but does breach the prospective no-loss criterion. Furthermore,
precision in non-ancestral families fell for each of the four history
means (-0.00329 pp overall), in the same direction as T. In contrast
ancestral precision rose 5.665 pp. This asymmetry is masked by the
overall improvement.

No H or empirical treatment authorization. H stays unused, not
available to a replacement. No development on V data. See V_review,
V_strata, V_intervals and V_histories from mixed_confirmation.py
J026-review V, plus V_totals and V_effects from gain_balance.py
J030-V V. Do not infer natural accuracy or release readiness.
