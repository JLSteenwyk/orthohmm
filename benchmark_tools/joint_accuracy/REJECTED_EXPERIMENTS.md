# Negative results

Previous exclusions: see [the closed campaign](../recall_campaign/REJECTED_EXPERIMENTS.md).
Preserve any failed launches separately from algorithmic failures.

Technical J013 D6 (113170_6 / 113173, intact Seq). One of
54,479 x 52 augmented features differed on argument reversal:
filled_excess_separation for indices 71,1284 differed by
2.220446049250313e-16. No fitted screen. The denominator
(.02+a+b) was not invariant to interchanging a and b; compute
(.02+(a+b)) instead. Same mathematical expression, no tolerance
or loosening of the audit. The failing input reproduced exactly in
both orientations after correction. Withdrew only the still-pending
jobs for that version of J007-J010 and J012-J015. Also resubmit
J011 main summary (113122 cancelled by dependency). Old outputs
remain separate. Repeat the entire affected extraction and compare
all successful earlier arrays, not only the failing one.

J006 (57 per mode): 0 Phy and 4 Seq eligible. The best Phy F1
gain was +0.048 pp but the worst condition lost precision. A cut
alone cannot add true calls. J010 (40 Seq, 60 Phy): 2 Seq and
6 Phy eligible; 40 Phy ablations ineligible by design. The largest
Seq F1 increase cost 0.81 pp of recall. J015 (20 per mode): 10 Seq,
9 Phy eligible. All nonselected variants remain development only.
Exact diagnostics and reasons in J017-selection/all.tsv outside
git, regenerable from development_selection.py; D_selected.tsv
records both selected policies. Never substitute the runner-up.

J017 U (113313): reject both D finalists. Seq improves F1 but
lowers recall on 7/8 histories. Phy sacrifices recall and F1
on all eight. Neither can go to V or H. See U_stress.tsv,
U_strata.tsv and U_intervals.tsv. Do not substitute a different
D-only threshold or runner-up. U becomes development data, not
independent validation for future candidates.

J025: withhold D+U Seq after fresh stress. T automatic status
review, not a numerical rejection. The negative recall shift on
slower histories persisted through each omission and recurred
in D. See T_REVIEW.md. Do not use a replacement on T, V or H.

J039: 23 Seq and four Phy numerical exclusions. No single-gene
relocation advanced. See J039_comparisons.tsv for both control
comparisons, the trade-offs and every failed gate. Do not select
a replacement following transfer.

J026: stop Phy; V dropout precision is slightly lower despite
positive overall changes. No H, J032 or J033. See V_REVIEW.md.

J040: no transfer result. W0 failed frozen control consistency
before treatment. Do not evaluate a subset, change the history,
alter the frozen baseline, or attempt B/C for either mode. J049
is an independent technical diagnosis, not a substitute test.

J047: 21 Seq and 22 Phy rules fail checks on D or U. See all
exclusions and eligible non-selections in J047_comparison.tsv. No
rank substitution. Pairwise consensus at 0.5 was suitable only
for Seq; the two-stage predictions are not independent.

J050: do not take conditional stability or two fitted solves
alone as reliable support. Stable J047-withheld revisions on U
Phy would include 1,008 false additions and lose 130 true calls.

J052: no eligible Seq rule. 54 Phy decisions ineligible, seven
eligible but not selected; no substitution. J052_comparison.tsv
includes all exclusions, arms and controls. Simpler P_R tied P_H;
no support for an incremental accuracy gain from H in this sample.

J055: positive within-minus-across HMM separation still occurs in
harmful splits. Exterior status misses some errors and is not a
warrant for transferring the rule to other modes or using it alone.

J057: 16/24 Seq rules ineligible; no replacement with one of the
seven nonselected alternatives. All 24 ablations are diagnostics,
not nominees. Loss of low-rate recall precludes taking the highest
F1 ablation instead (J057_comparison.tsv).
