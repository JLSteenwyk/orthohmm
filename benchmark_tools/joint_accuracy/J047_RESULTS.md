# Retaining or rejecting whole family revisions

Only simulated development D (four views of each of eight histories)
and U (one view of eight more). No T/V/W or natural observations.
Each view uses the real HMM pipeline; Phy includes inferred trees.
Out-of-fold comparisons at three nested levels, not an external
test. The fixed J039 proposals were themselves chosen on D/U.

## Can edit risk be predicted?

Brier error on a whole revision (lower is better), unweighted
over revisions. Baseline is a constant probability estimated in
the training set with the same weights. See J047_prediction_error.tsv;
there sse columns are sums divided by edits. The abstain column
uses zero probability of a clean edit. Not a ranking criterion.

|Mode|Panel|Clean / proposed|Equal vs baseline|Square-root vs baseline|
|---|---|---:|---:|---:|
|Seq|D|547/636|0.058 / 0.122|0.059 / 0.122|
|Seq|U|148/176|0.066 / 0.135|0.069 / 0.135|
|Phy|D|565/683|0.113 / 0.160|0.111 / 0.159|
|Phy|U|161/256|0.184 / 0.243|0.201 / 0.242|

Average predicted clean probability for the selected Phy fit on U
was 68.23% (actual 62.89%). Treat the cutoffs as decision thresholds,
not confidence guarantees. Within each training history, give
nonempty views equal weight, and then equal total weight to each
history. No proposal is not the same as a clean revision.

## Selection

Three Seq and two Phy decisions out of 24 each cleared J042.
Verified independently from count tables, paired bootstrap intervals,
and the recovery control. See J047_comparison.tsv for all 48 including
Pareto membership over D and U mean P/R, and four control rows.
The minimum gain across D and U precision and recall selects Seq
agreement (both stages support all changed links at >=0.5). For
Phy choose square-root weighting at >=0.95, with no additional veto
after a tie. Neither is a global P/R improvement over J039.

|Mode|Panel|Revisions|P/R/F1 (%)|P gain [95%] pp|R gain [95%] pp|F1 gain pp|TP added/lost|FP removed/added|
|---|---|---:|---|---|---|---:|---:|---:|
|Seq|D|425/636|82.95/96.53/89.06|4.26 [3.08,5.52]|2.49 [0.66,4.38]|3.70|16490/96|42504/1334|
|Seq|U|89/176|75.21/97.95/84.91|3.81 [2.59,5.42]|0.39 [0.06,0.84]|2.70|1157/101|22395/36|
|Phy|D|133/683|95.58/95.27/95.29|0.17 [0.02,0.36]|1.03 [0.24,1.97]|0.63|7785/0|1104/13|
|Phy|U|20/256|97.95/94.78/96.31|0.04 [0.004,0.086]|0.36 [0.12,0.66]|0.21|1014/0|121/0|

vs R138. Macro over histories, averaging the views first. Conditional
intervals resample eight histories 20,000 times, treating model
selection and fitted predictions as fixed. Counts are totals
over correlated observations. Every overall P and R change remains
positive under every single-history omission. Relative to unfiltered
J039, Seq lost 3.49/1.52 pp of P/R on D and 8.23/0.31 on U;
Phy lost 2.03/3.34 and 0.63/3.14. The decision reflects stringent
stratum checks, not an increase in mean performance over J039.

## Limitations and next test

- Seq: P increased for all histories. U2 added 42 TP, lost 45,
  removed 4,439 FP and added none. Recall fell 0.012 pp and gene
  recall 0.948 pp. Other three low-rate U histories show no such
  loss; after omitting U6, however, mean low-rate recall is down
  0.004 pp. The D low-rate change is positive after every omission.
  D3 non-ancestral family precision fell 0.012 pp. These are
  isolated but important outcomes; monitor the new cases.
- Phy: no history mean P/R loss, although D7 with both causes of
  absence introduced 13 FP and lost 0.043 pp of gene precision.
  D0 loss gene P difference -1.11e-16. In U, just 20 edits
  accounted for the entire gain. Two of eight histories had no
  improvement there. U F1 gain only narrowly cleared 0.2 pp.
  D lower-rate recall benefit depended on D0, with D2/4/6 unchanged.
  Non-ancestral precision improvement on U was below 0.001 pp.
  This rules out a claim of strong uniform gains.

Replay both single choices and verify all held roots, scores,
decisions, native pairs and events before X. Freeze full-data
fits (no third-stage classifier required in Seq). No exemptions in
X/Y/Z. Do not promote, alter baselines or evaluate natural labels yet.

Reproduce on the J002 environment: for both modes m, h=0..3 and
i=0..5, risk_inner.py J042 h m then risk_inner.py J043 i m,
scope_examples.py h m, scope_fit.py h m, scope_project.py m,
scope_review.py m, scope_choice.py. One CPU per job.
