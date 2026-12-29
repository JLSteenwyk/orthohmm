# D+U development: joint accuracy, not independent confirmation

J024 selected the same recipe for both modes, with **different
targets and fitted models**. Mixed training, J021 HMM copy profiles
and asymmetric edit costs; no extra block veto. The original R138
inference still provides all starting groups and existing calls.
An old link has affinity p - .20; an uncalled one has p - .80.
These are signed contributions to a structural proposal, not
per-pair hard thresholds. A whole alternative must improve the
objective. A linked block may be left alone. For Phy the result
must be consistent with an event history on the inferred guide.
Those restrictions can still overrule individual affinities.

Each history was excluded, with all views, during the fit used to
evaluate it. These data were used to choose a method. The earlier
failed transfer to U motivated the experiment; U is **not** new
validation for this method. All deltas and intervals below are
percentage points against R138 in the same mode. Means of case
F1 values, not F1 of means. Within D the four views share a history.
Each panel has eight independent histories; 20,000 paired history
resamples with the predictions fixed, not post-selection inference.

| Mode | Panel | R138 P/R/F1 (%) | Proposed P/R/F1 (%) | Change P [95%] | Change R [95%] |
|---|---|---|---|---|---|
| Seq | D |78.69/94.03/85.35|83.87/97.21/89.92|+5.18 [3.72,6.86]|+3.18 [0.67,5.90]|
| Seq | U |71.41/97.57/82.21|80.61/98.18/88.41|+9.20 [7.66,10.67]|+0.61 [0.04,1.46]|
| Phy | D |95.41/94.23/94.66|97.09/96.84/96.91|+1.68 [1.13,2.24]|+2.60 [0.81,4.62]|
| Phy | U |97.91/94.42/96.10|98.30/96.02/97.14|+0.39 [0.25,0.51]|+1.60 [0.72,2.58]|

## Decision and exceptions

- Both improve mean precision and recall, and F1 in all 16 histories
  by mode. In Seq, 27/36 non-diagnostic policies met criteria; in
  Phy, 24/36. Neither a larger overall F1 nor performance on D can
  compensate for a failed criterion. The chosen worst-condition
  precision gains are 3.89 and 0.38 points respectively. In
  particular, mixed_symmetric_g00 in Phy had a higher minimum
  panel F1 gain (+1.92 versus +1.03) but a lower worst precision
  gain (+0.12 versus +0.38). No selection change.
- For Seq the lower divergence D stratum loses 0.116 points recall,
  within the 0.2-point prespecified bound. D2 (-0.38) and D6
  (-0.31) are both lower divergence with clade-clustered loss.
  U2 loses 0.33 points. For Phy, U2 loses 0.23 points recall and
  U5 loses 0.025 points precision (114 FP added, 68 removed;
  1,820 TP added, two lost). Other U histories have nondecreasing
  precision. None of these is evidence of uniform improvement.
- Mean gene precision and recall increase in all four comparisons.
  Nevertheless U2 gene recall falls 2.04 points in Seq, 1.63 in Phy;
  U7 also loses gene recall. D7 Phy loses 0.024 points gene precision.
  Keep the method experimental. Test fresh histories including
  heterogeneous rates, length and retained-copy variation. Record
  the lower-divergence and gene-level behavior specifically.

Out-of-fold deployment replay: all 2,977,329 pair scores and
corresponding event and assignment vectors across 80 mode-views
reproduced. All Seq TP losses on D2 (277 observations) and D6
(458) involved ancient or mixed loci, as did all 14,889 false
calls removed there. In U2 the Phy proposal dropped 95 TP, 73
at mixed loci. All 114 U5 Phy FP additions were post-root paralogs:
59 across multiple-overlap events, 37 single-overlap and 18 new
links. The 68 removals were pre-root paralogs. No policy or
input changed following inspection. Reproduce with mixed_replay.py
J024-replay-{mode} {mode} after J024-selection. DU_changes_*
summarizes disjoint rate strata within a given grouping only;
do not sum by-locus and by-event rows together.

See DU_panel.tsv (control and selected), DU_ranks.tsv (all decisions),
DU_histories.tsv, DU_strata.tsv, DU_intervals.tsv, DU_CALIBRATION.md,
and J021.md. The D-only models were not substituted for the mixed
models on any new case. No independent or natural result is implied.
