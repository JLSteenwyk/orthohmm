# U: precision improved, recall did not transfer

These results cover the frozen D-only treatment on eight new
development stress histories, one observed view each. No fit on U,
no empirical reference data and no change to the application.
J016-J017 generation and screening are described in J016.md.
J020 is a post-failure investigation, not another screen.
The independent validation and confirmation panels were not opened.

Means of percentages across eight histories; paired changes and
95% history-resampling limits in percentage points.

| Mode | R138 P/R/F1 | J015 P/R/F1 | Change P | Change R | Change F1 |
|---|---|---|---|---|---|
| Seq |71.41/97.57/82.21|86.45/93.04/89.53|+15.05 [12.10,17.85]|-4.52 [-6.40,-2.27]|+7.32 [5.75,8.78]|
| Phy |97.91/94.42/96.10|99.62/84.74/91.54|+1.70 [1.22,2.21]|-9.68 [-11.64,-7.68]|-4.56 [-5.54,-3.59]|

**Reject both.** Seq recall fell in 7/8 histories despite an
F1 gain in every history. Phy recall and F1 fell in 8/8. Gene-level
recall also fell in both modes. Both the higher and lower divergence
strata show this problem. These synthetic counterexamples do not
estimate a performance change in natural data.

## Which calls disappeared?

J020 replay reproduced the complete D-only transfers on U. Aggregating
counts, not treating pairs as replicates:

| Mode | TP added | TP lost | FP added | FP removed | TP lost with nonnegative individual affinity | TP lost in wholly adverse blocks |
|---|---:|---:|---:|---:|---:|---:|
| Seq |2,002|17,429|1,319|81,902|4,119|1,396|
| Phy |2,687|34,518|349|5,665|11,766|22,165|

- Before assignment, many otherwise valid calls had low individual
  support. Of 10,125 existing Phy pairs scoring [0.10,0.35),
  84.8% were true speciation pairs, versus mean support 22.1%.
  This comparison is conditional on having been called by R138.
  In the corresponding Seq bin 80.7% shared a founder, compared
  with mean support 20.5%. Common founder is not the same target
  as interspecies speciation, particularly after duplication.
- Phy removed 7,344 TP but only 24 FP in the bypass stratum. Among
  correctly called pairs the loss fraction was 25.3% (7,528/29,732)
  for protein-length ratio below .75 versus 7.4% (13,358/181,698)
  at ratio >=.90. This is descriptive, not evidence that the length
  difference caused the loss. An input-length exclusion is not tested.
- Across entire components, 64.2% of lost Phy TP were in replacements
  that fixed no mistakes. But the rest are in components also fixing
  4,645 Phy FP and recovering 2,083 TP. For Seq, 16,033/17,429
  lost TP were in mixed-impact components. Which block actually
  benefits is unknowable at inference. Do not use the realized outcome
  as a feature or assume a rollback of selected errors is feasible.
- Only 1,741 of the 18,937 original Phy FN were outside the expanded
  scope, so failure to nominate cannot explain most remaining misses
  on this panel. Some misses cannot coexist with favorable assignments
  under a single proposed history.

U_histories.tsv, U_stress.tsv, U_intervals.tsv and U_strata.tsv
are J017. U_changes.tsv uses J020 labels: different values of **by**
are separate partitions of the same changes, not summable. Within
one such partition the scale strata may be summed for raw counts.
Outside = no interaction represented. U_calibration.tsv is for all
represented interactions; positive is the training target and
orthologs is speciation truth in both modes. Bins are left-closed
with boundaries 0, .01, .10, .35, .50, .80, .95, .99 and 1
(including 1 in the final bin). U now belongs to development.
See J021.md for the frozen next experiment.
