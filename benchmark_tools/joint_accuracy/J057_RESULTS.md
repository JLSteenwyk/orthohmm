# Restricting premature Seq splits

Development D/U only, J056.md. No prior stress transfer, validation,
confirmation or empirical labels. Run exterior_project.py,
exterior_review.py, exterior_choice.py in that order with one CPU
each. J057_comparison.tsv includes all 24 trials, their 24 ineligible
diagnostics and the 3 controls. Verified by scalar reconstruction
and separate scoring from the saved predictions and counts.

## Selection vs both controls

Eight eligible Seq decisions. 95_plain_union wins on worst panel
F1 gain vs J047, then worst P/R gain vs R138 and name. Complete
complementary joins do not need additional support. For a pure
drop, require replicated sibling copies without an unpaired exterior
taxon and without any change opposed at .95. For mixed rearrangements,
each change must have at least one model's support and neither may
strongly oppose. Otherwise add-only edits require both stages to
support all new calls. Keep whole structured assignments or abstain.

|Panel|P / R / F1 (%)|P vs R138 [95%] pp|R vs R138 [95%] pp|F1 vs R138 pp|TP gained / lost|FP removed / added|
|---|---|---|---|---:|---:|---:|
|D|84.31 / 97.38 / 90.22|5.61 [4.51,6.74]|3.35 [0.97,5.72]|4.87|21,380 / 104|57,207 / 1,472|
|U|79.39 / 98.24 / 87.62|7.98 [6.11,9.94]|0.67 [0.25,1.21]|5.41|1,853 / 0|44,304 / 115|

Mean P/R/F1 gains vs J047: +1.359/+0.855/+1.169 pp on D and
+4.175/+0.283/+2.709 on U. FP+FN fell 13.1%/19.1% respectively.
Conditional intervals (20,000 resamples, eight whole histories
on each panel separately) for all six contrasts remained positive,
as did the means after any one history was omitted. Versus unfiltered
J039, this approach gives up mean performance on both panels.

## What did the safeguard do?

Matched comparison to the same decision ignoring only the exterior
taxon veto. All joins and all other decisions held fixed. Requiring
no exterior taxon gives up precision and overall F1 vs that ablation.
**It is not the source of both gains.** The improvement vs J047 is
for the combined rule. Without the veto, low-rate mean R would fall
relative to R138 on D and U (-0.0934/-0.0041 pp). With it, both
lower-rate means are positive (+0.0353/+0.1477 pp).

|Panel|Splits held back|True pairs protected|False calls left|P/R/F1 vs ablation (pp)|
|---|---:|---:|---:|---|
|D|19|530|3,897|-0.515/+0.064/-0.281|
|U|28|406|10,873|-2.127/+0.175/-1.280|

See J057_mechanism.tsv. Totals count dependent observations, not
independent pairs. All FP removals in the selected method concern
ancestral copies; 1,370/1,472 and 102/115 FP additions on D/U
concern recent duplicates. A recent paralog can be within the correct
orthogroup. No unrelated additions. Orthogroup co-membership remains
different from orthology, especially for Seq.

## Review

- No negative history mean P/R changes vs R138. Recall unchanged
  in D4 and U0. TP losses on D1 intact (48), D3 intact (43) and
  D3 dropout (13), all alongside larger recoveries. D7 both gene P
  fell 0.085 pp. D3 loss non-ancestral P fell 0.579 pp with 114
  recent FP additions; this accounts for a 0.031 pp fall for the
  entire D loss stratum. Not seen in any other input. Watch this
  class even though the overall predeclared gates pass.
- Mean P reduced vs J047 in D2, U2 and U7 (-0.55, -2.49, -0.82 pp),
  with no R loss. Weaker F1 than J047 in these three histories is
  an additional reason to insist on independent tests. The method
  does not dominate for every input.
- Conditional Seq stress test only after J058 exact replay. No
  substitute, policy selection on external outcomes, new public
  configuration or claim of validated performance.
