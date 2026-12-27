# R941. Simultaneous sensitivity to family composition

An audit of the fixed scores, not method selection. R695 includes
conditional resampling and one family omission at a time. R920
perturbs incidence by taxon. Neither directly bounds what a few
simultaneous family omissions could change. Keep R138, the ten
configurations, all other inputs, methods, weights and controls fixed.
Do not use these projections to select a configuration or weighting.

## R942

Use the same family arrays as R695: R668_units and R694b_units.
For a given comparison give every configuration exactly the same
retained family indices. In each of the three endpoints considered
separately allow omission of zero, one, or up to two family units.
Cross these choices over endpoints. Report the nested scenarios
of at most one omission per endpoint (71 x 19 x 256 = 345,344
combinations) and at most two (2,486 x 172 x 32,641 =
13,957,030,472 combinations). This is **not** a count of actual
inferences, a probability model, a replication count, or a
multiple-comparison analysis. The choices overlap heavily.

OrthoBench keeps its inverse (size minus one) weights. SwissTrees
reaverages smoothed precision and recall over the retained trees,
rounds the axes to eight decimals as in the scorer and then takes
the harmonic mean. Three Kingdoms keeps R695's two half incidences
for each between-family false call; omission removes the family's
contribution, not genes or all their edges. VGNC and the pooled
TreeFam-A remain fixed. No complement of unlabeled opportunities,
no relabeling and no omitted taxa. Retain the exact no-omission
figures for the recorded panel. Check agreement with R695 for
all single omissions, allowing 1e-11 for machine precision and
the source panel's reported accuracy.

For each of the 18 R695 contrasts (each recovery mode less its
matched control or each of eight peers) use the original full,
primary and dataset-balanced F1 means and mean rank with ties.
Rerank all ten methods on each affected endpoint; do not introduce
a common 12-arm ranking. Report all minimum and maximum contrasts
with example omission indices, numbers of strictly better, equal
and strictly worse contrasts. Keep rank as recovery minus comparator
(lower better). Use whole factors as the counting unit even when
the primary mean cannot change with an omission on Three Kingdoms.
Do not optimize the weighting schemes. For same-mode recovery
versus control also report the number of subsets retaining all
original point precision and F1 protections relative to that control.
This is a sensitivity check, not a new acceptance protocol.

The objective is additive over endpoints. Extremes are sums of
endpoint extrema. Use a common power-of-two denominator to sum
the represented binary64 endpoint contrasts without intermediate
rounding, under explicit overflow checks. Use exact sorted counts
rather than materializing every joint combination. Count tied
subsets once and retain empty omission choices.

## R943 checks and scope

Test the factorization against explicit enumeration on small inputs.
Recheck reported extremes and totals independently. Recompute
the original R695 single omissions. Independently enumerate all
345,344 combinations in the first scenario for every contrast;
for the second use a separate counting algorithm on both methods'
comparisons with their controls and with OrthoFinder-Phy. Audit
the precision and F1 condition per endpoint. Report reversals
without attributing them to noise, biology or general performance.
Local single-process calculations on compact tables, one BLAS
thread, at most 1 GiB temporary memory and 10 MiB retained. No
Slurm reruns, study changes, or cost interpretation.
