# Fresh stress T: only the phylogenetic treatment advances

Eight unused simulated histories, with R138 run in both modes from
the observed sequences. The locked D+U models were applied before
reading the outcome of any history. All 16 arms complete with
matched primary scores. No change to these models or thresholds.
Rates in percent. Paired intervals in pp over eight whole histories,
20,000 resamples, conditional on these models and the generated cases.

| Mode | R138 P/R/F1 | Candidate P/R/F1 | Change P [95%] | Change R [95%] | Change F1 [95%] |
|---|---|---|---|---|---|
| Seq |63.98/98.30/77.29|75.19/98.67/85.16|+11.20 [9.69,12.62]|+0.37 [-0.07,0.90]|+7.87 [6.72,8.83]|
| Phy |97.59/95.27/96.38|97.87/96.82/97.32|+0.28 [0.03,0.55]|+1.55 [0.93,2.14]|+0.94 [0.72,1.19]|

Both met J025 numerical checks, which return **review**, not
automatic acceptance. F1 increased on every history in both modes.
Aggregate precision and recall gains remained positive under every
single-history omission. J021 also requires no systematic adverse
pattern. All figures below describe T or previously sealed D/U.

## Seq: stop on the lower-rate recall pattern

At rate .48, recall changed by -0.326, -0.185, -0.075, +0.010 pp
(T0, T2, T4, T6). Mean 99.67% to 99.52% (-0.144 pp). All four
leave-one-out means were negative (-0.195 to -0.083 pp). To
reproduce, average the other three T_histories.tsv d_recall
values within that rate after each omission. The treatment added
115 and removed 304 true calls in these four cases; in T0 the
baseline had no FN and 88 TP were removed. Gene recall also fell
by 0.037 pp at this rate. Precision gained 11.28 pp there, with
54,648 wrong calls removed and 394 added, and recall rose 0.881 pp
at the high rate. This does not demonstrate recall improvement
across the range. D lower-rate recall also fell 0.116 pp; U rose
0.021 pp. A small but repeated and internally consistent loss
warrants withholding the current Seq candidate even though the
mean is inside the prespecified 0.2 pp limit. Do not rescore it,
replace it or tune a low-rate exemption. Keep running the original
Seq controls for matched inputs on V.

## Phy: validate, not deploy

The new Phy predictions added 6,258 true and 291 false calls,
removed 1,052 false calls and lost 16 TP. Gene precision and recall
rose 0.55 and 1.33 pp; founder precision rose 0.48 pp. At .48,
mean changes in P/R were +0.528/+0.872 pp. At 1.03 they were
+0.029/+2.229 pp. The latter precision change is fragile: +0.232,
-0.158, -0.247, +0.288 pp (T1, T3, T5, T7); after omitting one
history the means ranged from -0.058 to +0.120. At this rate 259
wrong calls were introduced and 231 removed alongside 4,000 TP
gained and eight lost. U high-rate precision also rose (+0.381 pp).
No consistent precision loss at one rate, size or model, but no
claim of uniform improvement. The other-than-ancestral precision
change had a small negative mean (-0.004 pp, interval includes 0).
T2 gene recall fell by 0.444 pp. Follow all of these checks on V.
DU_V_permit.json approves only Phy. The separate J036 treatment
cannot use any history in this review.

See T_review, T_intervals, T_histories and T_strata TSVs from
mixed_confirmation.py J025-review T, and T_totals and T_effects
from gain_balance.py J030-T T. This is simulated evidence only.
