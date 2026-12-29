# Direction-specific lineage corrections, development only

Apply the rules in J051.md and keep whole original or revised scopes.
Run lineage_project.py m, lineage_review.py m for both m=seq,phy,
then lineage_choice.py (one CPU each). Independent dictionary-based
reconstruction of per-copy evidence and the retained assignments,
gene and event checks, plus readback from each paired count passed.
Compare 44 Seq and 62 Phy decisions (including diagnostic arms)
in J052_comparison.tsv. Nested fitting, proposal and rule selection on
D/U make these developmental findings. No independent or empirical
outcome used. Reference rows have zero operation counters by convention.

## Phy: require the whole product and two shared taxa (P_R)

Eight decision rules met the criteria. The maximum worst P/R gain
was +0.09784 pp, just above CA_R's +0.09708, a very small difference.
The prespecified tie break prefers P_R to P_H, which retained the same
edits. The existing two-stage HMM proposals and event constraints still
apply. For a join require no common taxon, every interaction between
the joined parents and no other change. For a split require each
sibling pair to share at least two taxa with no other interaction
changes. The added HMM witness test H did not filter additional splits;
neither concurrence nor that test can be credited with an observed
benefit in this choice.

|Panel|Joins / splits|P / R / F1 (%)|P gain [95%] pp|R gain [95%] pp|F1 gain pp|TP gained/lost|FP removed/added|
|---|---:|---|---|---|---:|---:|---:|
|D|250 / 4|95.51 / 95.76 / 95.51|0.098 [0.044,0.161]|1.53 [0.66,2.46]|0.857|9,229/0|320/13|
|U|58 / 14|98.25 / 95.52 / 96.85|0.340 [0.167,0.539]|1.10 [0.44,1.86]|0.745|3,145/0|982/0|

Relative to R138, macro means and paired intervals over eight whole
histories per panel, with four dependent views on D. Counts across
all observations. Every overall P/R gain remained positive on
single-history deletion. F1 is the mean of the history/view F1s.
Do not interpret the pooled error counts as independent observations.

- D7 both: 13 FP and 190 TP added. Pair P fell 0.0021 pp and gene
  P fell 0.0435 pp. D5 loss and both each showed only floating point
  noise in gene P. No other observed losses. D6 and U2 changed no
  TP. Only four splits on D. Specificity in the other family class
  changed little (+0.00158 and +0.00009 pp). New losses there or in
  either rate class remain important concerns.
- Versus J047, D P fell 0.071 pp while R and F1 rose 0.497 and
  0.224 pp; 95% interval for D F1 change [-0.174,0.704] pp. U P/R/F1
  improved by 0.302/0.741/0.536 pp. Neither method dominates. Versus
  J039 the revised Phy decision loses 2.10/2.84 pp P/R on D and
  0.33/2.40 on U. The purpose is to avoid precision losses in the
  non-ancestral cases, not to maximize the unstratified mean.
- The directional method justifies a **new Phy stress test only**,
  conditional on J053 exact deployment replay. Do not apply to X/Y/Z.

## Seq: no qualifying decision

The same P_R rule on Seq would remove 52,873/61,412 FP but lose
844/891 TP on D/U. Low-rate mean recall fell 0.211 and 0.077 pp
respectively. U mean gene recall also fell 0.237 pp. H preserved
all of those errors. Q reduced the cost to 68/227 TP lost and
47,793/49,963 FP removed, but cannot by itself establish joint
benefit. Large relative reductions in false links can mask harm
to recent duplications. Do not transfer any Seq decision.
