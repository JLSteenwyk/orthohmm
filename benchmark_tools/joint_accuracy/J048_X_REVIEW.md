# J048 X. Independent stress transfer of J047

All eight preassigned histories complete (two R138 CLIs, treatment in
both modes). Same full numeric models and decisions without adjustment.
X is one stressed view per history. Each interval resamples the eight
histories 20,000 times, paired. These are conditional simulated results.
Do not compare magnitudes across series with different histories.
The R138 comparison is separate from the earlier application control
which is required again on Y and Z.

|Mode|R138 P/R/F1 %|J047 P/R/F1 %|P gain [95%] pp|R gain [95%] pp|F1 gain [95%] pp|TP gained / lost|FP removed / added|
|---|---|---|---|---|---|---:|---:|
|Seq|65.848/96.856/77.910|71.870/97.385/82.235|6.022 [4.759,7.181]|0.529 [0.045,1.190]|4.325 [3.446,5.223]|1,416 / 0|50,008 / 56|
|Phy|97.799/92.968/95.288|97.822/93.275/95.466|0.023 [0.003,0.057]|0.307 [0.065,0.642]|0.178 [0.043,0.367]|1,021 / 0|48 / 0|

- Seq P improved on eight and recall on six (unchanged X0, X6).
  X1 and X3 account for 1,221 of the 1,416 additions of true
  pairs. The lower-rate R effect is +0.063 pp and the larger-size
  effect +0.047 pp. Other-family P fell 0.00666 pp in X4 (four
  total FP additions) while increasing on X1, X2 and X3. Its mean
  +0.0241 pp has interval [-0.0014,0.0589]; no uniform improvement.
- Phy changed five histories. No TP loss or FP addition, no changes
  on X2, X5 or X7. All 48 corrections of FP are on X0. The larger
  taxa P effect is just +0.003 pp; non-ancestral P is virtually
  unchanged. The +0.178 pp F1 effect is below the 0.2 pp development
  effect guide. The J025 stress gate does not require that magnitude.
  Y and Z will need to address whether this benefit persists.
- No reduction on any history in overall P/R or gene P/R. The lower
  leave-one-out estimates for P and R were positive for both modes.
  Both rates and model types improved on average. The magnitude of
  these P/R changes includes the remaining errors, e.g. 183,887
  false co-membership calls in Seq. Do not equate Seq group assignment
  with phylogenetically supported native pair inference.

The planned observation-specific validation is warranted in both
modes. Y only, not confirmation, natural-data access or promotion.
No selection from these results. See J048_X_*.tsv for counts,
strata, uncertainty and effects. Simulation and review jobs
113781/113782, scope_panels.py, protocol J042.md/J048.md.
