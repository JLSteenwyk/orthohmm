# D: what has to change?

Eight artificial histories, 32 paired inputs, 128 completed CLI runs.
Repeated pairs across observation conditions are not independent.
The paired intervals resample whole histories 20,000 times. They are
descriptive under this simulation design; they are not intervals for
empirical accuracy. All rates below are percentages, changes are
percentage points. Comparing R138 to the earlier high-sensitivity
control, not to a new candidate or to OrthoFinder.

| Mode | R138 P | R138 R | R138 F1 | Change P [95%] | Change R [95%] |
|---|---:|---:|---:|---:|---:|
| Seq |78.69|94.03|85.35|+1.89 [0.82, 2.99]|+6.23 [1.59, 11.10]|
| Phy |95.41|94.23|94.66|-1.00 [-1.57, -0.42]|+4.83 [1.50, 8.45]|

- **Phy loses precision on all eight histories.** Even restricted to
  genes observed in all four views per history (no refitting), the
  change is -0.90 [-1.40, -0.41], with recall +4.30 [1.12, 7.88].
  These are real trade-offs *in this design*, not evidence that R138
  loses precision everywhere. The prior empirical panel is separate.
- Pre-root duplications explain 23,816 of 24,967 false Phy calls
  and 116,649 of 166,356 false Seq calls. No unrelated false calls
  occurred here. Existing Phy errors also span four distinct contexts
  (bypass, recovery, uncertain and speciation). Correcting only one
  context cannot address all four. A Seq group can correctly contain
  post-root paralogs: inferred membership is not native pair accuracy.
- Of 33,749 missed Phy pair observations at the higher rate, 22,839
  would pass the existing directed HMM cut in at least one direction
  under exhaustive scoring but were not retrieved. Directly calling
  new significant hits adds 70,155 incorrect pairs at that rate.
  **Reach is not recovery**: the bounded primary J012b nominations
  bring 19,497/20,811 previously out-of-scope high-rate Phy misses
  inside a proposed context. They use 35,028 directed scores compared
  with 1,356,270 initial candidates. Completing the new neighborhoods
  adds 532,204 directed evaluations. Counts are not runtimes; sparse
  alternatives avoid that second step.
- The across-taxon occupancy proxy correlates with known heterogeneous
  detection in simulation. It is also biased low in the loss-only
  arms (mean -0.083 despite true complete detection). Do not encode
  missingness as direct proof of a gain or loss.

Reproduce with `development_diagnostics.py J017-tables` after the
audits, using the corrected J008b, J012b, J013b paths. The output
tables correspond to the five D_*.tsv files. Observed is the full
observable universe per view. Shared restricts inference results to
the intersection of extant genes. All, scale and view rows are three
summaries of the same data. Access columns give optimistic counts,
not accepted calls: boundary (J004), linked (J007), exhaustive
(J011), new reach (primary J012). New reach is incremental over
linked. The event classes follow ancestry_cases.strata. See J003.md,
J007.md, J011.md and J012.md for assignment and accounting rules.

## D-only follow-up on the two selected J015 projections

Use `candidate_changes.py J017-changes` after J017-selection.
D_changes.tsv gives alternative partitions (by) of the *same* totals.
Never sum across these partitions. Event, locus, opportunity and decoy
are assigned by observed context, generative history, presence in the
older J008 scope and ground-truth type, respectively. Indirect changes
are subsets with non-favorable individual affinity in the direction
of the edit. These counts use out-of-fold D, not the full refit.

At low divergence the Phy proposal adds 1,345 TP and loses 1,956.
Of those losses, 1,257 are in pairs with an original speciation
assignment. However, that same category accounts for 2,374 FP
removed. Keeping every such pair is not a selective fix. There are
897 indirect losses at low and 1,280 at high divergence. Of 20,187
TP added at high divergence, 13,316 require the wider scope; 205
of 281 new FP also fall there. In Seq, all 1,261 low-rate lost TP
are at ancient or mixed loci. The chosen policy corrects 47,450
ancestral FP in that stratum; a full rollback is inappropriate.
Seq still co-groups post-root duplications by design. These numbers
are repeated pair observations, not independent samples.
