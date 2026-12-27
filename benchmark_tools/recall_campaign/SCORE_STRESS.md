# R899. Sensitivity of family recovery to one integer score unit

This is an explanatory stress test on previously used data, after
R838 and R889b. No optimization, selection, independence claim or
substitution for a failed run. R838 found 4,037 passing and 4,120
rejected QfO nominations within one integer score point of the
cutoff. R889b found much larger, sparse differences and a repeated-hit
conflict in an unsuccessful replay. The stress is NOT a model of that
failure or a tolerance for an approximate implementation.

Hypothesis: a changed recommendation can enter through the statistical
gate or through normalized ranking. The number of newly admitted hits
need not predict the number of changed final calls. Test both mechanisms
on OrthoBench, Three Kingdoms and QfO, including calls without a label.

- Use the locked R138 application. Reuse the unchanged primary search,
  groupings, candidate families, tree and root choices from the R530
  design. Keep every representative and nomination fixed. Reconstruct
  the complete scoring design using R832, including R809/R810 scores
  for QfO. Check exact nominations, thresholds, denominators and all
  passing novel scores. Compare the unchanged cell to R135 and R530:
  require exact group assignments, native pair keys, TP, FP, FN, P,
  R and F1. Do not interpret other cells if this fails.
- R900 crosses two displacements {-1,0,+1}. Gate: whether a proposal
  would pass if the integer score changed by that amount, keeping
  lengths, calibration and database size fixed. Shift: add the stated
  number of units to the original raw score of every admitted secondary
  hit absent from the primary directed hit list before normalization,
  independently of the gate. Preserve all primary hits and the unchanged
  equality guard on repeated hits. This separates statistical admission
  from the downstream effects of ranking (including margin checks).
  The diagonal is a joint stress, not a bound on possible changes.
- Apply ordinary recovery in both modes, including Seq core splitting.
  Count all changed membership pairs (including within-species), and
  separately cross-species closure in Seq or native pairs in Phy.
  Re-score existing references unchanged. R901 verifies transitions
  and derives changes and interactions relative to the zero cell for
  each benchmark without pooling. Repeated comparisons are descriptive.
- One local Slurm CPU per input, 16 GiB per allocation, cap 45 min.
  Preserve at least 220 GiB free before starting, <1 GiB extra planned
  including caches. No timing comparisons. Keep incomplete observations
  and retry implementation errors in new paths only. No default change
  or re-use of confirmation data for choosing settings.
