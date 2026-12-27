# R906. Observed cost of higher recall

Retrospective, after R645, R646 and R807. The objectives, selected recovery
configuration, control measurements, unrestricted leaders and prior
envelopes are already known. Do not use these calculations to select a
method, retune a threshold, or infer that a future method cannot do better.

R645 splits the research screens into cohorts and its minimum-precision
frontier conditions on all five F1 scores being at least as high as those
of the selected method. R646 reports the best mean *without* that restriction
and the best with different sets of joint point restrictions. Neither
quantity alone answers how much the precision rule, separately from
the F1 rule, restricted the *observed* recall and F1.

- R907. Read every R645 complete score file, not just promising screens.
  Keep both pre- and post-selection cohorts and exclude QfO-only
  projections. Weight all five endpoints equally. One observation is
  an arm in a development screen, not a replicate or candidate release.
  Check screen source hashes, full precision and eligibility. Do not
  mix the two OrthoHMM2 modes or substitute support benchmarks.
- For each endpoint the initial point threshold is the larger of the
  historical and canonical rates. Also report a stricter comparison that
  includes the frozen R134-supported result. Compare precision alone
  with the same constraint conditioned on F1 being at least its threshold
  on all five endpoints. No rounding or tolerances for eligibility.
- Cost = maximum precision shortfall across endpoints, bounded below
  by 0. For each guard and each mode, report the nondominated pairs of
  cost (smaller is better) and mean F1 or mean recall (higher is better).
  Preserve ties. Separately at cost 0 and with unrestricted cost,
  remove each contributing screen in turn, keeping every other screen.
  Report the range of maxima and all screened leaders with full P/R/F1.
  Do not call this a confidence interval or a transfer test. Screen
  contents overlap by design. Do not infer general non-inferiority from
  an exact empirical tie.
- R908. Independently validate the profiles, omissions, supporting
  examples, monotonicity and all shared summary values with R646 and
  R807. Distinguish these *hypothetical* trade-offs from the immutable
  production eligibility criteria. Include observed decreases even if
  very small. Report in the supplement and research report only.
- Resource scope: compact TSV summaries, one local CPU, no scientific
  executions or new observations, <0.1 GiB disk. Preserve all prior
  failures and decisions. R906..908 do not extend the search registry.
