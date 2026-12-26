# Resume here

Read GOAL.md and the latest RESEARCH_LOG.md, EXPERIMENTS.tsv,
BENCHMARK_SUMMARY.tsv, BEST_CONFIG.json and REJECTED_EXPERIMENTS.md.
Inspect squeue -h -o '%i %j %T %M %C %R' filtered to oh-r and the
corresponding $REC/logs files. Preserve all evidence. Do not alter
the data-bearing archive's tracked work or use its old package.

Updated 2026-12-26 13:54 UTC

- R138 967f2b39 opt-in only, not default. R222 8/8 identities
  confirmed. R149-152, YGOB and functional endpoints are NOT
  tuning sets. R273b matched comparison, R330 paired OrthoFinder.
  Hold publication updates for final independent validation.
- R179 A11..12 107497..8, audit 107499. Complete B,C including
  controls already queued, 108090..101, 108103..114, audits
  108102/108115. Do not duplicate. Use timing_statistics.py.
- R338 fails R355, R356 skips yeast. Diagnose the competing-copy
  errors jointly on exposed R339/R355 rather than modifying R338.
- R352/R359 pass guide fidelity. R360 108288..291, 108293..296
  dense HMM guide reruns on R291's 35 refusals. R361 audit 108299.
- R351 loose:recruit:all, one retained hypothesis but zero activation
  R366b. R370 24 synthetic cases generated. R371 108320..331,
  R372 108334 pending. See 13:45 protocol. No blind confirmation
  before an active, passing development test with sufficient power.
- c2672a68 exact startup patch verified R326/7, no change to frozen
  measurements. Monitor CI on both recall branches, scope commits,
  check pushed revisions. Finish complete trade-off reports and
  publication bundle separately in research, never in application.
