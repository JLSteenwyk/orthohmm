# Resume here

Read GOAL.md and the latest RESEARCH_LOG.md, EXPERIMENTS.tsv,
BENCHMARK_SUMMARY.tsv, BEST_CONFIG.json and REJECTED_EXPERIMENTS.md.
Inspect squeue -h -o '%i %j %T %M %C %R' filtered to oh-r and the
corresponding $REC/logs files. Preserve all evidence. Do not alter
the data-bearing archive's tracked work or use its old package.

Updated 2026-12-27 03:18 UTC

- Frozen R138 967f2b39, R134-supported. Opt-in only, not default.
  R222 confirmed 8/8 original CLI results. Simulations R149-152,
  YGOB R158 and later transfer panels are NOT tuning sets. Read
  BEST_CONFIG.json and R492,493. Confirmed five-panel point gains,
  not universal P preservation. Use R466/487, R510/511 as stress tests.
  Keep the clean reserve sealed. R273b, R330, R560b/562 for limitations.
- R179 36/36 audited (108115). R613 paired overhead. Do not pair
  with archived OF3 timings. R614 follow-up on 4p Seq only.
- Release R540 f9409c9d, R541/542 original 109030/033 failed before
  inference; evidence retained. STRICTLY SEQUENTIAL direct fresh_cli
  launch 109279..290, A B audit C D audit E F audit G H audit,
  where each pair is Seq,Phy, datasets OB,QfO,Three,YGOB. Recheck
  release_check.py receipts for R542. Not additional timings.
  R614 109302..310 after 109290, audit 109311. Check disk (keep 180
  GiB free), monitor each dependency. Do not duplicate jobs.
- R541A and B complete, R542 ob exact, R541C active 109282.
  Validate production pairs with deployment_report.py (read-only:
  python deployment_report.py R542 --check ob); collect full R542
  then R615 separately. Never pair R614 or R179 to earlier OF.
- Scientific selection CLOSED after R642. R616..643 tested
  synchronization, forced links and dropout robustness. No trial
  qualifies. Bounds R560b/562, R633b/634 and R639 are conditional.
  R644c audited descriptive gain origins after two preflights.
  Keep reserved seeds 732615xx/616xx sealed (no replacement).
- R645..647: tradeoffs through 644, observed_limits, status_audit
  through 109450 (later recheck when deployment complete). Research
  CI queued; latest public application passed. Track both remotes.
  Prepare final REPORT.md, REPRODUCE.md, compact evidence checks,
  BEST_CONFIG.json and BENCHMARK_SUMMARY.tsv. Publish R138 results
  following independent validation; preserve comments and edits.
  No raw files or research items in application repo.
