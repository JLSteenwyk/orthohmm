# Resume here

Read GOAL.md and the latest RESEARCH_LOG.md, EXPERIMENTS.tsv,
BENCHMARK_SUMMARY.tsv, BEST_CONFIG.json and REJECTED_EXPERIMENTS.md.
Inspect squeue -h -o '%i %j %T %M %C %R' filtered to oh-r and the
corresponding $REC/logs files. Preserve all evidence. Do not alter
the data-bearing archive's tracked work or use its old package.

Updated 2026-12-27 03:47 UTC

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
- R645..649 completed through 109450. R648 controls, all three
  panels and R649 chain checked. Use final_scores.py --write after
  any historical checkpoint rebuild. Recheck status when deployment
  complete. R645 trace 147 screens and 11940 entries.
- R650 lock job 109452. R651 109453+109463..9 Seq, R652
  109454+109470..6 Phy; two serial streams of independent
  OrthoFinder3 simulation comparisons on R147 & R148 *only*.
  Do not edit sim_competitor.py. Plan and R650_jobs.tsv contain
  hashes. R653-all 109496 scheduled after both; R654 via sim_compare_report.collect then .run.
  NOT for selection or timing. R541C remains active.
- R655 allocated attempts through 109450 excluding R541C. R656 all
  selected records linked to 183 completed tasks and verified 720
  children; no inference changes. Re-run allocation_audit with new
  label and latest cutoff after final deployments, keep R655 and
  R647 intact. R653 script pinned; see end of RESEARCH_LOG.
- Check both remotes and CI, campaign tests. Complete REPORT.md,
  REPRODUCE.md, evidence checks and BEST_CONFIG.json. Publish
  validated R138 results only after independent validation; preserve
  comments and user edits. No research artifacts in application.
