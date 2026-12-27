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
- R657b 109558 clean CPU wheels release f9409c9d; R658
  109562 avx4, 109563 scalar1nojit, 109564 avx1, 109565 scalar4.
  Don't modify wheel_build.py or wheel_replay.py while active.
  Collect replay (datasets avx4 scalar1nojit avx1 scalar4), then
  wheel_check.py. Installation contrast only; not new validation data.
- R659 verified. R660 YGOB 109609, QfO 109613, Three 109614, OB
  109615 follows Three (afterany). R661 pilot YGOB 109608.
  See RESEARCH_LOG for R661 other controls and R662..666 plans.
  Never edit expansion_inputs.py / expansion_phy.py; pinned.
  Check inputs, species trees, raw re-use and outputs before reporting.
  No tuning or re-opening selection. R541 and R614 priority.
- R651 complete, R652 last batch running, 109496 pending.
  R658 109563 remaining last two 16-taxon checks.
- R651..4 and R658 complete, simulation paired effects in
  R654_contrasts, all 24 CPU wheel checks identical. R660..665
  done on YGOB only. R661 109662 QfO running, Three and OB
  follow. Other R662..665 queue: Three 109692..695, OB 109696..699,
  QfO 109700..703. R666 109704 Nextflow after R662-QfO.
- R667 all raw sources rehashed. R668 OB/Three completed;
  QfO 109672. Collect scores units agreement after all with
  other_reports, then R669 and R670. Do not edit matched_calls.py.

- R667..670 done. 109720/109731 R671; check margins against
  R653 and R654 before reporting. Do not retune.
- R671/2 done. R673..677 diagnostic design recorded before
  new exposures. Frozen method and reserved seeds unchanged.
  Use the 35 R102/R108 already exposed development cases only.
- R673b lock 109775 (SHA in R673b_jobs), R674b R675b R676 in
  two 4p chains from 109777/109780 through 109795. Verify 5
  p0..4 per arm. Do not edit filter_bound.py filter_trial.py.
  R661 expanded controls identical all four cohorts; R660 underway.
