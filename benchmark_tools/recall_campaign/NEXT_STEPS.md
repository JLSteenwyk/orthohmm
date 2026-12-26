# Resume here

Read GOAL.md and the latest RESEARCH_LOG.md, EXPERIMENTS.tsv,
BENCHMARK_SUMMARY.tsv, BEST_CONFIG.json and REJECTED_EXPERIMENTS.md.
Inspect squeue -h -o '%i %j %T %M %C %R' filtered to oh-r and the
corresponding $REC/logs files. Preserve all evidence. Do not alter
the data-bearing archive's tracked work or use its old package.

Updated 2026-12-26 22:25 UTC

- R138 967f2b39 opt-in only, not default. R222 8/8 identities
  confirmed. R149-152, YGOB and functional endpoints are NOT
  tuning sets. R273b matched comparison, R330 paired OrthoFinder.
  Hold publication updates for final independent validation.
- R179 AB audited 24/36; C active 108103..114; audit 108115.
  Do not duplicate. Use timing_statistics.py ABC once verified.
- R338 failed R355. R379 passed R384 on 92/120, but
  R385 YGOB dP -.000185485. Reject. R399b 167/168 direct.
- R351 failed R367 dP on 20 taxa, skip R368. R398b 51 FP.
- R360/361 dense guide failed in ordinary turnover. No release.
- R387..390 complete. Reject (0/10).
- R391..396 simulation-calibrated FastTree rejected on
  TreeFam-A. R392b unresolved branches exact in prior seven.
  No R397.
- R400..407 single-copy, duplicate-aware and weak-edge resolution:
  0/354 advance. R408 +.00337747 rejected R411. R409 replay
  exact, 48/48 exposed transfer. All 798 FP different tracks R413.
- R414-416 all done. No precision pass. R417..423: explicit
  Seq complement is not closure. No deployment; YGOB membership dP
  -.000136886. No alternate choices on yeast. 479 local tests.
- R424..429c band failed 16-taxon native P on both rates;
  weak resolution 179/187 new FP. No retuning. R430 verified.
  R431-2 42/408 point only. R433 AB passes R435 WAG but
  rejected R437 LG at 20 taxa moderate. R438 diagnostic. Next
  R439..445 site contrasts. R442 passed exposed 48/48 and exact
  projection. R446 generated, R447-8 all 24 controls valid. R449/450
  fail 3 precision gates, skip R451. R452 8/8 reciprocal
  errors. R457 A+L frozen; R458..463 protocol in log.
  R458/9 WAG LG 37/48 active pass; R460 exact. R462/3 verified, R461 rejects, R467 audit.
  R464-466 complete. R138 precision loss in accelerated cases.
  R484 HMM complement 7584/7630 FP. No re-selection on any of these.
  Use JTT as validation only, not a fresh holdout or for tuning.
  Keep final validation seeds unused.
- R468..475 Seq fails 40-taxon dP. No R474. R476-7b AN+guards fail. R478-80
  nested evidence no activity. R481 triplicate agreement insufficient.
  Keep R169 and transfer gates unchanged. R482/483 verified.
  R485..487 complete all 128. See R487_intervals. R485 exposed
  after R487 for new order diagnostics R497 onwards; see log.
  R494..496 fail transfer, R497b verified. R498 diagnostic registered.
  R488-490b fail on exposed paired simulations. R491 inferred vs true
  guides agree on 298. R492/493 CLI audit exact, use for manuscript
  inputs only after validation.
- R498-505: wide loses precision, R504/5 no justification for
  changed primary search. R501-3 both retries fail P.
  R512/3 119 screens; 7221 full Phy including controls, no new leader.
- R506 sources and ID mappings checked. R507..509 externally held
  out synteny transfer, 108922..933 already scheduled. See log and
  R506_inputs.tsv; R510 109007..8 scheduled. Collect scores sources census
  when ready before R511. No new tuning.
  R514 60768 raw trees checked; R515 108938..940 & R517
  108941..942,108991 (replaces 108943 pending). 108940 failed
  signal 11. R515b sharded OF-guide rerun QfO 109014, OB control
  exact 109015. R516 OB/Three verified 108962/108984. Collect
  R517 roots; R515b completed and collected. Run QfO R516 --of
  R515b after both guides. If 108991 fails use R517b tree_blocks.py
  qfo R517b-qfo oh. See log. No signal-qualified results.
- R518..522b: unmodified real trees R519, mid01 R520a, all
  verified; R520a pushed b541d049. R521b isolated timings only,
  R522b passed. R537..9 verified; pushed app 023f9fd4 docs f9409c9d.
  Locked release01; after 108115, R541/2 109030..041 per R540_plan.
  R542 after each dataset. No duplicate launches.
  Compare scientific products only, NOT additional timing replicates.
  Do not modify R138. R523 verified, R524a/b complete 108975..980, R525 complete.
  R543 verified. R544a failed input. R544b pilot 109048..50.
  See log 22:25. Weigh R544c costs, then R545 R546. No repeats.
  Evaluate conditional reference opportunity only after checks.
- R526..528a verified. R528b complement 108995/6 complete, 108999 running;
  R529 108997..8 and 109000 follows automatically. Collect R528b
  counts then followup.py R529. R530..531 full module audit
  verified; keep all. R169+ gates and no tuning on holdouts.
- R532..535b gap signals insufficient. R536 recorded log statuses
  1269 success, 10 explicitly failed through 109013. 678 tests.
- c2672a68 exact startup patch verified R326/7, no change to frozen
  measurements. Monitor CI on both recall branches, scope commits,
  check pushed revisions. Finish complete trade-off reports and
  publication bundle separately in research, never in application.
