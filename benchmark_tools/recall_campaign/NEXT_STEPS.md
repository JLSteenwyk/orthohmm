# Resume here

Read GOAL.md and the latest RESEARCH_LOG.md, EXPERIMENTS.tsv,
BENCHMARK_SUMMARY.tsv, BEST_CONFIG.json and REJECTED_EXPERIMENTS.md.
Inspect squeue -h -o '%i %j %T %M %C %R' filtered to oh-r and the
corresponding $REC/logs files. Preserve all evidence. Do not alter
the data-bearing archive's tracked work or use its old package.

Updated 2026-12-27 01:32 UTC

- R138 967f2b39 opt-in only, not default. R222 8/8 identities
  confirmed. R149-152, YGOB and functional endpoints are NOT
  tuning sets. R273b matched comparison, R330 paired OrthoFinder.
  Hold publication updates for final independent validation.
- R179 AB audited 24/36; C 11/12 finished; C12 active; 108103..114; audit 108115.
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
- R506..511 all done; use R510_scores, R511_intervals for transfer
  only. Phy precision point loss in both, see log. No new tuning.
  R514 60768 raw trees checked; R515 108938..940 & R517
  108941..942,108991 (replaces 108943 pending). 108940 failed
  signal 11. R515b sharded OF-guide rerun QfO 109014, OB control
  exact 109015. R516 OB/Three verified 108962/108984. 108991 signal 11.
  R517b 109057, R516b 109081 complete; see R516b_allocation.
- R518..522b: unmodified real trees R519, mid01 R520a, all
  verified; R520a pushed b541d049. R521b isolated timings only,
  R522b passed. R537..9 verified; pushed app 023f9fd4 docs f9409c9d.
  Locked release01; after 108115, R541/2 109030..041 per R540_plan.
  Two R541 correctness lanes afterok 108115 now: C->D and
  A->B->E->F->G->H. R542 after each dataset. Do not duplicate.
  Compare scientific products only, NOT additional timing replicates.
  Do not modify R138. R523 verified, R524a/b complete 108975..980, R525 complete.
  R543..R544p verified. R544c OB 109051 QfO 109055 Three 109058.
  R545..569 verified. R546/554/559/566/569 rejected. R560b and
  R562 establish fixed-candidate limits. R530..531 attribution.
- R532..535b gap signals insufficient. R536 recorded log statuses
  1269 success, 10 explicitly failed through 109013. 758 tests.
- c2672a68 exact startup patch verified R326/7, no change to frozen
  measurements. Monitor CI on both recall branches, scope commits,
  check pushed revisions. Finish complete trade-off reports and
  publication bundle separately in research, never in application.

- Through R588 verified. R574/578/586 Phy no point pass; R581/588
  Seq failed. R583 878 FP identical pairs, not different loci.
  No R589. R590..6 done. R593 rejected. R597..612 verified except
  R599a/b QfO replays pending 109213/216. Need collect diagnostic
  tables AND followup.report for Seq. R601 Seq passed R607/608
  but rejected R610 yeast P. R609 Phy 0/72. No tuning on yeast.
- 846 tests passed frozen01. Finalize tradeoffs/observed_limits
  and status_audit after remaining experiments, itemize frozen vs
  release replay. Report and reproduction guide, then publication
  only after final independent validation. Check remote CI.
