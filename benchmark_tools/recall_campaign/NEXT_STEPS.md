# Resume here

Updated 2026-12-28 01:23 UTC. Read GOAL.md, RESEARCH_LOG.md,
EXPERIMENTS.tsv, BENCHMARK_SUMMARY.tsv, BEST_CONFIG.json,
REJECTED_EXPERIMENTS.md, REPORT.md and this file. Superseded
queue notes are in git history and the dated research log.

## Decision and scope

- R138 (967f2b39, R134-supported) remains locked, opt-in only.
  Compare to e5c44d89 canonical control and keep the historical
  manuscript order separate. Check R000 for the acceptance
  protocol, R222 for eight fresh products, R492/R493/R648 for
  comparisons and R645/R646 for 11,940 screening entries.
- Do not tune on confirmation or post-selection panels. Preserve
  unexamined reserve seeds. R175, R719 and R721 separate annotation
  coverage from agreement; R695 aggregate intervals are conditional.
  Gains on development do not imply general precision preservation.
- R179 and prior OrthoFinder timings are different windows.
  R713 quantifies load shifts. Never divide across timing panels.
  R541 is implementation verification, not a timing replicate.
- Keep application and research branches separate. Never change the
  data-bearing archive's source checkout. Raw data, logs and failed
  attempts stay outside git. Preserve the 180 GiB deployment floor,
  200 GiB for stress work and 220 GiB for QfO ablations. Check disk before new jobs. Inspect the
  oh-r Slurm jobs and matching REC/logs; leave unrelated work alone.

## Open work

1. R540 production package f9409c9d (release01). R541A/B and
   R542-ob verified; QfO Seq third attempt 110603 matched all 8
   outputs. Keep failed attempts 109282 and 110010. D-H and
   checks 109283..290 in sequence (D active); R614 109302..310
   after 109290, R615 109311. deployment_report.one("R542")
   and one("R615") only on complete success; not other_reports.
   Check individual studies against original ledger and preserve
   separate timing cohorts. No replacement of R138 biology.
2. R742c/R743 OB4/OB/Three/YGOB recovered. Three QfO replay
   exclusions R743a,b,R836. Preserve R836-qfo in place. R837a,b
   limited observations, R889b conflicts, R890b input boundary,
   R744 separate inventory. No stock QfO two-mode confirmation.
3. R780..784/R888 finished all 1600 and 2080 contrasts. Preserve
   original installation, inputs, hashes. No new method selection.
4. Sampling stress R702..707, R750..755, R766, R787, R790 and
   R794 passed; isolated R894 package tested 448 files and 17 report
   tables. Direct score controls R838..844 completed. REPORT.md
   has the latest scientific readout.
5. R795-805 complete. R805 official QfO matched all 27 values.
   R812..814 complete. R815 neither 111391 complete on second volume
   (see storage note). R816 all four cells, R817 effects complete.
6. R817, R824, R825 integrated in packet, S11d-h, S12e-f exported.
   Workbook verification passed 55 panels. Keep earlier archives.
7. R895..898 complete; both directions and all 1280 jobs checked.
   480 shams matched. Five residual Phy differences on 70 cases.
   Keep R780/895 source signatures and inputs; R898 in packet.
8. R909 and R913 locked before relevant outcomes. After R817
   only: R910 submitted 111500 split_support.py R910-qfo (1p 24 GiB 90min e5c
   220 GiB free), then masks/units, R911 split_limit and R912
   split_certificate. R914 submitted 111501 exchange_qfo.py R914-qfo (1p 24 GiB
   2h **e5c, not frozen01**, verified common.verify; 200 GiB free)
   collect audit scores units. R915 111310 collected and tested;
   R916 exchange_summary after R914. Do not select on simulations.
9. R919..924 collected, checked and added to portable audit.
   R921 rejected. Keep R919a and R922a in attempt ledger.
10. After all new Slurm attempts and deployment evidence are
    collected, close_attempts.run("R917", LAST_JOB_ID), R918
    allocation_summary.run. Join extension to R647 and R655 by
    job, never add snapshots. Check all local tests and GitHub CI.
11. R866..894 complete. Update REPORT, reproducibility, packet and
    run an isolated audit on extracted material. BEST_CONFIG hash
    history only after all pins clear. R138 is independently
    verified. Rebuild the publication figures and tables (Iris,
    Arial, scientific writing guide) in manuscript/orthohmm2_recovery.
    Preserve the original Table_S4.tsv. Refresh Google Doc and
    comments before applying the private draft, preserve all anchors,
    user edits, single author, no first-person language, 5 native
    tables. Verify images, references and exported text. No live
    document edits yet.

12. R925..932 completed and in the reader. Negative results in
    REJECTED_EXPERIMENTS and REPORT. No retuning.
13. R933..936 COPY_PHASE.md. R934 111393..5 and R935
    111440..2 complete. R936 rejected and in portable reader.
    Leave path_quartets, path_trial and phase_graph unchanged.

R815-qfo fresh destination on second NVMe (local link in REC/results).
Preserve both directories, archive actual contents, not just link.
R917 handles the withdrawn 111337. Shared CPUs busy, monitor the
queue as jobs finish, do not change competing work.
R937..940 DONOR_PRUNING.md. 111417 and 111453 verified. R940
rejected, report and portable reader updated. Leave donor
scripts pinned through R953. For both
failed Seq attempts the graph and three hit arrays are linked
to separate verified copies on a second volume. Export by value
(REPRODUCE). Same for R768c arrays, R768d arrays and graph.
Same for R892 QfO both modes after completion. 228.5 GiB free
locally at 00:48.
R941..943 complete; R942/R943 in audit packet. Simultaneous
omissions bound F1 but not precision losses; preserve the
distinction.
R944..947 HIT_AGREEMENT.md nonleader numerical check. Use release01
on R769b, never modify that copy or the benchmark prompts. This
checks repeat agreement, not a remedy for numerical instability.
R945 111439 completed and collected. R946-all 111473 (release01 +
separate modules; new hashes). Do not change application files
until R946 completes. Retain both original application freezes.
R948..951 DUAL_WITNESSES.md. Registered before R938 scores.
111452 R949 collected. 111484 R950-qfo submitted 1 CPU 24 GiB
2h 200 GiB free frozen01 witness_check.py; collect checks and overlap;
witness_effects.run R951. Preserve producer scripts through R950,
including donor_trial, donor_pruning, donor_check, path_quartets,
phase_graph and path_trial. Next R952.
R952..955 COMPONENT_WITNESSES.md. R953 after complete R950,
frozen01 1 CPU 24 GiB 2h 200 GiB free, component_trial.py R953-qfo.
Collect audit summary labels scores units checks, R954 component_limit,
R955 component_effects after. Never export a label-selected subset.
Next R956.
R956..962 GUARD_RELEASE.md fixed before R945. Consider compact
packed integer order, sparse prior-offset equivalent if triggered.
R959-R962 tests and application checks only. Never modify release01.
R962 after R615 109311. R959 candidate build with clean local
commit and status validation, mode jit/fallback and guard_contract.
R960 guard_suites.py execute; collect via same script not generic
collector. Freeze status frozen only after push and testing. R961
guard_freeze.register and R962-ob4 fresh CLI follows w/ recovered
Seq and Phy under one lock. Next R963.
R963..967 MEDIAN_BOUNDARY.md. R964 111460-62 done; R965 111491..3. R964..966 use frozen01 ob three
qfo, R965 only extra inclusive requests. R967 compact. Next R968.
R968..972 TREE_ORDER.md. Keep R895 and R780 inputs and drivers
pinned until R971; do not update BEST_CONFIG before then. No
application changes to the installed R724 build. R969-all 111467
queued, frozen01. Collect cases plans grid, then supply the
tree_order_runs.signature() to tree_order_runs.py R970-all (4
CPUs 8 GiB 90 min frozen01), collect attempts. R971-all
tree_order_scores.py (1 CPU 8 GiB 45 min frozen01), collect scores
artifacts contrasts. R972 tree_order_summary.run. Next R973.
R973..975 RECOVERY_MARGIN.md completed, exact arithmetic agrees;
readers and 21 report cards verified. Next R976.
R976 isolated audit passed with 756 files and 21 report tables at
5b22acd3. Regenerate after new results. Next R977.
R977,978 FINAL_COHORTS.md: read from compact tables only after
R542 and R615 deployed readers, not additional timing runs.
Next R979.
R979 campaign_tests.py R979-all frozen01 1 CPU 16 GiB. Do not edit existing campaign *.py while running. Collect results. Next R980.
R969 111467 complete. R970 111508, c931164c6fe8077fecaab8bd2bc0388fbcec6356bd35caeb23d5d15afe4c6b6f. R979 111507.
R980..982 LATE_HISTORY.md. Only after R979 update experiment_history.py;
after application checks record the cutoff ID and both commits for R981.
Include R981/2 in the final R917 ledger; tie R982 to R917. Next R983.
