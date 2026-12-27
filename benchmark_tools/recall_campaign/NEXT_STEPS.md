# Resume here

Updated 2026-12-27 21:56 UTC. Read GOAL.md, RESEARCH_LOG.md,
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
   COPY_RECOVERY.md: R812, R813 and R816 observed + no_medium
   completed. R814 111322 started 21:53. Collect R814 response
   qfo, submit R816-no_large after success; R815 neither at >=220
   GiB free, 4 physical cores 32 GiB 3 h frozen01. Then R816-neither.
   For all four R816 cells in order observed no_medium no_large
   neither collect audit scores units changes overlap. R817
   copy_joint.run (only after complete R816). Preserve driver pins.
6. R818..825 completed. Integrate in portable audit with R817.
7. R895 fixed. Keep BEST_CONFIG.json and all original code and
   signature inputs in TIE_EXPOSURE.md through R897. R896 p0-p9
   111086..95; R897 111096..105. Collect attempts and then scores
   artifacts distances in p0..p9 order; R898 tie_effects.run.
8. R909 and R913 locked before relevant outcomes. After R817
   only: R910 split_support.py R910-qfo (1p 24 GiB 90min e5c
   220 GiB free), then masks/units, R911 split_limit and R912
   split_certificate. R914 exchange_qfo.py R914-qfo (1p 24 GiB
   2h **e5c, not frozen01**, verified common.verify; 200 GiB free)
   collect audit scores units. R915 111310 collected and tested;
   R916 exchange_summary after R914. Do not select on simulations.
9. R919a imports failed. R919 111354..6 taxon labels, frozen01,
   collect counts ob three qfo then R920 taxon_sensitivity.run.
   R921 local bridges: withdrawn 111337 pending, corrected package
   validation 111358 frozen01, collect R922 audit scores units qfo.
   R923 bridge_panel.run R924 bridge_check.run. Negative decisions
   go in REJECTED_EXPERIMENTS; no tuning on confirmations.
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

Next available experiment ID R925. Earlier queue history in the
research log and git commits. No automatic promotion from checks.

R925 locked before R922 and R914: SINGLE_GUIDE_COST.md. R926 after R922; R927 all addressed 50/51 histories. R928 summaries. Next R929.

R927 111364 submitted. Collect audit scores work all. R926
guide_qfo.py R926-qfo 1p 24 GiB 2h frozen01 after collecting R922.
Collect audit scores units work qfo then R928 guide_summary.run.
No change to R138 while any secondary analysis is in progress.
R929..932 path quartets (PATH_QUARTETS.md) fixed before running. Next available R933.
R930 111372..4, frozen01 (ob,three,qfo order). Collect graph audit
scores units. R931 path_confirm.py R931-DATASET frozen01, 1p16GiB
2h, collect checks and parts. R932 path_effects.run. See protocol.
R933..936 registered in COPY_PHASE.md before results. Next unused R937.

R815-qfo destination prepared exclusively for this launch on
a second NVMe (local link in REC/results; see log, preserve its
target with the rest of the campaign). R815 still unsubmitted at
22:35. R917 handles the cancelled 111337. R825 packaged already,
include only R817 at collection.
