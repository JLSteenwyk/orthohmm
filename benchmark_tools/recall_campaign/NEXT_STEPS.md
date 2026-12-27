# Resume here

Updated 2026-12-27 15:57 UTC. Read GOAL.md, RESEARCH_LOG.md,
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
2. Stock installed worker R742c and R743 OB/Three/YGOB done.
   QfO 110455 and 110740 failed. R836 110817 observed repeat
   uses same scientific gates plus trace. Seq stock completed,
   Phy active. R837a (110900) Seq-only preflight: all passed hits
   agree; four rejected nominations differ (R858). On success
   collect R836 replay layers qfo, R743 replay layers ob three ygob,
   R837 stock_parity.py R837-qfo then collect blocks parity qfo.
   Adapt R744 stock_summary.run() to the split cohorts and disclose
   observer and cached sources, including previously failed attempts.
3. R780 packaging protocol frozen. R782-p0..9 110623..632,
   R783-p0..9 110662..671. No edits to pinned sources,
   BEST_CONFIG.json or R781. Collect R782 attempts, R783 scores
   contrasts. R784 representation_summary.run(). Distinguish
   matched CPU repeats and identifier/order perturbations.
4. Sampling stress R702..707, R750..755, R766, R787, R790 and
   R794 passed; isolated R754 package now 366 files and 15 report
   tables. Direct score controls R838..844 completed. REPORT.md
   has the latest scientific readout.
5. COPY_QFO.md R796: wait for R798 110729 (10h cap, 220 GiB).
   R797 collected. After R798 receipt collect trees, launch R799
   using R797 and R798. R800-observed/no_medium passed, no_large
   110731 dependent; add neither after R799. R801 copy_factorial.
   Official R802 passed, R803 110733 after R800-no_large, launch
   R804 after both R803 and final R800. copy_official.collect for
   R805. Always retain failed outcomes and exact job IDs.
6. R811,c R812, R816-observed and R819 verified. Follow the
   recovery and guide control protocols after R799_jobs.tsv,
   R813-815 with R816 by arm; R820..823 then R824 both conditions.
   R817 copy_joint and R825 copy_guide_effects need R800. No changes
   to the pinned copy drivers until complete. Post hoc only.
7. Numerical controls R845..858. R856a passed. Research zero-row
   lookup R856b..e 110890..893 running sequentially. Collect
   summary and steps on success. R859 stock 110903 and sentinel
   110904 monitor full secondary recovery; collect checks, choices,
   blocks, boundaries. If signalled use R*_failure.tsv and declare
   wall, CPU and RAM there. Record all failures. No causality claims.
8. Production-equivalent tests, coverage, docs and CI have passed
   on f9409c9d. Check every research push. Interim ledger audit
   passed (through 110904, 2195 included plus 21 deferred). Strict
   close_attempts.run with a fresh ID and last allocation after
   R542/R615 and collection of all attempts. Join the extension
   to R655 by job with no duplicate rows. Include R647 status.
9. Update REPORT.md, REPRODUCE.md, BEST_CONFIG.json with hash
   history after pinned readers, extend the portable checks, rerun
   in an isolated extracted ZIP. Keep proof of accepted and rejected
   trials, inputs, code, final commit IDs, matched-arm digests.
10. After independent validation, read the Google Doc and live
    comments again, then update the same manuscript, figures and
    supplement. Iris, Arial and writing guides. Make optional status,
    control order and external precision losses explicit. Do not
    edit the old Table_S4.tsv used by frozen calculations.

Current experimental IDs through R859. Continue at R860.
R860 fixed protocol before R861. R856b matched, c through e progress.
16 consecutive R861 jobs (110909..924 afterany) with order
in stability.plan(), 5e2b3f75. None excluded. Individual jobs.tsv
for each outcome, *_failure.tsv for signals. R862 after collection.
Do not edit stability.signatures() files. Next ID R862.
R861a first process confirmed. R862 stability_cohort.collect(save=True)
after all. R863 scalar reversed exact. R864 profile inventory 110930.
R856c verified. R859-stock passed 1206 checks. R743 receipt
collection excludes QfO as planned. Next R865.
R865 profile_scope.run() after R864. Two of 16 R861 observed.
R856d complete. Continue at R866.
R866 representation constraints plan before R867..870.
R856e R859 both exact. R861a..c preflight passed. R744 summary
adapted for separate observers; preview passed on R742c R743 R837a
and two prior failed attempts. Use R744 only after R836 R837.
R864/5 complete. R867 and R870 checked. R868 110936. R869 after R870; R871 after R868. No retuning.
R871 requires R868. R872 fixed for joint feasibility before R874.
R861e failed, norm before take, R873 quantify all archived event records later. R861d passed. Continue at R873.
R873 after R862 via one release01 CPU. R874,R875 passed. R876 110959
then R877. R878 protocol, then R879 archived_profiles.py. R861e+i changed norm.
R876 and R877 complete. Next R879 after preregistration commit.
R879 archived_profiles.run, signatures include stability_cohort.py
as well as the R861 pins. Keep them unchanged.
R879 110977 via archived_profiles.py. R861k/l verified. R882 110999; R883 and evidence packaging after collection. No effect on selection.
R882 R883 passed 18 checks. R884 111009 paired path readback then R885. Keep R861/R879 signatures unchanged.

R884 and R885 done. R861m passed. R886: matched sensitivity of
reported memberships to later root HOG tables (secondary, no change to
benchmarks), including checked input aliases and singleton padding.
Keep PRODUCT_PATHS.md unchanged until evidence is packaged.
Track R836 (R837b after trace), R861 then R862/R873, R879 then
R880, R782 then R783/R784, R798 then R799 onwards.
