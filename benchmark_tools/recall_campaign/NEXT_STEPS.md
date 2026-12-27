# Resume here

Updated 2026-12-27 18:50 UTC. Read GOAL.md, RESEARCH_LOG.md,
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
5. COPY_QFO.md R796: R797/R798 collected. R799 111161 active,
   then R800-neither 111162 and official R804 111163 after both
   that and R803 110733. R800 other three arms complete. R801
   copy_factorial after all four; copy_official.collect for R805
   after R802..4. Always retain failed outcomes and exact job IDs.
6. R811,c R812, R816-observed and R819 verified. Follow the
   recovery and guide control protocols after R799_jobs.tsv,
   R813-815 with R816 by arm; R820..823 then R824 both conditions.
   R817 copy_joint and R825 copy_guide_effects need R800. No changes
   to the pinned copy drivers until complete. Post hoc only.
7. R845..865 R873 R878..880 numerical controls complete. Stock
   attempts R861e,i stopped, sentinel is research only. No causal
   claim. R891 research-only two-mode workflow challenge active;
   no substitution in R744 or final outcomes.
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

R866..877, R882..887 complete. Cite PRODUCT_PATHS.md, R885_losses,
R887_effects in report. No change to selected methods. Next R891.
R890b verified all upstream evidence. R744 records partial observations only for R836.
R891 preregistered; use lookup_challenge.py R892-qfo. Then R893. No stock or R138 substitution.
R892 111052 at 17:36 UTC; R893 after complete trace. R894 isolated passed.
R895: no tuning or mixing feasibility and challenge cells. Keep BEST_CONFIG.json R781 and R782 dependencies unchanged through R897.
R895a 111066; R895b 111071. R896..8 after pilot. Signature 9d915d9856154e91f0391662c9f8ab7ef6638032c46ef6b82fcad4edf7da7984. No edits to R781-3 code, tie_runs/tie_worker/TIE_EXPOSURE, BEST_CONFIG, profile_cli until collected.

R895 pilot passed, excluded from R896. R896 111086..095 and
R897 111096..105 in part order. Two interleaved p0,p2,... and p1,p3,...
chains. Collect attempts R896; scores, artifacts, distances R897.
R898 via tie_effects.run. Keep pins until complete. R893 reader
available after R892_jobs; if failed use limited scopes only.
R138 biology is independently verified. Prepare figures in
manuscript/orthohmm2_recovery, no change to prior inputs or live
text until final checks. Next available experiment ID R899.

18:34 UTC: R798 collected. R799 111161 then R800 neither 111162,
R804 111163. Check R800 no_large 110731, R803 110733. Follow points
5-6 after receipts. Preserve all dependencies. R892 running.
Artifacts in manuscript/orthohmm2_recovery (see README). No Google
write yet. Next experiment ID R899.

18:50 UTC: research report covers R784, R888 and QfO deployment
exceptions. Check tables via tables.py and verify_tables.py in
manuscript/orthohmm2_recovery. Preserve Table_S4.tsv input. Next:
integrate finished component tests, complete the remaining R541/
R542/R614/R615 deployment checks, supplemental methods and figures.
Next available ID R899.
R899 locked secondary-score stress, no selection. R900 runs in frozen01, one CPU, collect scores and checks by dataset, then R901. Next available ID R902.
R902 corrects the R719 YGOB Phy label; use for publication. Next ID R903.
R903 registered fixed-graph readback of the original DIAMOND comparison. R904 search_paths.py R904-history; collect paths, counts, stages and grid. R905 follows. Next R906.
R906 explanatory price calculation, R907..8 after. Next R909.
R907/R908 verified all registered empirical trade-offs. R803 official scores passed: no_large improves VGNC recall but costs precision there and on TreeFam-A. R799 active; no selection from diagnostics.

R799-R801 and R904-R905 readbacks verified. R813 111270 then R814 and R815 after space checks, R816 on each. Guide swaps R820..R823 111271..74. R804 111163 then R805. Next available R909.

R900, R901 complete, including unchanged score controls. R804 R813 R820 waiting for host capacity; R892, R541D and R896 p3/p4 active. R909 next.
R909 locked before R813-815. Run R910 after R817 only, then R911 and R912, no retuning. Next available ID R913.

R892/R893 exact modified postsearch challenge; no substitution. R820 collected. 111270 active R813. 241 GiB free at 20:45 UTC. Verify >=220 before R814, R815, R824 and R910.
R913 preregistered before R814. R914 only after R817; R915 uses full 16 R793 stress cases. R916 follows. Next available ID R917.

R915 111310 pending. R821 collected but commit with R822-823. R914 use frozen01 after R817, exchange_qfo.py R914-qfo. Collect R914 audit scores units, R915 audit scores, R916 exchange_summary.run. Leave BEST_CONFIG pinned. Next available R917.
