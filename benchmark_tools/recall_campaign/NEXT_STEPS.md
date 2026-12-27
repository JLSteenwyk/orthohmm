# Resume here

Updated 2026-12-27 13:18 UTC. Read GOAL.md, RESEARCH_LOG.md,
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
  200 GiB for stress work. Check disk before new jobs. Inspect the
  oh-r Slurm jobs and matching REC/logs; leave unrelated work alone.

## Open work

1. Release01 f9409c9d, R540_plan. R541A/B and R542-ob exact.
   R541C failed 109282 (-11) and 110010 (inconsistent repeated
   score). Both archived. R708/R767 exact through refinement;
   R709, R769b..771 passed isolated ranking, scalar and SIMD
   comparisons. R768d 110607 and R772 matched all 8 outputs
   from a primary checkpoint. Failure mechanism still unresolved.
2. 110603 started 11:32:50 UTC, third C from scratch. Then D-H and
   checks 109283..290. Use deployment_report.one("R542") only
   after all four checks. R614 109302..310 after 109290;
   R615 109311. deployment_report.one("R615") on success.
   Do not use other_reports for R542/R615. Verify ledger and
   timings; never substitute a checkpoint result for production.
3. Stock installed wheel control: R742c and first three R743
   complete. 110455 QfO failed (R743a stock Phy signal 11); preserved,
   R808 checked. Fresh identical QfO retry 110740 active. Collect R743 replay layers for
   ob three ygob qfo, then stock_summary.run() as R744.
   Primary hits and unrooted trees reused. Not fresh timings.
4. BROAD_PROTOCOL.md R702 preregistered before generation. R703,
   R704, R750/751 and R765 done. R705 p0..5 complete; p6..7
   110047..48. R706 and independent R752 afterok by history.
   Do not edit pinned drivers, BEST_CONFIG.json or regeneration
   inputs while active. Collect R705 attempts; R706 scores
   changes support origins; R752 counts, p0 through p7. Run
   broad_report (R707), dense_inventory (R753), dense_errors
   (R755), broad_contributions (R766), then R754 isolated packet.
5. R659..665, R666b, R747..749 and R756..764 complete. R749
   isolated ZIP verified, 272 files and 13 report tables. R748
   combined policy vs R757 matched-policy effects are different.
   R773..777 linked functional readbacks and direct support in
   either search. R778 supersedes R749 with 289 files and
   13 report tables. No retuning and no FAS resampling.
6. Extend portable checks, REPORT.md and REPRODUCE.md. Re-run
   allocation_audit (R655) and status_audit (R647) through the
   last allocation with new identifiers, review remaining gaps,
   update BEST_CONFIG.json with hash continuity and produce final
   deterministic ZIP. Verify targeted and full tests, push each
   validated group, check remote refs and CI.
7. No manuscript or figure edits until final independent validation.
   Then update the same live document, tables and supplement. Read
   comments again first. Preserve authorship, comments and edits,
   Iris, Arial, scientific writing and plotting conventions. Make
   opt-in explicit; preserve all four historical OrthoHMM2 and
   OrthoFinder study arms in reproducibility files. Do not replace
   the archival Table_S4.tsv used in frozen checks.
8. R779 tests restored collector and process-pool order on R767 + R768d data.
   R779 handoff exact, 3 orderings. R780 protocol e3e1df05. R781
   complete; R782 110623..632 p0..9 active afterok p(i-2). Do NOT
   change BEST_CONFIG.json, R781 driver or representation_runs.py
   before these and R783 110662..671 finish. 2 chains after p8, p9.
   R782 collect attempts; R783 scores + contrasts (full artifact
   ledger stays in results). R784 then summarizes. See RESEARCH_LOG.md.
9. R785 fixed-branch diagnostic; R786 complete. R788 failed CLI
   parser, R788b complete. R787 branch_summary and R790 copy_account
   after R706. R789 and R789b passed. R791 94a3f9fe locked.
   R792-p0 110688, p1..p7 110697..703 afterok, R793-p0 110706;
   p0 passed, p1..7 110718..724. Do not edit driver, lock,
   BEST_CONFIG or supporting hashes. Collect R792 attempts and
   R793 scores changes channels trees then copy_effects.run R794.
   Do not change the R702 design or infer accuracy
   from raw co-membership.
10. R796 423f9b62. R797 110717 active, R798 110729 afterok.
    Collect trees for each (qfo) before R799 12p48GiB 3h with
    parents R797 R798. Require 220 GiB free. Read log for commands.
    R800 observed passed; no_medium and no_large 110730..731
    afterok R797/798. R802/803 110732..733 official (after R800
    per cell). Run R800-neither after R799; R804 after that and
    R803. Collect R800 scores units flows audit on observed no_medium
    no_large neither; R801 copy_factorial.run(). Never collect
    R802-804 with other_reports: use R805 copy_official.collect().
    Do not edit copy_demand, copy_phy, copy_calls or their source
    checks. No scoring of incomplete arms. 1,282 tests. See log.
11. R806-807 retrospective screen coverage complete. Both tables
    in audit list, reproduce using full research checkout. No change
    to the locked evaluation or method. R793 p0..2 passed. R782
    p0,p1 completed, R783 readback still pending.
12. R809 all-candidate secondary numerical check, release01,
    4 cores 110741 native then 110742 scalar. R810 one core
    110751 after both. Collect R809 blocks checks choices on native
    scalar; R810 parity blocks on qfo. Keep scripts unchanged while
    active. These are checks, not evidence of R541C timings or
    resolution of prior failures. See log.

13. R811 locked. Read COPY_RECOVERY.md. Implement R812 (observed)
    with R138 and ensure full R139 match first. R813..815 require
    matched R797..799 parents. See R811_plan. Not a new method.

R811b binding addendum COPY_RECOVERY_ROOTS.md. Separate root
    choice from joins; use R530 hashes for all four stages.
14. R811c 110777 (archived controls) and R812 110774 (R139
    rebuild) queued. Collect R811c scores changes overlap units
    (qfo); R812 response (qfo), then copy_responses.py R816-observed
    R812. Enforce both before R813-815. Launch those sequentially
    after matched parents and with enough space (see R811). Use
    R816-no_medium R813, R816-no_large R814 and R816-neither R815,
    checking parent tables before launch. Collect R816 audit scores
    units changes overlap on policy labels, then copy_joint.run()
    for R817 once R800 recorded. No change to selection.
15. R818 COPY_GUIDES.md, R819 110782 positive control, e5c 2p
    32 GiB. R819 guides (qfo). Preserve copy_guides.py unchanged.
    R820..823 swaps only after R819 and R799, if the guide hashes
    differ as specified. Implement paired readback and decomposition
    R824..825 (local only). R796 owns the official comparison.
16. R797 accepted. R798 and R800-no_medium started; R811c exact.
    R824 readback copy_guide_scores.py R824-active then R824-inactive
    only on complete paired cells, after respective guides and R800
    tables. Collect audit scores units moves; copy_guide_effects.run()
    R825 against R801 on full input. See R818 protocol for identities.
17. R819 6/6 exact. R798 guide differs from observed (preliminary
    read before final checks); wait for R799 before supplying swaps.
    R826..R829: raw reference check for all ten configuration rows,
    two control arms, and four YGOB results. R828 110798 passed.
    R827 Slurm 110794..797 (ob three ygob qfo) collect scores after
    all finish. Keep raw_* and direct_* readers and R826_sources
    unchanged until all readers pass. Finish raw_compare.py (R829)
    and isolated ZIP replay R830. Do not distribute raw input files.
18. R792 and R793 collected; R794 requires R706/R790 all 8.
    R827 and R829 verified all 64 rows and 4116 family vectors.
    R830 compact ZIP in progress. R805 waits for all official arms;
    R802 nextflow active (final FAS job at 14:04).

R830 verified, SHA256 in log. R792 and R793 all complete.
R705 p7 active 110048. R798, R802, R743, R809, R782 and R541C
continue; verify receipts. Next packet R754 after R752 and R794.
R831 interim audit passed. After final jobs incl R542 and R615
use close_attempts.run(fresh_ID,last_Slurm_ID) and include the
extension with R647/R655. Ensure no unclassified new allocations.

R831..835 passed except explicitly recorded R833a, R834.
Stock retry 110740 R743b failed one hit and one link low with
eight identical Seq products; no paired result. R836 110817
trace-enabled stock rerun via stock_observed.py, 4p 32 GiB,
under identical acceptance checks. Inspect worker logs and trace
in results/R836-qfo. Require R837 evidence check and list
instrumentation explicitly before assembling R744. R809 and
R810 exact. R812 110774 active. R541C finished primary search.
Include second_balance and R834b aggregate checks in R754.
R541C 110603 completed, eight files match frozen digest;
D 109283 active since 14:49 UTC. No cause established for
prior errors. R812 tree replay in progress. R802 complete,
R805 requires all controls. R837 after R836 110817; can
preflight seq separately via stock_parity.py R837a-qfo R836 seq.
R838-840 verified. R839 uses per-score-unit maximum matching,
R840 direct-only limits; never compare these to a fitted model
as predictions. Include R840 in next portable packet.
R841 protocol: direct HMM score ordering, before R842..844.
Keep this diagnostic separate from predictive trials.

R841-844 passed; see DIRECT_LIMITS.md. R812 110774 and
R816 observed 110846 verified; wait for R799 before R813..15
and guide controls. R705 final comparator running. R541D active.
Current science remains R138. Next ID R845.
15:17 UTC. All R705..707, R752..753, R755, R766, R787, R790,
R794 verified. R754 isolation running. R845a 110854 failed
noninvertible after reverse layout, R846 no input mismatch,
R845 packed 110855 exact, 110859 reverse repeating, R847 scheduled
afterany for an independent pre/post check. Next R848. Do not
alter R780 signatures before R783 or any QfO probe while running.
R848 independent disk check agreed, including 0/20 significance.
R849 110873 observation only. R850a/b 110876..77 two unchanged
R847 repeats. Next ID R851. Stock R836 and R541D in progress.
R849 all 1575 comparisons stable. R851 110878 low-allocation checksum-only observer active. Next R852.
R850a passed; b flagged 64 in-memory E differences. R851 stopped
by signal 11. R852a..e 110879..883 numerical repeat checks; any
signal record in R*_failure.tsv not jobs; preserve host limits.
R853 next, do not modify release01 or active scripts.
R852a 3 exact repeats, R852b first change before block-15 scoring. R853a/b 110884..885 per-stage probes. Next R854.
R852b,c,d changed held arrays before call 15 (rep0), 18 and 7 (rep1). R853a archived passes, b live ongoing. R854 110887 emission check. Next ID R855.
