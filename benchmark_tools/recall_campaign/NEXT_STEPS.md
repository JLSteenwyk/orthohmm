# Resume here

Updated 2026-12-28 13:25 UTC. Read GOAL.md, RESEARCH_LOG.md,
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

## Current status

The scientific decision has not changed. No further tuning of R138
on these tests. The controls, simulations and implementation builds
remain separate. Do not equate a failed launch with different
completed predictions. See REPORT.md and the source readers before
updating any result.

- R541/R542/R977 complete. The later f9409c9d build reproduced
  266,009 scientific files across four datasets and two modes.
  Preserve the failed QfO inference attempts 109282 and 110010
  and the pre-inference checks 109030/33. R744 stock replays did
  not qualify on QfO. R892 matched under different conditions.
  No claim of universal stability. See REPRODUCE.md section 8 for
  secondary copies of duplicates. Do not remove either copy.
- R614/R615/R978 complete. Three fresh Seq blocks, separate from
  R179. R138/control median wall 1.119, later/control 1.090 and
  later/R138 0.974 (range 0.950 to 1.134). No general speedup claim.
- R959 to R962, R998, R983 to R987 complete. The broader score check
  (508da156) applies even when the repeated hit did not win. This
  changes failure detection, not the selected predictions. Keep
  the earlier integration test environment failure R960a. See
  REPRODUCE.md section 10 for MCL and FAMSA.
- R1012 to R1016, R1026 to R1028: exact yeast overlap did not
  account for the transfer precision loss. Treat R108 as
  development; never pool with the independent R138 tests. The four
  source snapshots (R1021) rebuilt the CPU installation files;
  R1023 to R1025 recovered 118 input FASTAs using archived files.
  Retain the historical Three Kingdoms Xeno.fa.gz.
- The report, overview, REPRODUCE.md and AUDIT.md link the
  evidence. Use R493 for the primary comparison, R679 for the
  restricted optimistic calculation, R906 to R908 for the
  precision trade-off and R1002 for the rejected propagation test.
  R1018 to R1020 trace Phy pair origins. No new default.
  R1029/R1030 were a rehearsal on 17 plates. Preserve the private
  manuscript and its proofs outside git. No live edit yet.

- R962 (111593) verified the guard01 CLI, against R179A02/03
  on 73,266 proteins only. CI 52218389283 green for 508da156.
  R998 checked the compact receipts. R962a withdrawn before start.
- R1032..R1037 confirmed all scores on the 11 disjoint partitions,
  plus seven measures in three published OF3 sheets. Only the
  additional gene-based score showed lower precision on OrthoBench.
  No changes to the original score, ranking or selection.

## Open work

1. R1039 to R1041 complete (GENE_PRECISION.md). Add the
   post-selection sensitivity checks to Table S16 and manuscript
   without replacing the original scores or inferring significance.
2. Sequential R1009 direct comparison (111610..111625, after
   111593), R1010 verification 111628. The design in DIRECT_WINDOW.md
   is fixed. Keep all observations; no cross-study ratios. Export
   with direct_review.export(), then direct_contrasts.run()
   (R1011). Write the efficiency section and include the raw
   records and independent reader in the arithmetic check.
3. Supplementary Table S15 and Figure S13 depend on those results.
   Update the plot list and count in publication_replay and its test,
   rerun checks, Iris, readback, proofs and package. After the final
   18 plates, repeat the clean rebuild as R1031. R1017 remains
   reserved for campaign_tests.py on frozen01 after all edits.
   R979 passed 1855 tests on the earlier dbd2b19b.
4. Complete the source inventory (LATE_HISTORY.md). R981 uses
   explicit research and application SHAs, R982 the last Slurm
   ID before those two inventory jobs. Export registry, scripts,
   assets, history and drivers. Both histories must be available.
   Then close_attempts.run("R917", LAST_JOB_ID) including those
   two jobs, allocation_summary.run() and late_receipts.reconcile().
   Join R647 and R655 by job instead of summing. Keep failures.
5. Check all references in EXPERIMENTS.tsv. Preserve the hash
   of BEST_CONFIG.json at 793da00f before updating the deployment
   status. Do not change selection or reserve inputs. Rebuild and
   check the final portable archive without external files.
   Verify all pushes and GitHub Actions for both branches.
6. After independent results and checks, finish the manuscript,
   keeping the existing Google document, comments, author, style,
   five native tables and existing user edits. Re-read the current
   revision before writing. Use Iris, Arial and the scientific
   writing guides. Only study-specific sources belong in this
   branch. Do not publish or archive private review material.

R1017 and R1031 are reserved. R1043 verified.
R1042: 111835 after R1010 (storage_check.py --collect R1042-all). Collect copies, tree; add R1042 jobs, compact tables and module to the read-only evidence bundle. Storage unit tests used synthetic duplicates only. Next free R1044.

Use the new audit store for R1031 (--with-book, 118 matches), R1017,
R981 and R982. See REPRODUCE.md, section 7. Do not change the paths
of any original results. Include the new audit receipts by value in
local backups. The timings and their protocol do not change.
R1044 is the read-only two-device ablation check. 111942 afterok:111835.
Collect files/all after R1042. R1045 is available for the final
standalone bundle. See log for separate storage, keep both copies.

R1009 A and B ended with direct receipts. Storage work during A3,
B2 and B4 (log) must be disclosed, no effect on eligibility.
R1044 maintenance complete, keep both independent copies. After
111942 collect R1044 files/all and document restore checks. No
additional changes to storage paths are planned.
R1046 afterok R1044, job 112104. Collect files/all and keep the separate archives. R1045 reserved for evidence.

Through D2, 14/16 timing runs exited successfully. D3 active at
13:25 UTC. Project backups overlapped A3, B4, D2 and D3. Keep all
runs. R1044/R1046: the 125 backup archives are on a third private
local volume. No working output moved with those archives.
Retain both forms, include directories by value. Wait for R1010
then R1042, R1044 and R1046 before finalising the inventories.
