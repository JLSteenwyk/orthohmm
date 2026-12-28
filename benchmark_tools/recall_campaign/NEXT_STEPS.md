# Resume here

Updated 2026-12-28 03:45 UTC. Read GOAL.md, RESEARCH_LOG.md,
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

1. Release R540 (f9409c9d, release01). R542 OB and QfO passed
   both modes. Preserve two excluded R541C Seq launches 109282,
   110010. Third 110603 and D 109283 verified (109284).
   Three Kingdoms and YGOB 109285..290 (E exit 0, F active) with R614
   109302..310 after 109290 and R615 109311. Check single datasets
   with deployment_report.one("R542",check="three") etc. Run
   deployment_report.one("R542") without check once all four
   complete and one("R615") after 109311, not other_reports.
   Then release_products.run() R977, startup_cost.run() R978 per
   FINAL_COHORTS.md. Preserve separate comparison windows.
2. R944..947, R956..958 and R983..987 complete. R986 111531
   matched all blocks. Use stable integer sort and sparse offset
   (application 508da156). No inference change. f5425f28,
   45da20b4 and 508da156 pushed. CI 52218389283 queued.
   Retain R836 and failed attempts; no attribution of a cause.
3. Validation build integrity01, stamp in private integrity01.json
   SHA256 39a59dead3269485a2d0a0521625dd70606b91797e1dc82009a5c35e638a10d6.
   R959 JIT and fallback and Sphinx -W passed. R960 111545,
   111557, 111547 verified. R960a 111546 wrong tools preserved.
   R961 guard01 app 508da156 research c60e186e. R962 111593
   after R615 109311. R962a 111566 cancelled pre-launch due to
   extra GNU time process. Call direct_receipts.export_guard(), run R998
   guard_receipts.run(). Compact verification only.
4. R979 1855 research tests on dbd2b19b, inventory confirmed.
   Rerun after research edits. Then R981..2 LATE_HISTORY.md.
   Before inventory, both application and research histories must
   be available in this checkout. R981 experiment_history.py
   R981-all RESEARCH_SHA APPLICATION_SHA; R982 late_receipts.py
   R982-all LAST_ID_AT_SNAPSHOT (~1 CPU 8 GiB each). Collect
   registry/scripts/assets and history/drivers respectively.
5. After all other Slurm entries are collected, close_attempts.run(
   "R917", LAST_JOB_ID) and allocation_summary.run() (R918).
   Join snapshots R647 and R655 by job, do not sum them. Then
   late_receipts.reconcile(). Resolve outstanding decisions in
   EXPERIMENTS.tsv. BEST_CONFIG.json is an input to R704/R780/R895,
   now complete; preserve the prior file hash and revision when
   recording the final deployment status. Do not change the settings.
6. Update the report, replay scripts, portable archive and isolated
   reader. R976 tested an earlier packet at 5b22acd3. R911,
   R912, R916, R947, R951, R954, R955, R958, R967, R972 read back
   in the later source. Verification against 22 tables passed.
   Include the deployment, cost and final job accounting separately.
7. Manuscript/figures after checks only. Iris, Arial and scientific
   writing guidance. Scripts in manuscript/orthohmm2_recovery;
   retain original S4 snapshot. Preserve user edits and comments,
   5 native tables, title, single author and no first person.
   Check source quantities, captions and all exports. Refresh live
   manuscript and comment state before writing; no live edits yet.

## Closed since the R894 snapshot

R742/743 and R744 stock comparison: four paired inputs, no QfO
confirmation. R836 conflict retained. Separate controlled R892
matched R139/R144 in downstream execution only. See REPRODUCE.md
on archival export of moved duplicate checkpoints. No substitutions.

R780..784, R888, R895..898 and R968..972 complete. All 1600 initial
CLI checks, 1280 tie interventions, 12 targeted row switches. No
claim of name invariance. R963..967 did not qualify. R909..916,
R919..955 scientific diagnostics complete; committed readers,
timings, counts and limitations, no promotion. The official QfO
recheck agreed on 27 values (R805). No new reserved cases used.
See RESEARCH_LOG.md and REJECTED_EXPERIMENTS.md. R988..990 verified.
R991..993 complete. R993 matched marginal counts and identified
losses after donor offers. R138 still fixed. R994..997 verified;
tiered failed VGNC and TreeFam-A precision. Keep R541, R614, R962
and CI monitoring active.
R999..1002 verified; rejected. Next free R1003. Keep raw logs and scripts with the registered IDs.
R1003..1005 verified. Preserve the distinction between aggregate
improvement and precision on each endpoint. Next R1006.
R1006..1007 checked against all three frozen CPU installations.
Supplementary Methods and their links verified. Next free R1008.
R1008 direct comparison locked. After 111593 use R1009, R1010,
R1011 (DIRECT_WINDOW.md). New timing study, keep separate from
all earlier numbers. Next available R1012.

R1009 A1..D4 queued 111610..111625 dependent on 111593.
R1010 direct_review.py after D4, export via direct_review.export().
R1009_records has direct monitor receipts (no GNU time).
Do not change the locked launch files while the series is active.

111628 R1010 after 111625. Collect only when the four complete
blocks and readback are done. For the ledger R917 has direct
receipt support. Verify no outstanding jobs before final export.
R1012 frozen, R1013..R1016 reserved for the yeast overlap check.
Do not tune or rerun predictions. New ledger entry after R1016 is R1017.

After 111640, 111647, 111648 finish collect R1013 exact/changes,
R1014 checks/classes, R1015 profiles/units/scores/changes (ygob);
only then run yeast_summary.py R1016-ygob (1 CPU 16 GiB, hour).
Collect effects and replay the four comparisons per stratum.
R1017 final test still reserved.
R1018 frozen. R1019 readback and R1020 summary after registration.
R1017 still reserved for final tests. Next unassigned R1021.

R1019/R1020 completed. R1018 and the method map included in
the arithmetic archive. S9h/i in the private draft, 23 verified
report tables. R1013 analysis running. R1017 reserved. Next
unused R1021. Do not modify frozen code or timing inputs.
R1021 source kit validated (111678). No published deposit or DOI.
R1017 still reserved. Next unused R1022. See REPRODUCE.md section 15.
R1022..25 done. R1023 111684 regenerated and verified all inputs.
Keep historical Xeno.fa.gz. See INPUT_REPLAY.md. Next free R1026.
R1017 still reserved for final research tests.

R542 Three verified (109287). G 109288 done; H 109289 active.
Yeast overlap R1013..16 and S5d-i complete. See YEAST_MIX.md for
R1026 post hoc plan triggered by pooled precision loss exceeding
either stratum loss. Next R1027 raw count, R1028 compact replay.
R1017 still reserved. See REPRODUCE.md section 8 for R661/819/812
copies and verified working links. Do not remove either copy.

R1027..1028 complete. Independent composition readback and cross
tables verified. No new mask for selection. R1017 remains reserved.
Next unassigned R1029; no new modeling from the exposed tests.
R541H 109289 active; G 109288 successful. Follow prior R542/R615
instructions. Next report updates: R542/R977, R615/R978, R962/R998
and R1009..11. Recheck late registry after the results commits.

R1029/30: preflight evidence export for the current 17 plates. R1031
reserved for final clean render with S13. Keep the author review
files private. Allow 1 CPU, 8 GiB and less than 0.2 GiB temporary space.
Use collect('R1030',['all'],['products']) only after verification.

R1029 and R1030 verified. See section 7 of REPRODUCE.md. After adding
the timing results and Figure S13, add direct_panel to the plot paths
and RENDER list; update products and count test. Lock R1031 against
the actual published plates, not the provisional hashes in R1030.
Follow with R1017 final validation. Keep all these results separate
from biological checks.

R541/R542/R977 done for all four panels. Keep 109282/110010 and
pre-inference launch failures 109030/109033. No substitution for
R138. See REPORT.md. R614 started with 109302, R615 109311 follows
the nine launches. Then R962, R1009, R1010 and final checks as above.
REPRODUCE section 17 covers R542 and R615. For the next report use
deployment_report.one("R615"), startup_cost.run(), then portable
readback of R978. No changes to the original implementation outputs.
