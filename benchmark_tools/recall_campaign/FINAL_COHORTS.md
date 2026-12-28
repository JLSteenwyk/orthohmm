# Checking the deployment cohorts

These readers use **existing** prespecified studies. Freeze the
deployment checks separately from the publication's selected method.
Do not create or discard timing replicates here. Both studies run
sequentially under the common run lock. Failed attempts, including
the two R541C attempts, remain in the allocation inventory even
if they have no eligible product file. The check here is not a
claim of reliability on first attempt.

## R977. Release replay

Only after all R542 jobs qualify, collect **once** with
`deployment_report.one("R542")`. A single dataset can be checked
without exporting by supplying `check=dataset`. The scheduled checks
read the underlying scientific files. The separate compact reader
checks the plan, wall-time ordering, build, stage accounting and
fields against R222 and R696, including the hash of the complete
scientific file inventory. Check each dataset in both modes. Here
trees and alignments are aggregate digests, whereas R222 has counts.
Do not treat the existence of the digests as independently rehashing
the original files. Do not pool these results with earlier timings.

## R978. Four-proteome startup contrast

Only after R615, collect with `deployment_report.one("R615")`.
Verify the resource request and all nine R614 runs, including the
version-specific prior R179 products, the three orders per block,
recorded contention and the stage inventories. Check within-block
ratios and independent recomputation of the median, full range and
median absolute deviation. Retain all raw measurements, including
unfavorable results. For each of the three **versions** also report
the per-run wall and CPU time in search for missing taxa and recovery
combined, and the remaining time. Check that these stages are absent
in the control. Stage CPU is the sum reported in the application,
not necessarily equal to task CPU time. Do not add overlapping
stages or attribute remaining differences to these two stages.
Keep R615 separate from R179, the earlier timing panel, the R541
file identity runs, any ranking-only costs and R962.

Run `release_products.run()` (R977), then `startup_cost.run()`
(R978) on the compact tables. Inspect deployment_report and
release_check/small_panel for the raw file checks. The independent
arithmetic is designed to work without any data or installation
outside the portable export. R541, R614, R615 and both tests' plans
and software remain immutable. A failed equality is a discrepancy,
not permission to edit the historical evidence.
