# Resume here

Read GOAL.md, RESEARCH_LOG.md, EXPERIMENTS.tsv, BENCHMARK_SUMMARY.tsv,
BEST_CONFIG.json and REJECTED_EXPERIMENTS.md. squeue -h -o '%i %j %T %M %C %R'
filter oh-r. Logs $REC/logs/ and receipts $REC/results/R.../verified.json.
R090-backbone opt-in at bb9626ab in trial10. R108 reclassified development.
R109 (manifest SHA in log) and R111 controls ready for one pre-freeze
recheck. R118 2_few_votes promising for improving transfer, currently
R090-backbone still has best joint gate. R120/123/124 alignment rescue
high marginal FP on small duplicated families, R121 shows split candidates
still very limiting. Next work: investigate lineage-aware copy checks and
alternative tree corrections, profile CLI efficiency before freeze. Only
generate final, additional_large and YGOB after selection, clean upstream
builds and frozen receipt. Launch QfO-Phy first then other fresh inputs
sequentially at 32 physical cores and 128 GiB per job, annotate competing
load. CI 51876375430, 51877639040, 51878172935 and subsequent. Do not mix
trial and frozen e5 paths. No manuscript edits before confirmation.
