# Resume here

Read GOAL.md, RESEARCH_LOG.md, EXPERIMENTS.tsv, BENCHMARK_SUMMARY.tsv,
BEST_CONFIG.json and REJECTED_EXPERIMENTS.md. All screens development.
Check squeue -h -o '%i %j %T %M %C %R' | rg ' oh-r', logs and receipts.
R008 QfO 106692 -> R011 106746 -> need R0181-qfo and R0201/R0211-qfo,
regenerate tables. R027 QfO 106902 -> R028 106903. R033c QfO 106932
then python screen_report.py R033c. R034b,c 106926/106929 development
sim controls. R036 QfO 106930 -> R037 106931. Collect single-dataset
scores with other_reports.py; do not rely on incomplete jobs.
R040-additive is promising but insufficient. Review DELTAS in R040_scores
and joint ranks via python checkpoints.py. Improve disjoint family repair
and support for high-copy clades. Explore agreement of alternative roots
and guides with HMM evidence. Evaluate simulations and target CPU/RSS.
Use reserved seeds under GOAL.md only at the specified stages, never
tune on final results. No manuscript edits until independent fresh CLI
validation. Keep candidate modes separate.
