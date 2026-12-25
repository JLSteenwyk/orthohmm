# Resume here

Read GOAL.md, RESEARCH_LOG.md and EXPERIMENTS.tsv before continuing.
R001-R007 verified, R009 complete; see R009_screen.tsv for point gates.
R008 full secondary search jobs 106690 three, 106691 ob, 106692 qfo.
R010 trees jobs 106735 qfo, 106736 ob, 106737 three. Score calls.npz,
audit event, confidence, cap, alignment and marker sensitivity.
R011 checks of R008 jobs 106744 ob passed /106745 three /106746 qfo.
Inspect REC/logs and receipts; do not consume failed/incomplete products.
R012-R014 analyzed. R015 score jobs 106793,106795,106796 after R010;
R016 Seq hierarchy 106807-9; R017 control + graph replays 106822-6;
R018 disjoint multi-copy tests 106837-41. R017z control should be identical.
Monitor Slurm logs: squeue -h -o '%i %j %T %M %C %R' | rg ' oh-r'.
Summarize via python screen_report.py R016 etc once all three receipts
complete. R0180, R0181 mean no/one extra hit. Next try efficient seed
channel, profile quality, alternative clustering / tree policies and
combinations of approaches. R009 alone insufficient.
Keep Seq and Phy baselines distinct and confirm full end-to-end calls.
Leave the manuscript and held-out seeds alone during development.
