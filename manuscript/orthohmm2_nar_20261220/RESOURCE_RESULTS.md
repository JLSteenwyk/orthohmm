# Resource and reproducibility supplement, 25 December 2026

This S7 supersedes the earlier 27-attempt panel. Use the speed_campaign
RUNS.md protocol (head35/panel, research c86e4b8f; head35/verify36,
research e366d8b9). Builds 376c0a70 and e5c44d89; OrthoFinder 3.1.5.
The archived three-proteome generation comparison in S2 is separate.

From this directory with Arial and the environment described in README.md:

    python resource_figure.py .
    python resource_figure.py output --reports "$PANEL/report-101939.json" "$VERIFY/report-102113.json"
    python audit_orthofinder.py "$PANEL"

The first command uses Table_S1.tsv alone. The second rebuilds S1 and
S2 and the plot from the two successful audits. The last prints S3 from
the raw tables and validation records. Use the raw audits for validation;
the TSVs are not replacements for the raw data.

* S1: one row per run. Divide wall_s by 60 for minutes, cpu_s by
  3600 for CPU hours and peak_anon_bytes by 2^30 for GiB. The latter is
  sampled anonymous memory, not total RSS. OrthoHMM2-only search and
  phylogeny times are in seconds; blanks mean not applicable or not
  collected. Other busy logical CPU equivalents and activity on the SMT
  siblings of the selected cores overlap; do not add them. Compute
  OrthoFinder/OrthoHMM2 within size, mode and block before taking medians.
  Seq: 7.88, 3.78, 3.40. Phy: 0.92, 1.37, 1.03. All 36 initial runs
  were eligible. The protocol flags 4 and 12 Phy for more replication;
  these results are descriptive, not a claim of consistent superiority.
* S2: ygob = Yeast Gene Order Browser; three = Three Kingdoms; qfo =
  Quest for Orthologs. The six instrumented comparisons include the
  alignment and marker files counted by panel_check.validate, in addition
  to the core files counted by compare_profiles. Counts are per build,
  not sums across builds. All comparisons used canonical order and
  MAFFT auto for Phy. These checks do not rescore historical predictions.
* S3: for n proteomes compare each of n per-species TSVs between all
  three pairs of blocks. Of 72 file comparisons, 15 were byte-identical,
  8 differed only in row order and 49 required sorting gene names within
  cells as well as allowing row reordering. Preserve orthogroup, species,
  membership on each side and row multiplicity. The separate audit
  checks both directions of every species pair and compares canonical
  distinct pairs and rooted clades. No change in pair sets or rooted
  topology was detected. This does not establish identical branch lengths.

Figure S7: Elapsed time (A), aggregate CPU time (B) and peak sampled anonymous memory (C) for 36 runs on nested OrthoBench subsets. Each row shows three runs, one per block from top to bottom. Lines span the observed range. Each run used 32 physical cores and a 128 GiB memory limit on a shared host. Seq stops after orthogroup inference; Phy includes tree inference and reconciliation. Supplementary Table S1 reports the individual measurements and concurrent host activity.

Alt text: Each of three blocks places OrthoHMM2-Seq below OrthoFinder-Seq
in elapsed time at all sizes. The phylogenetic elapsed times are closer.
OrthoHMM2-Phy uses less peak anonymous memory at each size.

Matplotlib (Hunter, 2007), pypubfigs (ggpubfigs; Steenwyk and Rokas, 2021).
Iris 06a7b6d preflight at 176.39 mm: Arial, 108 points, no automatic fixes.
