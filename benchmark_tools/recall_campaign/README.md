# OrthoHMM2 recall study

[Full report](REPORT.md) | [How to reproduce](REPRODUCE.md) | [Check the numbers](AUDIT.md) | [Inference algorithm](METHOD_MAP.md)

**Family recovery is optional.** It increased recall in both modes on
all five development benchmarks without lowering any of the original
precision estimates. A [gene-level OrthoBench check](R1041_intervals.tsv)
instead found small precision losses in both modes. In yeast and in
simulations with duplications before speciation, recovery increased
OrthoHMM2-Phy recall but lowered precision. The default is unchanged.

## Which orthologs did recovery find?

Recall (%) without and with `--family_recovery`, compared with
OrthoFinder v3.1.5 using its full phylogenetic pipeline:

| Benchmark | OrthoHMM2-Seq | OrthoHMM2-Phy | OrthoFinder-Phy |
| --- | ---: | ---: | ---: |
| OrthoBench | 63.45 to 65.10 | 67.76 to 68.74 | 80.91 |
| VGNC | 83.52 to 95.70 | 82.21 to 92.41 | 98.27 |
| SwissTrees | 73.66 to 74.86 | 73.63 to 74.17 | 77.45 |
| TreeFam-A | 48.96 to 57.20 | 45.34 to 49.05 | 69.26 |
| Three Kingdoms | 70.40 to 84.48 | 77.33 to 86.52 | 97.74 |

The three QfO rows (VGNC, SwissTrees and TreeFam-A) use the same
proteomes. They score cross-species calls; the two other rows score
group membership. Three Kingdoms covers only BUSCO markers. See the
[precision, recall and F1 scores](BENCHMARK_SUMMARY.tsv), including
the comparison of ten configurations in R138. Mean F1 increased from
69.75% to 75.12% for OrthoHMM2-Seq and from 79.25% to 82.41% for
OrthoHMM2-Phy. OrthoFinder-Phy led at 86.90%. The [summary table](R493_methods.tsv)
also gives mean rank and the results with alternative weighting.

Many missed pairs had significant HMM matches, but the two proteins
never entered the same gene tree. The extra search looks for missing
species and can join families after inference. A pair added by a join
is **not** evidence of a speciation inferred from a shared tree. Loss
of different gene copies after duplication can mimic a split family.
See the [losses by stage](R649_stages.tsv), [gains and errors](R493_deltas.tsv)
and [origins of phylogenetic calls](R1020_routes.tsv).

## What should be run?

This is the research branch, not the application. The main comparison
uses the [canonical control](https://github.com/JLSteenwyk/orthohmm/tree/e5c44d897f46a50435c0d4aadfd3f2d2aee9dfdb)
and [frozen recovery build](https://github.com/JLSteenwyk/orthohmm/tree/967f2b39a245eccf7f3b0a963c7071162ae4e53a).
Both use high sensitivity. These are study settings, not CLI defaults.
The historical manuscript used a different search result order.

1. For a table-only check, run `python -B portable_audit.py` here
   with NumPy installed. No proteomes or OrthoHMM installation needed.
2. For new runs, use the exact builds, data and commands in
   [REPRODUCE.md](REPRODUCE.md). Check the historical Three Kingdoms
   input before starting. Preserve original identifiers and input order.
3. For performance, compare runs only within a [timing study](REPORT.md#efficiency).
   The [deployment checks](R977_products.tsv) verify completed runs.
   They do not include two failed QfO inference attempts in Seq or
   establish that every run will succeed.

The [research log](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/RESEARCH_LOG.md),
[experiment registry](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/EXPERIMENTS.tsv)
and [figure instructions](https://github.com/JLSteenwyk/orthohmm/tree/research/recall-20261225/manuscript/orthohmm2_recovery)
are in the research checkout. The compact evidence export also contains
the figure sources. Neither the private manuscript nor raw benchmark
datasets belong in the software distribution.
