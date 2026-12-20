# OrthoHMM2 graphical abstract

This plot compares the change in F1 when reconciliation is switched on, before and after candidate expansion, with profile refinement enabled. It reports point estimates. The two benchmarks informed development; these are not independent replications. The contrasts change the inference and reporting procedure and do not estimate a tree-only effect.

`cells.tsv` is the full-precision eight-cell table produced for Supplementary Figure S5 by [the supplement builder](../hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201/build_iris_supplement.py) at research snapshot 737bdfe9. All cells retain the initial HMM search. The figure uses 100 times the difference between the two reconciliation states within a benchmark and expansion setting. Subtract before rounding.

From the research repository root in the figure environment (Matplotlib, pypubfigs and Arial regular/bold, optionally registered via ORTHOHMM_ARIAL_DIR):

```sh
review=manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201
source_dir=manuscript/orthohmm2_nar_20261220
PYTHONPATH="$review" python3 "$source_dir/graphical_abstract.py" "$source_dir/cells.tsv" output
```

Outputs are a vector PDF, editable SVG and 600 dpi PNG at 7.5 by 3 inches. Iris preflight at 190.5 mm detected embedded Arial and Arial Bold at 12 to 16 points, minimum stroke 0.75 pt, no raster images and no automated fixes. The plot is original, not an extracted figure panel.

**Alternative text.** With profile refinement enabled, reconciliation raised OrthoBench F1 by 2.95 percentage points for the original candidate families and 6.90 points for expanded families. Corresponding gains on SwissTrees were 10.09 and 14.74 points. Each horizontal line connects the two estimates within one benchmark, not an uncertainty interval.
