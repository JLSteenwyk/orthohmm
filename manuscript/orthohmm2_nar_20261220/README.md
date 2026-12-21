# OrthoHMM2 manuscript figures

## Four-figure revision

From the research root with Arial available (or ORTHOHMM_ARIAL_DIR set):

```sh
PYTHONPATH=manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201 python3 manuscript/orthohmm2_nar_20261220/figure1.py --output output
```

The revised Figure 1 script reuses the original workflow renderer and checked
Family0022538 alignment and topology for B-D. The three examples in A are
schematics, not observations. In i, the two survivors have a duplication at
their common ancestor. In ii, the common ancestor of Y1 and either X copy
is a speciation. In iii, X1 and Y1 cannot be compared in either separate
tree. The diagrams do not claim that reconciliation resolves hidden paralogy
when the relevant copies are missing.

The previous numbered builds remain reproducible. Figures 2 and 3 are
unchanged. Use the previous Figure 5 as Figure 4 (QfO) and the previous
Figure 4 as Supplementary Figure S7 (shared-host resources). S1-S6 retain
their original numbers. The separate graphical abstract does not change.

Figure 1 uses Matplotlib 3.10.8 (Hunter, 2007), NumPy 2.2.6 and pypubfigs
1.1.3 (Steenwyk and Rokas, 2021). Codex assisted with drawing code and
proof review using Iris. The PDF is 500 x 546 pt, with editable SVG and
450 dpi PNG alternatives. Iris preflight at 176.39 mm found no automatic
fixes. The additional D labels in tree nodes mean duplication, not panel
letters. Review at intended placement and in grayscale.

## Graphical abstract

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
