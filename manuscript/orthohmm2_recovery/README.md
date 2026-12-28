# OrthoHMM2: HMM-centered orthology inference

This publication workspace accompanies the [recall study](../../benchmark_tools/recall_campaign/REPORT.md).
It never updates the previous release's inputs, figures or manuscript in place.
Only the frozen, independently checked R138 runs enter the primary recovery panel.
The two HMM rows compare the same canonical settings with and without the
optional pass. The other eight configurations are unchanged. The external
tests check transfer; they do not add votes to the five-benchmark mean.

## Figure build

Use this directory as the working directory, a writable output directory
outside the repository, and locally licensed Arial regular, italic and bold.
The figure environment used Python 3.10.13, NumPy 2.2.6, SciPy 1.15.3,
Matplotlib 3.10.8 and pypubfigs 1.1.3. The shared palette and reviewed
challenge schematic come from the December figure scripts in this repository.

```sh
export OUT=/absolute/path/to/a/new/output
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
python workflow.py "$OUT"
python aggregate.py "$OUT" --proofs
python frontiers.py "$OUT" --proofs
python transfer.py "$OUT" --proofs
python conditions.py "$OUT"
python families.py "$OUT"
python expansion.py "$OUT" --proofs
python scaling.py "$OUT" --proofs
python losses.py "$OUT" --proofs
python simulation_panel.py "$OUT"
python taxon_panel.py "$OUT" --proofs
python search_panel.py "$OUT" --proofs
python price_panel.py "$OUT" --proofs
python direct_panel.py "$OUT"
python overview.py "$OUT"
python legend.py "$OUT"
uv run --isolated --no-project --python 3.12 --with pymupdf==1.27.2.3 python -B evidence.py "$OUT"
```

The named masters are vector PDFs at 500 pt (176.39 mm) width, path and
editable SVGs, and 600 dpi PNGs. Lettered or suffixed layout trials made with
`--proofs` are not additional results. The separate readback uses no plotting
module. It opens the PDF paths and text and reconciles placements with the
independent R827 archive read, paired interval tables and simulated counts.
It writes machine-readable receipts with source and final PDF hashes.

## Editorial checks

Use [Iris](https://github.com/JLSteenwyk/iris) at
`06a7b6da31a7da40974871f6b6a1f0f5c1f01048`. Run this from the output
directory with IRIS pointing to its skills/iris directory (substitute 1 AB,
2 ABCD, 3 ABCDEFG, 4 ABCD). The general profile is a screen, not a claim
of acceptance by the journal.

```sh
n=3
panels=ABCDEFG
uv run --isolated --no-project --python 3.12 --with pymupdf==1.27.2.3 --with numpy==2.2.6 --with colorspacious==1.1.2 python -B "$IRIS/scripts/preflight.py" "Figure_$n.pdf" --journal general --at-width-mm 176.388889 --vision --panels "$panels" --caption "evidence/Figure_$n.caption.txt" --alt "evidence/Figure_$n.alt.txt" --out "iris/$n"
```

Panel design and validation:

- Figure 1 retains the three reviewed challenges and the two inference
  paths. The lower example in B is schematic, not an empirical gene tree.
- Figure 2 aligns the mean and rank rows, then shows alternative weightings
  and paired controls. Separating the two rankings obscured rank reversals.
  Neither the number of benchmarks nor the number of genes is a sample size
  for a population-level confidence interval.
- Figure 3 puts the row key above six plots, with a separate high-precision
  VGNC detail. Row numbers, rings and the extra BUSCO values identify
  coincident points without relying on color. The frontier is recomputed
  on the full benchmark, never the cropped window.
- Figure 4 pairs the two modes on each row. Separate mode blocks obscured
  small losses, while a shared horizontal scale compressed precision.
  Numeric labels preserve small effects. The 45 pairs in each triangle are
  unordered membership pairs, not 45 observations for uncertainty analysis.

Inspect the color, grayscale and color-vision proofs at final size. Do not
use a simplified schematic to claim that a family join inferred a new
speciation or that an increase in F1 implies an increase in precision.

## Supplementary material

S1 gives all eight endpoints; conditional measures have no F1 weighting.
S2 preserves the earlier three-bacterium comparison. S3 and S4 reuse
the reviewed December layouts but refresh every comparison and check the
worked example against R732. S5 keeps the unreconciled provisional groups
separate and cross-checks decomposition terms against R756/R757. It
supersedes the old factorial plate, not the underlying historical study.
S6 replaces the duplicated QfO plot with denominator and shared-pair
evidence. S7 uses 72 direct measurements in two windows. Compare
configurations only within windows. S8 distinguishes different measures
of support from actual pair recovery. S9 uses only the original 80 cases
and identical conditions for both tools, not re-labelled replicates.
S10 evaluates the same 48 simulated species in four nested inputs. Its
shaded region identifies where the large-copy split operates. An unmarked
trajectory and a dashed separator were also reviewed. The paired effects
in panels B and C are different contrasts. No reserve seed is consumed.

S11 uses the earlier search experiment, not the 70 independent
simulations. Its F1 contribution column sums within cases before
averaging. Shared search hits need not have shared edges. For S12
each vertical step uses a recorded method. No interpolation, no
inference about untested methods, and no second selection step.
S11 uses the row shading variant after reviewing plain and capped
intervals. S12 marks only the first and last observed levels so ties
and dense intermediate points do not obscure the steps.

S13 compares all four configurations in a third, single-size timing study
(R1009), with no ratios across windows. It requires all four blocks and
checks the within-block contrasts against R1011 before rendering.

For the supplemental plates set n to S1..S13 and panels to AB, AB, ABC,
ABC, ABC, ABC, AB, ABC, AB, ABC, ABC, ABC and AB respectively. Use the original diagram
`graphical_abstract.pdf` with n=GA, placed width 190.5 and no panels
argument. Its legend file is for review only, not a submission caption.
The two score rows are paired changes across the five comparison
benchmarks, not a claim of universal improvement. After running Iris on
all plates, run the secondary readback from this directory:

```sh
uv run --isolated --no-project --python 3.12 --with pymupdf==1.27.2.3 python -B verify_supplement.py "$OUT"
```

It verifies hashes, print geometry, proof text, the summary in the
graphical abstract, the three timing measures for all 72 jobs, 18 small
runtime measurements, the five-score matrix and 30 functional score
populations, protein counts for 78 proteomes per configuration and 66
simulation F1 means. S10 adds 24 means, 36 contrasts and 36 intervals
for the same 48 species. The S11 readback checks all 12 means or
differences, eight intervals and 30 path-table values. The S12 check
reconstructs the four step functions from the original input profiles.
The S13 readback recomputes all 36 ratios from individual runs. It also
checks the 32 elapsed-time and host activity labels, locations of each
point, median and range. A green proof is not a substitute for a source
audit or reading the page at final size.

## Supplementary tables

Run the following here with Python 3.10, XlsxWriter 3.2.9 and
openpyxl 3.1.5. These packages are not runtime dependencies of OrthoHMM2.

```sh
python -B tables.py "$OUT"
python -B verify_tables.py "$OUT"
```

The xlsx file and machine-readable ZIP share one index. The guide gives
the source names, scope, and interpretation of each table or subtable.
In the source column, Table_S1 through Table_S4 refer only to the
original `../orthohmm2_nar_20261220/` files. All R-numbered sources are
in `../../benchmark_tools/recall_campaign/`. The workbook is for reading;
use the tab-delimited files to preserve the exact original decimal strings.
A separate reader checks every cell, workbook link, archive hash,
paired count identity, panel rank, aggregate mean, nested omission ranges,
per-benchmark and joint subset counts, marginal and simultaneous
paired resample frequencies (S4e and f), transition balance,
family and guide decomposition, module attribution and simulated F1.
The TSV file inventory includes a SHA256SUMS manifest. These are
compilations of existing (partly overlapping) evidence. Do not treat
the number of rows as the number of independent samples.

Use R902, not the archival R719, for S6a and both paired plots.
S11d-h separate the two QfO copy-splitting steps from recovery.
R816 supplies native scored counts, gains and losses, and the
identities of original joins counted against each other set. S11f
uses R817 contrasts and S11g uses the R825 guide swaps. S12e-f
report R898 name switches and R920 fixed-prediction taxon omissions.
S12g-i separate an order change on fixed alignments (R969) from
the targeted full repeats of both label directions (R970..972).
These tests concern three selected histories. A direction counts
changes, not independent evidence. S12j-k give the actual call
turnover and the benchmark scores for R966..967; keep these two
quantities distinct even if scores agree exactly.
S6f reports hypothetical replacements, not observed errors. The
workbook reader checks both directions against S6a. Recover the
counts from R974 and its independent rational check R975.
S5d-i complement S5a and S5c with counts of exact matches, the effect
of correcting the QfO input to the yeast similarity screen, and fixed
predictions rescored against reference subsets. The workbook reader
checks the scored genes, omitted pillars and complete pair tables,
including half allocations across similarity strata. R1016 replays the
paired uncertainty calculations from compact per-pillar records.
S5j-m keep the whole-pair counts (R1027) separate from their half
allocations and the descriptive precision identity (R1028).
S14a-d separate the completed fresh runs, failed QfO attempts and
replays that reuse primary hits or raw gene trees. S14e-f cover only
the four-proteome Seq startup check (R614/R615). Recompute the
paired ratios from the blocks, not from the marginal medians. These
observations do not contribute another replicate to S1.
The one metadata correction identifies YGOB Phy as group membership
rather than native pairs. No plotted score or uncertainty limit changed.

S15a-g describe the four-proteome timing panel with recovery and
OrthoFinder in the same blocks, including alignment and branch-length
differences. S16a-e report the effect of counting
genes rather than pairs and retaining or omitting native singletons
on OrthoBench. S16f is an independent readback of three published
OrthoFinder3 assignments. It does not supply any of the main scores.

## Supplementary data for review

After verifying the 18 plates and the table exports, run the following
with Arial Regular and Bold installed and on the fontconfig path. These
checks used Python 3.10, PyMuPDF 1.27.2.3 and NumPy 2.2.6.

```sh
python -B plate_book.py "$OUT"
python -B verify_book.py "$OUT"
```

The separate file `Supplementary_Data.pdf` contains an index of
figures and tables, a bookmark and a page per figure (S1 to S13),
captions and plain-language alternative text. Three pages of methods
follow the figures. These document the selected implementation,
including the exact numerical examples from R1007 and a worked
example contrasting precision measures (Supplementary Table S16). The reader checks
text, cells and placement in the printed copy. The figure numbers
are not page numbers. Tables are supplied as the workbook and ZIP.
The program runs only on prints that passed the figure readback.
It embeds the original vector streams at 500 pt width rather than
replotting. The reader compares each stream byte for byte, checks
rendered colors and placements, reads all captions and alternative
text from the printed document, follows internal links, and counts
rows in every accompanying table. Nominal frame dimensions are
596 by 842 points; trimming the PDF to a data panel alone would drop
the alternative text. No generated PDF goes into the application.

## Private review builds

The text and the author's review notes are not required for figure or
table reproduction. For a local manuscript proof use an external
`$OUT/layout/review.json`: UTF-8 array of blocks with original logical
paragraph number (part), style (tag), and plain text (value). Keep
the title, original byline, section ordering and reference numbering.
Keep this private source and the working documents out of git. These
checks used python-docx 1.2.0, LibreOffice and PyMuPDF as above.

```sh
python -B -m pytest -p no:cacheprovider -q test_narrative.py test_review_document.py
python -B narrative.py "$OUT"
python -B review_plates.py "$OUT"
python -B review_document.py "$OUT"
```

`narrative.py` reads the *delivered TSV archive*, checks numeric
multiplicity and the order of decimal findings in the designated
paragraphs, and writes the numeric sources to
`evidence/Narrative_numbers.tsv`. It is not a checker of meaning or
of citations. The fixed MCL setting in the discussion is a software
parameter (OrthoFinder 3.1.5), not a measured quantity.
`review_plates.py` prepares reduced 300 dpi copies for online review;
retain the original vector PDFs for publication. `review_document.py`
does not update the online document. It prepares a local Word proof,
checks citation order, verifies the source text and image order,
and substitutes the original vector figures into the PDF proof.
The Word and PDF web links must match the source. In the review
PDF, click a main figure reference for the full page, or click the
figure number in its heading to return to the first mention. These
checks verify the export, not whether each paper supports its citation.

## Publication package

After the independent table, graphics and assembled-book checks, run:

```sh
python -B -m pytest -p no:cacheprovider -q test_publication_package.py test_narrative.py
python -B publication_package.py "$OUT"
```

This last step also uses SciPy 1.15.3 and Pillow 12.2.0 in the
figure environment. It creates `OrthoHMM2_Figures_and_Supplement.zip`
from an explicit list, without reading the private manuscript directory.
The PDF masters must match the checked hashes. Editable SVGs require
Arial, a matching count of every non-space character in the PDF and the
same inventory of non-text paths as the outlined SVGs. The PNGs must
have 600 dpi metadata and the expected pixel dimensions. For a gross
rendering check, compare the outlined SVG and PNG against a 144 dpi
render of the PDF after a Gaussian filter (1.5 pt standard deviation per
axis). Reject a total absolute RGB difference of 13% or more relative
to the PDF's total difference from white. This is a check for major
discrepancies, not a test of pixel equality. Per-figure comparisons
are in `evidence/Graphics_exports.tsv`. The ZIP also contains the
supplementary book, workbook, full-precision TSV archive, captions,
alternative text and its own SHA-256 inventory. It is not a raw-data
deposit. Rebuild it whenever any of these products changes.
