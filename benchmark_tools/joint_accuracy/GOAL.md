# Joint precision and recall study (28 December 2026)

Continuation of [the recall objective](../recall_campaign/GOAL.md).
Improve both precision and recall; do not tune runtime or revise the
manuscript during exploration. The prior decision stays closed. Do not
reuse or inspect the previous reserve. Research and application branches:
research/joint-accuracy-20261228 and feat/joint-accuracy-20261228.

## Baselines and limitations

- The primary comparator is high-sensitivity OrthoHMM2 with recovery
  (967f2b39, R138). The no-recovery control is e5c44d89. Both are
  frozen builds, not 508da156. The starting research revision is
  3c8514fb. Preserve the previous comparisons and the full precision
  numbers in [R493](../recall_campaign/R493_deltas.tsv).
- R138 Phy has 22,117 true and 13 false VGNC calls. One new error
  without a correction would require 1,702 additional true calls
  to preserve that precision. TreeFam-A sees 1,696 added positives
  and 91 added errors versus the control. R993 recovers just 2,783
  of 5,446 early split misses by switching off the large split,
  costing 1.96 percentage points in overall TreeFam-A precision.
  VGNC also loses precision. More clustering alone is not the goal.
- R393 used simulated trees of known scope, R494 normalized HMM
  deficits, R563 considered hidden losses, R911 tested split
  agreement. Local trees alone, wider propagation, sole reciprocal
  support or an alternative threshold do not address all the errors.
  Here, study *observed* proteomes after crossed masking, with unknown
  family scope, learn about each taxon from disjoint families, and
  examine both false calls to remove and missed calls to recover.
  Missing gene copies can confound reconciliation
  ([SpeciesRax](https://academic.oup.com/mbe/article/39/2/msab365/6503503)).
  Reciprocal losses can leave misleading single copies
  ([pseudoorthology model](https://doi.org/10.1093/sysbio/syab097)).
  A proxy for detection is not proof of absence or loss.

## J001-J003: design before inference

J001: Generate independent artificial species and gene histories. Use
the established DendroPy species-tree generator and independent parsing
of speciation/duplication LCAs, and [Pyvolve](https://doi.org/10.1371/journal.pone.0139047)
amino-acid substitution with no transfers. Include conserved and fast
singletons, clade-local expansions, ancient duplications and both.
Retain unrelated slow families to support species inference; do not
supply the simulated guide. Within each history simulate every sequence
once. Cross the following independent deletions to obtain four observed
proteomes: intact, loss, dropout and both. Biological terminal deletions
can remove alternate copies of ancestral lineages within and across
clades; detection failures are taxon-dependent, also affecting unrelated
loci. Project the same event truth onto each observed set. Validate
truth independently, including identical shared sequences. The cause of
an individual missing sequence need not be identifiable.

- Development: D0-D7, seeds 2807001..2807008, 16 and 24 taxa,
  WAG, alternating divergence and loss patterns in each size.
- Validation: V0-V3, seeds 2817001..2817004, 20 and 28 taxa,
  LG, different dropout. Only run after freezing a candidate.
- Final confirmation: H0-H7, seeds 2827001..2827008, 18 and 30 taxa,
  JTT, within-protein rate variation and more heterogeneous detection.
  No generation before a locked candidate passes validation. Never
  select on these seeds; failure closes that candidate. No substituting
  or peeking at unused histories. Pilot unit seeds are not panel seeds.

J002: Each input is processed by both builds in Seq and Phy on four
physical CPU cores in the existing Slurm environment. CLI, native score
and canonical settings as in R465, with matched primary hits required.
No truth in the FASTA directories. Rotate arm order. Keep all attempts,
including failures; a missing guide is not a valid score. These are
accuracy runs, not primary speed measurements.

J003: Assess P/R/F1 and the numbers gained/lost, distinguishing membership
from native pairs. Give all-case and common-observable evaluations.
Profile false positives by origin (pre-root duplication, within-family
paralog, unrelated locus), and true pairs lost before and after family
inference. Estimate whether taxon-specific observation deficits leave
a recoverable signature across unrelated families. Include no-dropout
negative controls. Do not provide latent variables to inference.

## Decision rules

Each new hypothesis and ablation is recorded before scoring. Use the
eight independent developmental histories to select, not the 32
dependent views as independent samples. For simulation advancement:
require both macro precision and recall to increase in the proposed mode
versus R138 and no precision or F1 decrease in any of the four observation
conditions (full precision, comparing means over histories). Check each
size, divergence, and ancestral-duplication stratum for systematic loss.
Minimum useful developmental effect: +0.2 percentage points in mean F1
or 10% fewer errors (FP + FN) with positive mean F1. Prefer highest
minimum precision improvement across conditions, then F1, then simpler
model. Use complete paired histories; report failures and refuse to
promote if availability deteriorates. Keep rejected or inconclusive
ideas in research only. Never pool modes. An intervention may target
one mode without changing the other.

Separate empirical check: do not select parameters on reference labels.
Lock any finalist before existing five-benchmark readback. Require
nondecreasing precision and F1 on EACH relative to both original and
R138, improved mean precision and recall vs R138 and at least +0.2 pp
mean F1 or the original F1 and rank objectives. Do not optimize against
individual families or interpret unscored calls as successes. Require
independent validation and confirmation with both mean P and R improved,
no condition-level precision or F1 loss, no loss in ancestral-duplication
precision or YGOB precision and no adverse precision pattern when scoring
OrthoBench by gene. Include 20,000 paired history resamples and evaluate
stability of the direction; technical repeats are not independent.
Disclose uncertainty, skipped/underpowered tests and negative results.

No new dependency, public flag or default unless the evidence warrants
it. Keep HMM inference, species estimation and genuine reconciliation.
No more than 10% runtime or peak memory increase in matched runs for
promotion, with fresh end-to-end runs required. Maintain the separation
of research and application code, tests and compact records in git,
private raw files outside both checkouts. Use the local Threadripper,
no unrelated job changes. Keep at least 200 GiB free on the separate
new output volume; do not grow existing raw data on the nearly full
historical input volume.
