# OrthoHMM2 recall study

**Decision: retain family recovery as an option, not a new default.**
The frozen method increased recall on all five development endpoints
without lowering precision under the original scoring rules. A separate
gene-level measure decreased in both modes on OrthoBench. For OrthoHMM2-Phy,
mean F1 rose from 79.25% to 82.41% and mean rank improved from 5.4 to 5.0.
For OrthoHMM2-Seq, mean F1 rose from 69.75% to 75.12% and mean rank
improved from 8.2 to 7.2. The method did not reach 85% or a mean rank
of 3. OrthoFinder-Phy led at 86.90% and 1.8. On independent data,
some of the new calls were false positives, especially after duplication.

[Losses by stage](#where-positives-disappeared) |
[Accuracy and errors](#accuracy) |
[Tool comparison](#comparison-with-other-tools) |
[Independent tests](#independent-tests-and-stress-tests) |
[Runtime and memory](#efficiency) |
[Alternatives](#limits-and-alternatives) |
[Repeatability](#repeating-inference-with-a-later-build) |
[Reproduction](#reproduction)

This is the research record, not the manuscript. The biological results
refer to R138. The status of engineering, timing and stress
checks is tracked separately in [NEXT_STEPS.md](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/NEXT_STEPS.md).
A later build is not substituted for the build that produced the results.

## What was compared

- **Control (R002).** Application `e5c44d89`, built-in high-sensitivity
  search, canonical result order, Leiden CPM resolution 0.1. Phy adds
  provisional candidate expansion, MAFFT, FastTree, inferred species
  tree with minimum-variance rooting and gene trees rooted by minimizing
  duplications then losses. Species overlap determines which duplications
  split groups at the species-tree root. Pair calls use the
  positive-paralogy rule. The unmodified CLI defaults are not this
  experimental control.
- **Recovery (R138).** Same settings plus `--family_recovery`, application
  `967f2b39`, protocol `31c3aa12`. R134-supported was selected before
  R137; R108 is development data. R135 is the research projection.
  [R222](R222_ledger.tsv) checks eight fresh production runs (two modes
  on four real inputs) rather than using cached projected results as
  evidence that the program works. These reruns are software checks,
  not independent biological replicates.
- **Historical comparison.** The earlier manuscript's 79.27% Phy and
  69.73% Seq averages used a different result order. The old Phy QfO
  file contained 5,959,560 pairs versus 5,953,050 for the canonical
  control. [R493](R493_methods.tsv) keeps all three panels separate.
  The historical comparison is not the denominator for improvement.

The [R000 protocol](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/RESEARCH_LOG.md#r000-design-locked-before-trials)
required nondecreasing precision and F1 at scorer precision for each
endpoint, preserved BUSCO precision, higher mean F1, lower mean rank
and at least a two-percentage-point recall gain on two endpoints
including a primary one. Both modes passed those point checks.
The targets, including the historical cross-check, are in
[R648](R648_targets.tsv). A point check cannot establish noninferiority
in other populations. The five endpoints informed method development.

## Where positives disappeared

The initial diagnosis preceded the changes. Each cell counts raw
reference relationships with the indicated property, not the official
recall percentage. A hit is a significant direct HMM match in either
direction. Connected means a path in the thresholded graph. Leiden
and pre-refinement refer to the first and last pre-refinement
partitions. Candidate means co-occurrence in a provisional expanded
family before reconciliation. Calls are not nested: a relationship
may be lost and recovered, and direct hits are not required for
co-clustering.

<!-- funnel -->
| Endpoint | Input | Hit | Connected | Leiden | Pre-refinement | Seq | Candidate | Phy | Phy + recovery |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoBench | 39,242 | 15,936 | 29,544 | 17,150 | 18,166 | 19,651 | 23,640 | 22,160 | 22,400 |
| VGNC | 23,934 | 22,930 | 23,805 | 23,138 | 23,166 | 19,990 | 20,157 | 19,675 | 22,117 |
| SwissTrees | 4,316 | 2,377 | 3,754 | 3,222 | 3,227 | 3,122 | 3,372 | 3,262 | 3,329 |
| TreeFam-A | 43,542 | 21,805 | 41,726 | 31,618 | 31,710 | 21,317 | 23,029 | 19,742 | 21,356 |
| Three Kingdoms | 7,352 | 3,660 | 6,421 | 5,260 | 5,288 | 5,176 | 5,726 | 5,685 | 6,361 |
<!-- /funnel -->

All reference positives mapped to input genes. Two VGNC, three
SwissTrees and 592 TreeFam-A relationships were within species;
they stay in the denominators but cannot be reported as cross-species
calls. The [33-stage ledger](R649_stages.tsv) distinguishes observed
evidence from inference, including the four-occurrence filter,
frequency masking, shortlisting, ungapped selection, Viterbi scores,
significance, best hits, edges, profile expansion, candidate trees,
reconciliation and final calls. A support count is not a prediction:
an intermediate precision is undefined in many of these rows.

The [exclusive trace of control misses](R644c_origins.tsv) locates
the latest available evidence, not a proof of causation.

- **VGNC.** Of 4,259 missed relationships, 3,155 co-clustered before
  refinement and did not reach a shared candidate. Most direct HMM
  evidence was already present. Of 2,449 rescued true pairs, 2,393
  came from restoring isolated copies. Simply taking the closure
  before refinement would call 125,289 eligible negatives, versus
  13 in the Phy control.
- **OrthoBench and Three Kingdoms.** Of the original misses, 7,723
  and 602 were graph-connected but not grouped by the successive
  clustering passes. Another 2,997 and 596 would have passed direct
  HMM significance if evaluated. Neither relaxing reconciliation
  nor changing the search alone can fix both losses.
- **SwissTrees and TreeFam-A.** The tree decision excluded 108
  and 3,178 positives inside candidate families. In TreeFam-A,
  10,282 additional misses were separated at refinement and 8,370
  were in connected but separately clustered regions. Short length
  ratios, repeated copies and differences in domain order were
  associated with failures; the annotations do not establish
  particular evolutionary events. See [R162](R162_strata.tsv)
  and [R644c](R644c_traits.tsv).

### Similar homology recall need not give the same orthologs

This earlier experiment predates family recovery. It is not an
independent test of that option. [R904](R904_grid.tsv) reproduced
the 15-cutoff calibration (35 cases) and the comparison of the
single-sequence HMM search with DIAMOND at E <= 1e-40 (35 other
cases). Directed, family-mean homology recall was 76.80% versus
77.09%. The same clustering procedure without profile refinement
or phylogeny gave ortholog-pair precision 90.71% versus 91.10%,
recall 83.41% versus 79.98% and F1 83.61% versus 80.52%.
The paired F1 difference was +3.09 pp (95% interval +1.68 to
+4.53 adjusted for eight contrasts; only five seed blocks).
The two high-divergence conditions gave +9.62 and +10.68 pp;
uneven sampling gave -0.10 pp. [R905](R905_effects.tsv) includes
all seeds, conditions, signs and marginal intervals.

Of 4,282 true pairs predicted only after clustering HMM hits, 2,571
had no direct match in either search. Of 799 true pairs specific
to the DIAMOND result, 293 had no direct match. In the graphs of
pre-refinement edges supported by hits, 4,102 and 753, respectively,
could only be linked using at least one search-specific hit.
These cases and their corresponding false positives (413 and 20)
accounted for +3.06 pp of the +3.09 pp gap. This is a symmetric
[partition of the differences](R905_contributions.tsv) within
datasets, not an estimate obtained by removing hits, a test of
score weights, or evidence for profiles built from multiple
sequences. See the [definitions](SEARCH_PATHS.md), [call counts](R904_counts.tsv),
[path table](R904_paths.tsv) and [graph stages](R904_stages.tsv).

### Why length matters

For descriptive comparisons only, keep cross-species positive
pairs. Unequal means a shorter-to-longer protein length ratio below
0.5; similar means at least 0.8. The first four rates are unweighted
percentages of pairs retained. The next two columns compare recovery
Phy on unequal minus similar pairs, averaging differences within
reference labels or within unordered species pairs separately. Each
unit must contribute observations on both sides and receives equal
weight. TreeFam-A lacks a usable family breakdown. VGNC units are
nomenclature labels. The last column is an optimistic change in
**official** F1 assuming all missed unequal positives could be added
with no extra false positives or lost calls.

<!-- lengths -->
| Endpoint | Unequal n | Control | Recovery | OF-Phy | Recovery similar | Label gap (pp) | Taxon gap (pp) | All missing | F1 limit gain (pp) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoBench | 6,888 | 10.73 | 10.80 | 60.83 | 77.72 | -54.08 | -65.98 | 6,144 | +7.23 |
| VGNC | 309 | 58.25 | 59.22 | 82.85 | 93.77 | -37.17 | -29.61 | 126 | +0.28 |
| SwissTrees | 241 | 15.35 | 15.35 | 34.44 | 85.00 | -67.51 | -55.63 | 204 | +4.31 |
| TreeFam-A | 2,871 | 5.29 | 5.75 | 20.31 | 57.52 | NA | -53.76 | 2,706 | +5.34 |
| Three Kingdoms | 147 | 27.21 | 32.65 | 78.91 | 90.47 | -44.67 | -50.20 | 99 | +0.77 |
<!-- /lengths -->

The difference persisted within 50 OrthoBench families, 11 SwissTrees,
30 Three Kingdoms families and 113 VGNC labels. Composition mattered
more for other contrasts. On OrthoBench, pooled retention was 8.71 pp
higher on the most distant than on the closest pairs; the mean
difference within the 66 families spanning these groups was -15.53 pp.
These are different estimands. Comparisons with no overlapping units
are missing, not zero. [R737](R737_design.tsv) records cutpoints;
[R738](R738_contrasts.tsv) reports every contrast, including empty
ones. Tip isolation and relative terminal path lengths are proxies,
not known sampling probabilities or evolutionary rates.

Of 6,144 missed unequal OrthoBench pairs, 3,246 were connected
by the initial graph but remained separate in clustering. For
TreeFam-A the count was 1,994 of 2,706. Even adding **every**
missing unequal positive also found by OrthoFinder-Phy, with no
new errors, gives 83.77% mean F1. Without that restriction the
upper limit is 86.00%. These label-based additions need not be
compatible with any partition. In a different calculation, only
564 misses had evidence between taxonomically disjoint surviving
groups that met the leader margin but not the Phy length criterion
(0.75). Even perfect use of those cases would add at most 0.49 pp
to the mean. A general limit on length-based methods does not
follow. See [R740](R740_limits.tsv), [origins](R740_evidence.tsv),
[means](R740_averages.tsv) and [R310](R310_space.tsv).

Only 22 QfO inputs had an explicit fragment tag and none participated
in a positive pair. The length deficit does not diagnose fragmented
genes. In an earlier [development perturbation](R304_intervals.tsv),
retaining only half of each selected sequence (about one quarter
of proteins per taxon) lowered recovery Phy recall on affected pairs
by 0.82 pp in the baseline condition (10/10 completed comparisons)
and by 20.99 pp under divergence (9/10). The latter missing history
lacked connected markers in both versions. This perturbation tests
sensitivity, not the frequency of truncation in real proteomes.

## How recovery works

The [method map](METHOD_MAP.md) links each decision to the
frozen implementation, including the difference between a tree
attachment and a subsequent HMM-supported join.

The first HMM search and primary graph are unchanged. For each
incomplete, non-singleton sequence group, up to three proteins
nearest the upper median length query species missing from that
group. The secondary filter nominates at most one target per
representative and missing proteome. The built-in profile-HMM
engine scores it with the target proteome's database size and the
same significance threshold. This is not a DIAMOND substitute for
the HMM search.

**Joining complementary families.** A cross-species leader must
agree with the reverse leader if one exists. The gap from the
runner-up must be at least 15%. The shorter to longer sequence
length ratio must reach 0.50 in Seq and 0.75 in Phy. Links are
combined across families, weighting support by score, separation,
reciprocity and family size. Each join rechecks taxon disjointness
and caps the union at 200 genes. Seq excludes stronger same-species
matches and initial proposals averaging more than three genes per
species. Phy requires both sources to be intact after reconciliation
and additional evidence for joins between duplicated sources.

**Recovering isolated copies.** Reciprocal links between singletons
split from the same former group are considered separately. Priority
uses separation and concordance across taxa. Each component can
carry at most one copy per taxon. Phy also requires a nonnegative
margin over same-species rivals and support for at least half the
possible cross-component links.

**Different outputs.** Seq can separate recurrent reciprocal cores
sharing at least ten taxa and at least half the smaller taxon set.
Phy compares midpoint and reference rooting, accepting the alternative
only when the constrained membership partition is unchanged. A changed
root can still change within-tree pairs. The subsequent joins preserve
within-tree decisions and report cross-family pairs at medium
confidence with an explicit recovery record. Such calls have family
support, not necessarily a direct hit or a joint-tree speciation event.

[R530](R530_scores.tsv) evaluated all 16 module combinations per mode.
Averaged across 24 addition orders, the contributions to mean F1
in percentage points were +0.238/+0.275 (targeted HMM search),
+2.328/+1.241 (intact joins), +2.131/+1.675 (isolated copies),
and +0.675/-0.029 (Seq core separation or Phy root selection).
These are interaction-aware arithmetic allocations, not standalone
effects or new user settings. See [R531](R531_attribution.tsv).

### Which pairs shared a gene tree?

High confidence alone does not tell. Of 6,852,974 QfO pairs
reported by Phy with recovery, 5,578,102 (81.40%) involved two
genes in the same reconciled tree. Another 289,472 came from
single-copy candidates without a gene tree, accounting for 10.73%
of the 2,698,675 high-confidence predictions. The same 289,472
were present before recovery. The other 985,400 pairs joined
genes in different candidate families. Among medium-confidence
predictions, 3,168,899 arose within a tree despite a mapping
conflict and the rest were these cross-family additions.

<!-- pair_origins -->
| Source with recovery | Calls | VGNC TP / FP | SwissTrees TP / FP | TreeFam-A TP / FP |
| --- | --- | --- | --- | --- |
| Speciation in a tree | 2,409,203 | 11,236 / 3 | 1,489 / 1 | 8,068 / 260 |
| Conflict in a tree | 3,168,899 | 5,681 / 10 | 1,745 / 0 | 10,861 / 518 |
| Single-copy candidate | 289,472 | 2,763 / 0 | 19 / 0 | 844 / 31 |
| Complementary families | 842,743 | 44 / 0 | 76 / 0 | 360 / 17 |
| Isolated copies | 142,657 | 2,393 / 0 | 0 / 0 | 1,223 / 72 |
<!-- /pair_origins -->

These are raw counts among reported pairs, not benchmark scores.
Most calls have no label in any one reference; never sum across
references. A row with no labelled calls does not have 100%
precision. The [paired readback](R1019_transitions.tsv) separated
the two routes to a high-confidence call and reproduced R699/700
when collapsed. The same split matters in simulations. Among 70
eight-species histories with recovery, 378 of 447 false positives
mapped to apparent speciations and only 13 to single-copy
candidates, despite the latter contributing 94,661 of 136,059
calls. The remaining errors arose at mapping conflicts (14)
and complementary joins (42). These are pooled descriptions,
not seed-averaged scores. Families with and without trees differ
by design, so the error counts do not estimate the effect of
inferring a tree. See [R1020 shares](R1020_shares.tsv) and
[all sources](R1020_routes.tsv) for both arms and all conditions.

### How can one hit give several pairs?

Consider two groups of two genes, all in different species. If the
only link is reciprocal and the two families survive reconciliation
intact, it can support **four** new pairs in Phy, of which three
have no direct HMM match. If the tree divides either group, the same
link cannot join them. In the [constructed example](METHOD_EXAMPLES.md),
either a stronger same-species hit or shortening one protein changes
the decision in only one mode, and in opposite directions. Four
singletons from one former group illustrate the stricter support
required in Phy. All [three implementations](R1007_examples.tsv)
agree. These are numerical examples for the Supplementary Methods,
not additional biological evidence.

### Which part of family expansion mattered?

R659-R665 used identical input order, primary search and seed
families. Original Phy reconciled the seeds. Expanded Phy merged
provisional candidates before tree inference and then detached
unsupported groups. Neither used recovery. The third column of
scores adds the frozen opt-in stage. No unreconciled candidate
union counts as a Phy result. Previously computed raw gene trees
were reused only for identical, verified inputs. The expanded replay
reproduced the canonical guide, nodes, memberships and native calls.

The first three columns are F1 (%). Net is expanded minus original
in percentage points, not recovery minus original. Four terms sum
to the net before rounding. First impose root-group containment on
the original pairs. Next substitute the family sets and guides in
both orders and average the two changes for each factor. Both arms
now use root containment without satellite detachment. Last, detach
unsupported groups on the expanded tree. R756 reconstructs all 16
sets of calls from event tables. [R757](R757_effects.tsv) gives
both orders, including precision and recall. These are descriptive
contrasts on the same data, not independent estimates.

<!-- ablation -->
| Endpoint | Original | Expanded | Recovery | Net | Root filter | Family | Guide | Detach |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoBench | 73.31 | 74.11 | 74.73 | +0.795 | 0.000 | -0.697 | 0.000 | +1.492 |
| VGNC | 89.81 | 90.21 | 96.03 | +0.395 | 0.000 | +0.396 | +0.001 | -0.003 |
| SwissTrees | 78.64 | 83.13 | 83.61 | +4.498 | 0.000 | +3.366 | +1.276 | -0.145 |
| TreeFam-A | 60.11 | 61.58 | 64.91 | +1.467 | -0.657 | +1.629 | +0.705 | -0.211 |
| Three Kingdoms | 82.30 | 87.21 | 92.77 | +4.911 | 0.000 | +4.867 | +0.114 | -0.069 |
| YGOB | 91.68 | 92.23 | 92.55 | +0.555 | 0.000 | +0.454 | 0.000 | +0.101 |
<!-- /ablation -->

On OrthoBench, the larger families alone lowered F1. Removing
unsupported joins more than offset that loss, but precision still
fell from 87.46% to 81.77%. On Three Kingdoms the larger families
accounted for nearly all the gain. On SwissTrees the estimated guide
contribution was 1.28 points. The 181,650 QfO pairs crossing final
root groups in the unexpanded run were retained in its native score.
Such a call can arise at a mapping conflict above a nested root
duplication. A root-group closure would miss these calls and add
others. The default expansion workflow explicitly filters pairs
when applying satellite constraints.

The offline QfO assessment retained all 5,111,949 submitted pairs
for the original-family control. The three precision and recall
estimates matched the independent scorer at reporting precision
([R747](R747_native.tsv)). [R748](R748_breakdown.tsv) reports the
complete change in the family workflow, including the different
filtering policies, and the separate effect of changing the guide.
The four-term breakdown above keeps those policies explicit.

Marker counts refer to single-copy families used to infer each
guide. Unchanged means identical gene membership. One marker counts
taxa represented by just one family (original / expanded). The last
three columns give common unrooted splits / splits per tree, with
retained taxa in parentheses. Each restriction applies to both
guides. The trees were pruned, not inferred again.

<!-- guide_counts -->
| Study | Original | Expanded | Unchanged | One marker | All tips | At least 2 | At least 4 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoBench | 200 | 200 | 160 | 0 / 0 | 9/9 (12) | 9/9 (12) | 9/9 (12) |
| QfO | 18 | 25 | 3 | 3 / 19 | 39/75 (78) | 37/54 (57) | 40/42 (45) |
| Three Kingdoms | 42 | 28 | 20 | 0 / 0 | 8/9 (12) | 8/9 (12) | 8/8 (11) |
| YGOB | 200 | 200 | 184 | 0 / 0 | 13/13 (16) | 13/13 (16) | 13/13 (16) |
<!-- /guide_counts -->

The QfO guides shared only three markers. Split agreement was higher
for the subset with denser marker coverage. This comparison changes
the taxon sample and does not determine which tree is more accurate.
See [R761](R761_support.tsv) for occupancy and alignment coverage.

Holding the original or expanded families fixed, switching to the
expanded guide added 38 or 27 SwissTrees positives, respectively.
All involved a taxon represented by fewer than four markers in at
least one guide (189 reference pairs). None of the 4,127 other
positives changed. Conversely, at a fixed expanded guide, all 85
positive decisions changed by optional Phy recovery were in the
better-covered stratum (76 gained and nine lost). VGNC and TreeFam-A
had no positives in the sparse stratum. These are overlapping contrasts,
not additional reference observations. See [R763](R763_balance.tsv).

### How stable are these differences?

Paired F1 differences in percentage points, with descriptive
Bonferroni-adjusted percentile intervals. Expansion compares the
first two Phy arms above; recovery compares each opt-in arm with its
same-mode control. The last column compares opt-in Phy with full
OrthoFinder 3.1.5. Each of 100,000 draws resampled the same reference
families for all arms within an endpoint, retaining benchmark-specific
weights and smoothing. The adjustment covers 16 contrasts by three
metrics at 95% per endpoint, not different benchmarks, prior selection,
or uncertainty in the reference itself.

<!-- family_limits -->
| Endpoint | Units | Expansion | Seq recovery | Phy recovery | Phy vs OrthoFinder-Phy |
| --- | --- | --- | --- | --- | --- |
| OrthoBench | 70 | +0.79 [-2.41, +4.87] | +1.22 [+0.14, +2.94] | +0.62 [-0.12, +2.01] | +1.99 [-7.27, +14.20] |
| SwissTrees | 18 | +4.50 [-1.91, +13.20] | +1.61 [0.00, +4.32] | +0.48 [-1.55, +2.48] | -1.23 [-9.89, +8.17] |
| Three Kingdoms | 255 | +4.91 [+2.68, +7.57] | +8.96 [+5.96, +12.52] | +5.56 [+3.26, +8.36] | -6.08 [-9.20, -3.47] |
| YGOB | 10250 | +0.55 [+0.27, +0.84] | +5.56 [+4.72, +6.47] | +0.32 [+0.21, +0.44] | +0.23 [-0.43, +0.88] |
<!-- /family_limits -->

[R759](R759_intervals.tsv) also gives unadjusted limits. No analogous
family intervals were assigned to VGNC or pooled TreeFam-A. A zero
endpoint difference is not proof of equivalence. The YGOB Phy gain
coexists with a precision decrease of 0.068 percentage points
(adjusted limits -0.114 to -0.035). The paired Three Kingdoms deficit
relative to full OrthoFinder persists after adjustment.

## Accuracy

Values run from control to recovery. P is precision, R is recall
and pp denotes percentage points. Added and removed counts refer
only to scored relationships. A correct call lost and a previously
incorrect call removed have different consequences. Added positive
predictive value (PPV) uses the OrthoBench weights for that benchmark
and unadjusted added counts otherwise.

<!-- principal -->
| Mode | Endpoint | P (%) | R (%) | F1 (%) | dP (pp) | dR (pp) | +TP | +FP | -TP | -FP | Added PPV (%) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Seq | OrthoBench | 78.95 to 79.49 | 63.45 to 65.10 | 70.36 to 71.58 | +0.5438 | +1.64 | 310 | 117 | 0 | 94 | 80.57 |
| Seq | VGNC | 55.48 to 61.73 | 83.52 to 95.70 | 66.67 to 75.05 | +6.2465 | +12.18 | 2933 | 13 | 17 | 1851 | 99.56 |
| Seq | SwissTrees | 64.10 to 66.02 | 73.66 to 74.86 | 68.55 to 70.16 | +1.9241 | +1.19 | 129 | 2 | 28 | 373 | 98.47 |
| Seq | TreeFam-A | 79.30 to 81.53 | 48.96 to 57.20 | 60.54 to 67.23 | +2.2322 | +8.24 | 3641 | 533 | 52 | 456 | 87.23 |
| Seq | Three Kingdoms | 100.00 to 100.00 | 70.40 to 84.48 | 82.63 to 91.59 | 0.0000 | +14.08 | 1035 | 0 | 0 | 0 | 100.00 |
| Phy | OrthoBench | 81.77 to 81.86 | 67.76 to 68.74 | 74.11 to 74.73 | +0.0881 | +0.98 | 240 | 20 | 0 | 0 | 88.44 |
| Phy | VGNC | 99.93 to 99.94 | 82.21 to 92.41 | 90.21 to 96.03 | +0.0073 | +10.20 | 2449 | 0 | 7 | 0 | 100.00 |
| Phy | SwissTrees | 95.46 to 95.80 | 73.63 to 74.17 | 83.13 to 83.61 | +0.3374 | +0.55 | 76 | 0 | 9 | 3 | 100.00 |
| Phy | TreeFam-A | 95.93 to 95.96 | 45.34 to 49.05 | 61.58 to 64.91 | +0.0234 | +3.71 | 1696 | 91 | 82 | 28 | 94.91 |
| Phy | Three Kingdoms | 100.00 to 100.00 | 77.33 to 86.52 | 87.21 to 92.77 | 0.0000 | +9.19 | 676 | 0 | 0 | 0 | 100.00 |
<!-- /principal -->

OrthoBench weights family counts by the inverse of family size minus
one. Three Kingdoms scores BUSCO pair recovery, not genome-wide
accuracy. QfO uses curated VGNC labels, mean smoothed precision and
recall across 18 SwissTrees, and one pooled, smoothed TreeFam-A
reference. Phy uses native pairs on QfO; substituting all pairs from
root groups changes the task. Group scores still apply to OrthoBench
and Three Kingdoms. [R492](R492_audit.tsv) records full scores, FNR,
eligible FPR where defined, coverage, singletons, fragmentation, mixed
labels, groups and calls. Unknown labels are not true negatives.

- The Phy QfO file has 6,852,974 pairs, including 985,400 between
  source families. Of these, 842,743 came from complementary joins
  and 142,657 from isolated copies. Of the former, 788,666 lacked a
  significant primary hit in either direction. Only a subset can be
  scored by any one reference. See [R701](R701_evidence.tsv).
- Raw OrthoBench Phy additions were 240/260 correct; the weighted
  PPV is lower. For TreeFam-A, keeping every control label plus the
  new calls would reduce precision to 95.85%. Removing 28 prior
  errors while losing 82 positives changed the outcome. The union
  is a label-based calculation, not necessarily a valid tree.
  [R902](R902_contrasts.tsv) and [R720b](R720b_balance.tsv) separate
  contributions to changes in precision and recall.
- The matched family intervals in [R493](R493_deltas.tsv) include
  zero for the Phy precision changes in OrthoBench and SwissTrees.
  Repeated 100% BUSCO precision does not establish zero biological
  error. Some taxon deletions and the earlier OrthoBench validation
  split also show precision losses (R162, R164).

### How narrow were the precision margins?

Consider replacing one newly predicted true pair with a scored false
pair from the same reference unit. This holds the number of calls
fixed. The table gives the number of replacements needed to fall
**below** the control. Earliest and latest place errors in the most
and least influential units first, separately for precision (P) and
recall (R). NA means that even replacing all true additions could
not make that score worse than the control. For example, neither
mode lost a true pair on OrthoBench, so recall would return to the
control at worst. No predictions or labels were changed.

<!-- error_margins -->
| Mode | Endpoint | New TP | P earliest | P latest | R earliest | R latest |
| --- | --- | --- | --- | --- | --- | --- |
| Seq | OrthoBench | 310 | 43 | 177 | NA | NA |
| Seq | VGNC | 2933 | 2318 | 2318 | 2917 | 2917 |
| Seq | SwissTrees | 129 | NA | NA | 79 | 113 |
| Seq | TreeFam-A | 3641 | 682 | 682 | 3590 | 3590 |
| Seq | Three Kingdoms | 1035 | 1 | 1 | NA | NA |
| Phy | OrthoBench | 240 | 7 | 32 | NA | NA |
| Phy | VGNC | 2449 | 2 | 2 | 2443 | 2443 |
| Phy | SwissTrees | 76 | 10 | 28 | 19 | 57 |
| Phy | TreeFam-A | 1696 | 6 | 6 | 1615 | 1615 |
| Phy | Three Kingdoms | 676 | 1 | 1 | NA | NA |
<!-- /error_margins -->

For Phy on VGNC, replacing two of the 2,449 true additions could
erase the precision advantage. It would take 2,443 replacements
to push recall below the control. Both Three Kingdoms controls
already had 100% measured precision, leaving no margin for error.
These are [sensitivity calculations](RECOVERY_MARGIN.md), not
detected errors, uncertainty intervals or a suggestion that a
partition could realize each count. The [boundary scores](R974_margins.tsv)
and [independent arithmetic](R975_checks.tsv) use the original
family weights, smoothing and rounding.

## Comparison with other tools

Each row is a configuration. Values are F1 percentages except for
rank and number of precision-recall fronts. Recovery replaces the
two control rows, so it does not double the number of OrthoHMM2
entries. OrthoFinder is 3.1.5 and OrthoMCL is 1.4. The primary
average uses OrthoBench, VGNC and SwissTrees; balanced averages the
three QfO scores first, then gives the three datasets equal weight.
Mean rank averages the five within-endpoint ranks with ties averaged.
The front at one endpoint consists of methods not strictly dominated
on precision and recall together: no competitor matches or exceeds
both values and improves at least one.

<!-- methods -->
| Method | OrthoBench | VGNC | SwissTrees | TreeFam-A | Three Kingdoms | Mean | Primary | Balanced | Mean rank | P-R fronts |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoFinder-Phy | 72.74 | 98.85 | 84.84 | 79.19 | 98.86 | 86.90 | 85.48 | 86.41 | 1.8 | 4 |
| Broccoli | 67.32 | 97.77 | 82.22 | 78.04 | 98.36 | 84.74 | 82.44 | 83.90 | 3.4 | 1 |
| OrthoHMM2-Phy | 74.73 | 96.03 | 83.61 | 64.91 | 92.77 | 82.41 | 84.79 | 83.01 | 5.0 | 4 |
| Hieranoid 2 | 59.65 | 97.56 | 78.55 | 73.66 | 96.13 | 81.11 | 78.59 | 79.68 | 5.0 | 1 |
| SonicParanoid | 46.76 | 98.28 | 79.85 | 77.20 | 99.13 | 80.24 | 74.96 | 77.00 | 3.6 | 2 |
| OrthoHMM2-Seq | 71.58 | 75.05 | 70.16 | 67.23 | 91.59 | 75.12 | 72.26 | 77.99 | 7.2 | 0 |
| OrthoMCL | 55.07 | 64.20 | 76.66 | 75.37 | 98.89 | 74.04 | 65.31 | 75.35 | 6.0 | 2 |
| ProteinOrtho | 45.06 | 95.49 | 71.81 | 64.32 | 93.05 | 73.94 | 70.79 | 71.77 | 8.0 | 1 |
| FastOMA | 30.91 | 95.01 | 78.02 | 65.79 | 86.17 | 71.18 | 67.98 | 65.56 | 8.2 | 0 |
| OrthoFinder-Seq | 58.71 | 14.28 | 69.05 | 73.44 | 98.95 | 62.88 | 47.34 | 69.97 | 6.8 | 4 |
<!-- /methods -->

OrthoHMM2-Phy placed first on OrthoBench and second on SwissTrees.
It met the VGNC goal but missed the other four individual targets.
It and OrthoFinder-Phy were the only methods on the joint frontier
of three primary F1 scores. Each was on four precision-recall fronts,
not Three Kingdoms. Recovery did not increase the Phy front count.
Seq beat OrthoFinder-Seq on mean F1 but not mean rank. Its scores
were not on any of the five precision-recall fronts.

[R667](R667_inventory.tsv) and [R668](R668_agreement.tsv) verify
the eight external arms against the archived inputs and endpoint
conventions. [R669](R669_deltas.tsv) provides available family
contrasts, not evidence that every point ordering is stable.
For example the OrthoBench difference between Phy methods was
+1.99 pp, with a paired 95% interval of -3.84 to +8.60 pp.

The point ranking is not a count of family wins. OrthoHMM2-Phy with
recovery scored higher than OrthoFinder-Phy on 26 of 70 families,
tied on 10 and scored lower on 34. Leaving out one family at a time,
the narrowest weighted lead was +0.12 pp after omitting RefOG025,
which includes human TRAF4. Without recovery the same omission
reversed the ordering (-0.50 pp). Both OrthoHMM2 versions placed
the 13 reference members together. The OrthoFinder-Phy group also
contained 48 other proteins, including human TRAF1, TRAF2, TRAF3
and TRAF5, giving 624 extra pairs with reference members.

In RefOG049 (human FTCD), recovery joined two intact families of
eight and two proteins and increased the number of recovered pairs
from 29 to 45, without adding an off-reference protein. These 16
new pairs crossed the family boundary; none was evaluated in a
joint gene tree. They have medium confidence, not the status of a
reconciled speciation. These are illustrative cases, not independent
tests. See [R732](R732_examples.tsv), [event types](R732_events.tsv)
and [R733](R733_omissions.tsv).

In 20,000 paired resamples of OrthoBench, SwissTrees and Three Kingdoms
families, the five-score change versus control was +3.16 pp
[+2.77, +3.58] for Phy and +5.37 pp [+4.90, +5.90] for Seq.
Both improvements survived all 343 single-family deletions.
The Phy difference versus OrthoFinder-Phy was -4.49 pp
[-6.13, -2.79] for the five-score mean and -0.69 pp
[-3.34, +2.09] for the primary mean. These are **conditional**
intervals: VGNC labels are dependent and TreeFam-A is pooled,
so both were held fixed. These intervals do not account for
method selection or population sampling. See [R695](R695_changes.tsv).

### Would scoring genes give the same result?

No. A predicted singleton contains no pair but can be a perfect
match for gene precision. The [separate check](ORTHOBENCH_UNITS.md)
uses 1,895 labelled genes in 70 OrthoBench families. P is precision
and R is recall, in percent. For the last four columns the first
value uses all reported groups and the second omits groups reported
with just one member. A split family intersects at least two
groups. Missing genes are not assigned to a group. Only disjoint
outputs qualify: Broccoli assigned 385 proteins more than once
(two labelled). Its original pair score remains in the comparison.

<!-- gene_units -->
| Method | Run | Pair P | Pair R | Gene P | Gene R | Missing genes | Split families |
| --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoHMM2-Seq | control | 78.95 | 63.45 | 91.92 / 91.20 | 64.49 / 67.46 | 0.00 / 6.12 | 77.14 / 51.43 |
| OrthoHMM2-Seq | recovery | 79.49 | 65.10 | 91.55 / 90.86 | 66.03 / 68.56 | 0.00 / 5.38 | 71.43 / 48.57 |
| OrthoHMM2-Phy | control | 81.77 | 67.76 | 90.75 / 90.13 | 68.68 / 71.03 | 0.00 / 4.80 | 75.71 / 50.00 |
| OrthoHMM2-Phy | recovery | 81.86 | 68.74 | 90.69 / 90.06 | 69.61 / 71.79 | 0.00 / 4.59 | 70.00 / 47.14 |
| OrthoFinder-Phy | external | 66.07 | 80.91 | 86.85 / 86.39 | 81.46 / 83.65 | 0.00 / 3.01 | 55.71 / 31.43 |
| OrthoFinder-Seq | external | 45.71 | 82.04 | 80.05 / 79.41 | 82.55 / 84.75 | 0.00 / 3.01 | 54.29 / 30.00 |
| SonicParanoid | external | 36.54 | 64.92 | 90.91 / 90.51 | 65.82 / 69.10 | 0.00 / 8.07 | 67.14 / 35.71 |
| ProteinOrtho | external | 97.06 | 29.34 | 97.76 / 97.20 | 31.39 / 35.73 | 0.00 / 17.10 | 91.43 / 61.43 |
| FastOMA | external | 93.63 | 18.51 | 88.37 / 88.37 | 28.76 / 28.76 | 43.64 / 43.64 | 47.14 / 47.14 |
| OrthoMCL | external | 59.08 | 51.56 | 90.10 / 90.10 | 56.26 / 56.26 | 8.39 / 8.39 | 42.86 / 42.86 |
| Hieranoid 2 | external | 76.83 | 48.75 | 67.24 / 67.24 | 56.61 / 56.61 | 40.74 / 40.74 | 12.86 / 12.86 |
<!-- /gene_units -->

With all records retained, recovery increased gene recall by
1.54 pp in Seq and 0.93 pp in Phy. Each mode split four fewer
reference families, but gene precision decreased by 0.37 and
0.06 pp, respectively. The pair precision gains were +0.54
and +0.09 pp. The direction of these four changes persisted
without singletons. Thus precision was preserved on the original
point estimates, not under all definitions of a correct match.

The local pair score counts true pairs once, penalizes outside
partners for each labelled gene and divides family counts by
reference size minus one. The gene measures instead ask what
fraction of the predicted group belongs to the reference and
what fraction of the reference belongs to that group for each
assigned gene, including the gene itself. They average these
fractions within each family and weight families by reference
size. A family with no assigned genes scores zero. In both
calculations the same uncertainty mask applies to each family.

For Phy with recovery, counting self matches increased recall
by 0.87 pp. Dropping singletons instead gave 0.67 pp for self
matches and 2.38 pp for averaging over assigned genes, even
though this change hid 87 reference genes. No native pair count
or weighted pair score changed in any of the 11 partitions.
See [R1034](R1034_scores.tsv), [changes](R1034_deltas.tsv)
and the [per-gene check](R1035_checks.tsv).

In a separate readback of Supplementary Data 1 from
[Emms et al.](https://doi.org/10.1038/s41592-026-03126-6),
the three OrthoFinder3 sheets covered 15 species, including
three outside these 12. Two readers agreed on all seven
[continued cells](R1037_joins.tsv). Scoring the 12 shared
species without subtracting the local uncertainty masks matched
all seven published measures for all three sheets to the printed
precision. In each of the other three readings only gene precision
differed ([R1035](R1035_references.tsv)). This establishes a
numerical match, not unique identification of the authors' code.
The article's DB run includes trees and the Align_ST run uses a
supplied species tree. Neither represents the local Seq versus
Phy comparison. The external numbers are not part of the ranking.

### Why did the sign of the precision change reverse?

Each gene's purity is the proportion of its group drawn from
its reference family after removing uncertain assignments.
Gained and lost count genes with higher and lower purity.
Affected families contain at least one loss. P is the change in
precision in percentage points, with conditional 95% intervals.
Draws count the paired family resamples (of 20,000) with a pair
gain and gene loss. Omissions count the same outcome after dropping
one family at a time (of 70). This table keeps native singletons.

<!-- gene_precision -->
| Method | Gained | Lost | Affected families | Pair P | Gene P | Draws | Omissions |
| --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoHMM2-Seq | 5 | 84 | 9 | +0.544 [-0.360, +1.806] | -0.373 [-0.641, -0.126] | 16518 | 70 |
| OrthoHMM2-Phy | 0 | 19 | 3 | +0.088 [-0.222, +0.364] | -0.063 [-0.172, 0.000] | 13584 | 70 |
<!-- /gene_precision -->

For Phy, 134 genes gained reference partners without adding
outsiders. All 134 already belonged to groups of purity one.
Only 19 genes gained outside partners, in three families and
without any offsetting gains for those genes. More correct pairs
contributed +0.213 pp to pair precision and more incorrect pairs
contributed -0.125 pp. Only the latter group changed gene precision.

For Seq, 169 genes gained only reference partners, 49 gained
only outside partners and 35 gained both. Two lost outside
partners without losing reference partners. Those two alone
contributed +0.503 pp to pair precision but just +0.013 pp
to gene precision. A decline for 84 genes outweighed five
improvements on the gene scale. The [changes](R1040_components.tsv)
attribute contributions to the overall precision ratio, not
independent causal effects of model components.

These differences survived omission of any one reference, including
when excluding singleton records. The resampling intervals for
pair precision include zero and the magnitudes of the changes
are small. The [protocol](GENE_PRECISION.md) was set after observing
the direction of the score changes. It uses a separate random
sample from the earlier aggregate analysis. See the
[frequency of disagreement](R1041_signs.tsv) and [intervals](R1041_intervals.tsv).

### Did higher mean F1 imply that precision was preserved?

No. Keeping the predictions fixed and varying the weight of each
family in the same 20,000 draws improved mean F1 in every draw.
Precision fell on OrthoBench in 3,497 draws for Seq and 5,442 for
Phy. SwissTrees precision fell in 42 and 4,643, respectively.
Some draws lost precision on both. VGNC and TreeFam-A did not
vary, and Three Kingdoms precision remained one.

| Condition | Seq | Phy | Both in the same draw |
|---|---:|---:|---:|
| Higher mean F1 and better mean rank | 20,000 | 19,958 | 19,958 |
| No precision loss on any benchmark | 16,467 | 11,206 | 9,187 |
| Neither precision nor F1 lower on any benchmark | 16,467 | 9,507 | 7,797 |
| All numerical conditions below | 16,467 | 9,506 | 7,796 |
| All numerical conditions plus no recall loss | 14,705 | 8,317 | 6,504 |

The numerical comparison against the canonical control also requires
Three Kingdoms precision of one and a recall gain of at least two
percentage points on two or more benchmarks, including one primary
benchmark. Both conditions held in every draw. This does not repeat
selection, the historical comparison, transfer or efficiency tests.
The counts measure sensitivity to reference family composition,
not probabilities for new organisms. See [rules](PAIRED_REQUIREMENTS.md),
[joint counts](R1004_joint.tsv), [per-benchmark changes](R1004_rates.tsv)
and [independent reconstruction](R1005_checks.tsv).

### Could a few families account for the gain?

No, within the fixed panel. Allow zero, one or two family omissions
**per benchmark** in OrthoBench, SwissTrees and Three Kingdoms,
using R695's weights and keeping VGNC and TreeFam-A fixed. Across
all combinations the five-score F1 gain over control ranged from
5.03 to 5.48 pp (Seq) and 2.85 to 3.28 pp (Phy). Mean rank improved
by at least 0.8 and 0.4 places, respectively. Phy never caught
OrthoFinder-Phy on this mean (deficit 3.62 to 5.71 pp). The
primary mean was more sensitive: the Phy contrast with
OrthoFinder-Phy ranged from -2.63 to +0.64 pp.

Precision was not uniformly protected. Relative to the matched
control it fell in 12 Seq and 7 Phy subsets among 2,486 OrthoBench
choices. Among 172 SwissTrees choices, Phy lost precision in 17,
recall in 16 and F1 in one. Seq lost recall in one. The other
three endpoints showed no reversals. These are overlapping
reweightings of the same scores, not independent data or new
inferences. See the [design](FAMILY_PERTURBATIONS.md), [range and
sign counts](R942_contrasts.tsv), [guard counts](R942_protection.tsv)
and [second calculation](R943_checks.tsv).

### Would omitting taxa change the comparison?

Holding inference fixed, delete scoring rows incident to one or two
taxa and re-evaluate both methods on the same remaining labels.
[R919](R919_counts.tsv) retains the counts. [R920](R920_contrasts.tsv)
reproduces the one-taxon controls and extends to all pairs. Recovery
improved Seq F1 for every deletion. Phy F1 improved for every single
deletion and all but two paired deletions, both in SwissTrees
(maximum loss 0.0712 pp). Precision fell in one Seq and 135 Phy
contrasts. Phy recall fell in 45, all in SwissTrees. None lost both
precision and F1. These are overlapping perturbations of five
different endpoints, not trials: 1,225 of 1,511 are in SwissTrees
alone. No taxa were removed from inference.

Relative to OrthoFinder-Phy, recovery Phy matched or exceeded
precision but had lower recall in every deletion. The OrthoBench
F1 advantage held for all 12 single and 65 of 66 double omissions.
The SwissTrees deficit reversed for one of 49 single and 48 of
1,176 double omissions. The deficits on the remaining three
endpoints did not reverse. This qualifies the fixed-panel comparison;
it is not a test on new organisms.

### Where the recall gap remains

The first three columns give OrthoHMM2-Phy with recovery minus
OrthoFinder-Phy (3.1.5) in percentage points. The remaining
columns partition **dR**, not dF1. Each positive counts once, by
the last supporting stage of the OrthoHMM2 control. Each entry is
the recall mass of positives unique to OrthoHMM2 minus that unique
to OrthoFinder in the same category. Positive terms offset deficits.

<!-- gaps -->
| Endpoint | dP | dR | dF1 | Called | Candidate | Earlier group | Connected | Significant | Unscored | Weak |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoBench | +15.79 | -12.17 | +1.99 | +5.70 | -1.04 | -0.37 | -10.09 | -0.28 | -3.99 | -2.10 |
| VGNC | +0.49 | -5.86 | -2.83 | +0.25 | -1.42 | -2.83 | -1.63 | -0.05 | -0.17 | -0.03 |
| SwissTrees | +2.02 | -3.28 | -1.23 | +4.27 | -1.99 | -0.55 | -2.56 | +0.09 | -1.97 | -0.56 |
| TreeFam-A | +3.50 | -20.21 | -14.28 | +1.32 | -3.59 | -12.43 | -5.13 | -0.002 | -0.24 | -0.13 |
| Three Kingdoms | 0.00 | -11.22 | -6.08 | +0.61 | -0.56 | -1.35 | -2.56 | -0.33 | -4.61 | -2.43 |
<!-- /gaps -->

"Called" means called by the control. Among its misses, "Candidate"
denotes co-occurrence in a candidate family, "Earlier group" an
earlier co-clustering without a joint candidate, and "Connected" a
path in the graph without co-clustering. For disconnected pairs,
"Significant" means an observed HMM hit. Otherwise, "Unscored"
means forced evaluation found a passing direction absent from
the reported hits; "Weak" means neither direction passed. Shared
ineligible misses contribute zero. Values may not sum after rounding.

On OrthoBench, the connected category included 5,254 OrthoFinder-only
and four OrthoHMM2-only positives, a net -10.09 pp (family interval
-16.63 to -5.09). On Three Kingdoms, the unscored category accounted
for -4.61 pp (-6.19 to -3.17). On TreeFam-A, earlier co-clustering
accounted for -12.43 pp. These are descriptions of disagreements,
not the attainable gain from lowering a threshold. A change could
also lose correct predictions or introduce new false positives.

[R729](R729_labels.tsv) records the intersections. [R730](R730_paths.tsv)
applies the scoring weights before summation, including the smoothed
recall denominators on tree references. The constant smoothing term
cancels in contrasts. Paired intervals use the same 20,000 draws as
R669. No family interval is implied for VGNC or pooled TreeFam-A.

### Would gains in one class meet both goals?

The gap in mean F1 and the gap in mean rank need not close together.
Consider a deliberately favourable case for Phy: add every missed
positive in a control-history class, keep all earlier calls including
errors, and ignore conflicts among additions. Use the same classes
on every benchmark and hold all nine other entries fixed. These
calculations **use the answers**, including assignments to overlapping
families. They do not predict the effect of changing a pipeline step.

Restrict the additions first to positives called by OrthoFinder-Phy.
No single class could give both 85% mean F1 and mean rank at most 3.
Adding every such positive grouped at an earlier stage but separated
before the candidate families gave 85.06% and 3.8; adding only those
connected in the graph but never grouped gave 85.49% and 4.2.
All 48 of 128 subsets meeting both goals included the earlier-group
class. Only two pairs of classes sufficed: earlier groups plus
candidates (86.22%, 2.8) and earlier groups plus connected pairs
(87.99%, 2.6). In the second calculation, include also the positives
missed by both tools. Then either earlier groups (86.32%, 2.8)
or connected pairs (88.49%, 3.0) alone could meet both targets.
No particular class was necessary in that calculation.

These are **control** histories. In the separate add-only analysis
of the **recovery** families below, correcting all reachable misses
gave at most 84.97% and 4.2. Using the scheduled secondary queries
and unlimited passing partners instead gave at most 83.75% and
4.4, when there was no previous direct hit. Even for Seq under the
more liberal direct-hit scenario with both existing and all passing
new hits, the optimistic limit was 84.90% and 4.6. The other scenarios
are not additive. See the [definitions](JOINT_TARGETS.md),
[endpoint counts](R989_endpoints.tsv), [profiles](R989_profiles.tsv),
[requirements](R989_goals.tsv) and [independent checks](R990_checks.tsv).

### Which partners could the second search score?

The second search nominates at most one target per representative
and missing species. A different choice of target could supply a
new direct hit for at most 13 of 1,817 missed VGNC positives but
203 of 991 missed Three Kingdoms positives, with the requests and
scoring fixed. These are raw counts, not attainable increments in
weighted recall.

<!-- secondary -->
| Endpoint | Phy misses | Within species | Primary hit | Second only | Neither | Passing direction available | Passing only outside requests | Neither direction passes |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoBench | 16,842 | 0 | 1,860 | 150 | 14,832 | 1,217 | 6,465 | 7,150 |
| VGNC | 1,817 | 2 | 1,351 | 100 | 364 | 13 | 271 | 80 |
| SwissTrees | 987 | 3 | 132 | 6 | 846 | 108 | 308 | 430 |
| TreeFam-A | 22,186 | 592 | 7,488 | 353 | 13,753 | 1,282 | 7,970 | 4,501 |
| Three Kingdoms | 991 | 0 | 121 | 53 | 817 | 203 | 363 | 251 |
<!-- /secondary -->

The first four categories sum to all Phy misses after recovery.
The last three partition only the **Neither** column using forced
direction-specific HMM scores. Within-species exclusions apply to
QfO, not to the orthogroup benchmarks. Of the 817 unsupported
Three Kingdoms misses, 359 had a nonsingleton source with a missing
taxon but no selected representative in the pair. Another 308
had a representative that nominated another target. The remaining
150 included 121 singleton, 15 already represented, one empty
proposal and 13 below-cutoff cases. A proposal alone cannot establish
orthology. A different selection could displace a correct choice
or change other assignments, and an indirect bridge can recover
positives without proposing either endpoint.

[R832](R832_design.tsv) matched the per-taxon proposal counts and
all 609,972 new directed significant scores across the three inputs.
[R833](R833_positives.tsv) tracks both modes and both directions
against the original evidence. [R834b](R834b_room.tsv) separates
the search restrictions, and [the channel counts](R834b_channels.tsv)
include false positives. On QfO the two R809 replays agreed exactly
before thresholding on 17,173,639 proposals and scores, including
16,603,695 rejections. Both used the same input and indexing
implementation. This agreement cannot explain the separate failed
end-to-end or stock-package runs.

How much can target selection alone change? [R839](R839_units.tsv)
assigned each still missed pair without a primary or secondary hit
to at most one passing direction. The original schedule allows one
target per query and missing species. For each scoring unit, maximum
matching and a vertex cover of equal size certify the limit. For
Phy, only 450 of 1,217 such opportunities on OrthoBench and 794 of
1,282 on TreeFam-A fit at once. All 13 VGNC, 108 SwissTrees and
203 Three Kingdoms opportunities fit.

If every assigned pair became a true positive and all other calls
stayed fixed, Phy mean F1 would increase from 82.41% to 83.40%.
Even unlimited targets in scheduled directions yield only 83.75%.
Querying **all** family members against missing species with unlimited
targets would raise this optimistic value to 85.76%. In contrast,
using all existing direct hits to recover the missed positives
they support, with no new hits, would give 87.27%. These
[per-endpoint](R840_limits.tsv) and [mean](R840_summary.tsv)
calculations use reference labels, allow free reassignment without
displacing existing calls and ignore indirect effects and group
consistency. They bound direct additions under those assumptions,
not the effect of reclustering or phylogenetic inference.

That 87.27% scenario assumes that true pairs can be distinguished
perfectly. For VGNC, direct HMM hits support 1,451 uncalled
positives but also **155,598 uncalled eligible negatives**. On
TreeFam-A those counts are 7,841 and 8,791. A strong match need
not indicate orthology.

[R841](DIRECT_LIMITS.md) tested how far existing scores alone
could go. Rank uncalled direct hits by the higher normalized
directional score or by the lower score when both directions are
present. Repeat both rankings relative to the query's best match in
the target species. Include every tied score together. For each
rule, keep prior calls fixed and evaluate every possible cutoff.
These are pair additions, not necessarily valid group partitions.

- With one rule and cutoff shared across all five endpoints and
  no loss of recovery precision on any, the best result added one
  VGNC true positive. The mean F1 gain was **0.00045 pp**.
- Optimistically allowing each endpoint its own ranking and
  cutoff, mean F1 reached 82.56% with precision protected or
  84.75% without that constraint. This is an in-sample limit on
  these four score orders, not on methods using more evidence.
  [R842](R842_inventory.tsv) records the eligible uncalled counts,
  [R843](R843_choice.tsv) the prefix counts and [R844](R844_summary.tsv)
  the re-scored limits. No cutoff was adopted.

### Can one set of disjoint groups represent these relationships?

The **Seq F1** column is measured, with recovery enabled. The
other columns are properties of labels, not new inference results.
Eligible TP excludes within-species positives from the set of
possible calls, not from reference denominators. Retaining all
eligible positives forces the endpoints of each path into one group,
including any labeled negative spanning the path. The error floor
is a lower bound on incorrect calls plus missed eligible positives
for *any* disjoint grouping. The three F1 columns are percentages.

<!-- disjoint -->
| Endpoint | Eligible TP | Forced FP at all TP | Error floor | Seq F1 | Label example F1 | Upper limit |
| --- | --- | --- | --- | --- | --- | --- |
| VGNC | 23,932 | 4 | 4 | 75.05 | 98.07 | 99.99 |
| SwissTrees | 4,313 | 3,219 | 582 | 70.16 | 80.01 | 92.05 |
| TreeFam-A | 42,950 | 13,164 | 5,115 | 67.23 | 73.80 | 93.47 |
<!-- /disjoint -->

The forced negatives and upper limits allow a separate solution
per scoring unit. A path of two positive labels closed by a negative
requires at least one mistake. Charging each edge at most once
gives the error floor. Additional weightings bound F1, keeping
the original order of averaging, smoothing and scorer rounding.
An independent reader verified all 134,153 weighted path records,
including repeated paths with different weights. These are not
independent observations. See [protocol](GROUP_CONSTRAINTS.md),
[certificates](R870_verified.tsv) and [limits](R869_limits.tsv).

The [label example](R875_examples.tsv) uses **one** disjoint
assignment across all three endpoints. It preserves only the known
true Seq decisions, completes positive components free of scored
negatives, and otherwise separates unsupported genes. It increases
both axes on all three endpoints. This proves that disjointness
alone cannot explain the low scores. It does not show how to
identify the correct decisions without knowing the answers.
Requiring every eligible positive simultaneously, regardless of
errors, forces 3,684 VGNC negatives rather than four. No pair in
this union was labeled in opposite directions. The coupling arises
through other genes. See [joint design](GROUP_FEASIBILITY.md).

Native Phy reports pairwise relationships, not the complete set
of cross-species pairs in disjoint groups. Keeping every recovered
Phy true call within its reference unit and replacing the pairs
with a disjoint grouping would force at least 1,513 additional
SwissTrees and 1,729 additional TreeFam-A errors. This is not
an estimate of the effect of running Phy instead of Seq.
[R871](R871_closure.tsv) tests all 12 sets of predictions. A
conflict rules out exact reproduction with disjoint groups; no
conflict in the scored pairs does not demonstrate a partition.

Repeating this calculation for the *currently called* true
relationships across all three references ties 873 of the 14,201
VGNC false positives of recovery Seq to other correct calls. Only
two are required by its VGNC positives alone. The corresponding
fractions on SwissTrees and TreeFam-A are 934/1,337 and
2,906/5,641. The remaining errors could be removed if the
correct labels were known. These limits concern the scored
subset, not unannotated calls or practical separation by a model.
See [R877](R877_interaction.tsv).

### Which part of the Phy output makes the difference?

"Seq" and "Native" are the two registered products for QfO. "Group"
is a diagnostic: call every cross-species pair in a reported full-run
orthogroup. These three columns show F1 (%). OrthoHMM2 uses recovery.
OrthoFinder 3.1.5 Seq uses the pre-phylogenetic MCL checkpoint of
the same run as Native. Neither Group product is a separate method.

<!-- products -->
| Endpoint | Tool | Seq | Group | Native | TP omitted | FP omitted | Unique TP outside | Unique TP inside |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| VGNC | OrthoHMM2 | 75.05 | 70.67 | 96.03 | 476 | 17,403 | 29 | 56 |
| VGNC | OrthoFinder | 14.28 | 15.54 | 98.85 | 299 | 258,674 | 1,139 | 348 |
| SwissTrees | OrthoHMM2 | 70.16 | 69.63 | 83.61 | 115 | 2,074 | 45 | 111 |
| SwissTrees | OrthoFinder | 69.05 | 67.89 | 84.84 | 231 | 3,799 | 422 | 47 |
| TreeFam-A | OrthoHMM2 | 67.23 | 65.99 | 64.91 | 3,007 | 5,035 | 97 | 659 |
| TreeFam-A | OrthoFinder | 73.44 | 73.26 | 79.19 | 8,702 | 21,224 | 8,057 | 1,500 |
<!-- /products -->

TP and FP omitted count pairs in Group but not Native, within
each tool. No native call fell outside its own reported groups.
On SwissTrees the change in F1 from Group to Native was +13.98 pp
for OrthoHMM2 (paired tree interval +6.11 to +22.79) and +16.95 pp
for OrthoFinder (+8.32 to +26.70). On TreeFam-A the corresponding
changes were -1.07 and +5.93 pp. These contrasts depend on which
product is evaluated, not just on the use of trees.

The last two columns instead compare native predictions **between**
tools. Of 9,557 TreeFam-A positives called by OrthoFinder alone,
8,057 fell outside any shared OrthoHMM2 group and 1,500 were in
the same group but not called. Conversely, OrthoHMM2 alone called
756 positives, 659 within the same OrthoFinder group. Most
OrthoFinder-only true pairs also crossed OrthoHMM2 group boundaries
on VGNC (1,139/1,487) and SwissTrees (422/469). This localizes the
gap but does not identify a safe merger. Of 1,686 TreeFam-A errors
specific to OrthoFinder, 1,524 also crossed these boundaries. Counts
are not recall percentages; SwissTrees averages smoothed tree rates.

See [product definitions](PRODUCT_PATHS.md), [matched contrasts](R883_contrasts.tsv)
and [exclusive calls](R885_losses.tsv). The diagnostics use the same
two complete OrthoHMM2 products and OrthoFinder records as R827,
not a new inference, a union of outputs or a change in scoring.

The root hierarchical orthogroup table represented exactly the
reported OrthoHMM2 groups on all three datasets, with and without
recovery. The corresponding internal OrthoFinder 3.1.5 table,
completed with omitted singletons, further divided 21 groups on
OrthoBench, 32 on Three Kingdoms and 252 on QfO. None of the 70
OrthoBench or 255 Three Kingdoms unit counts changed. Among the
14,215,382 native QfO pairs, 16,109 crossed those later root
boundaries, including five true TreeFam-A pairs. They remain
native predictions. Treating each root group instead of each
reported group as a clique changed the **diagnostic** QfO F1 by
at most 0.016 pp. See [inventory](R886_inventory.tsv) and
[unit-based contrasts](R887_effects.tsv).

## Independent tests and stress tests

The first seven conditions used ten post-lock Zombi seeds and the
larger 16-taxon test used five additional seeds in two conditions.
Averages weight conditions within seed, not gene pairs as independent
replicates. No condition lost more than 0.5 pp F1. This criterion does
not excuse smaller precision losses. All evaluated inputs were
regenerated outside the original archive, 480 existing inferences
re-scored from raw outputs, and two fresh installed-wheel inferences
confirmed on regenerated inputs (R714-R717). These are reproduction
checks, not another independent set of 80 cases.

Changes are in pp with descriptive paired 95% intervals. Units are
YGOB pillars, consecutive 50-pillar blocks for the synteny studies
or simulation seeds. Rows sharing genes or histories are not
independent. [R902](R902_contrasts.tsv) contains the additional
conditions and scopes. The four YGOB scores use co-membership in
reported groups, not native pair calls. R902 corrects the YGOB Phy
product field in R719 only. The estimates and intervals are identical.

<!-- transfer -->
| Panel | Mode | Units | dP (pp) | dR (pp) | dF1 (pp) |
| --- | --- | --- | --- | --- | --- |
| YGOB | Seq | 10250 | +7.703 [+6.898, +8.538] | +2.023 [+1.810, +2.237] | +5.560 [+5.045, +6.092] |
| YGOB | Phy | 10250 | -0.068 [-0.093, -0.047] | +0.670 [+0.553, +0.794] | +0.316 [+0.252, +0.385] |
| AtAlpha | Seq | 145 | +0.057 [+0.042, +0.072] | +0.289 [+0.216, +0.366] | +0.142 [+0.106, +0.181] |
| AtAlpha | Phy | 145 | -0.003 [-0.015, +0.005] | +0.150 [+0.095, +0.209] | +0.085 [+0.054, +0.119] |
| TGD | Seq | 112 | +0.160 [+0.111, +0.211] | +1.092 [+0.826, +1.379] | +0.531 [+0.396, +0.679] |
| TGD | Phy | 112 | -0.004 [-0.022, +0.011] | +0.526 [+0.378, +0.687] | +0.276 [+0.197, +0.364] |
| Zombi, 70 cases | Seq | 10 | +0.213 [+0.135, +0.302] | +3.128 [+2.301, +3.939] | +2.510 [+1.731, +3.223] |
| Zombi, 70 cases | Phy | 10 | +0.011 [-0.027, +0.041] | +2.481 [+1.959, +3.052] | +1.888 [+1.414, +2.347] |
| Zombi, 10 cases | Seq | 5 | +3.659 [+0.573, +6.869] | -0.354 [-0.687, -0.049] | +2.055 [+0.297, +3.868] |
| Zombi, 10 cases | Phy | 5 | +0.012 [0.000, +0.035] | +0.076 [0.000, +0.158] | +0.044 [0.000, +0.091] |
| Doubled founders, 24, accelerated | Phy | 6 | -0.407 [-0.875, +0.034] | +4.743 [+3.399, +6.255] | +2.468 [+1.585, +3.369] |
| Doubled founders, 44, accelerated | Phy | 6 | -0.710 [-1.634, +0.090] | +9.921 [+7.689, +12.428] | +5.378 [+4.061, +6.866] |
| Segment order, 24, plain | Seq | 8 | -0.143 [-0.571, +0.292] | +2.361 [+1.414, +3.463] | +0.910 [+0.197, +1.742] |
| Segment order, 24, moved | Seq | 8 | +0.050 [-0.382, +0.512] | +1.789 [+1.105, +2.591] | +0.919 [+0.390, +1.532] |
| Segment order, 24, plain | Phy | 8 | -1.416 [-1.759, -1.087] | +3.472 [+1.825, +5.209] | +1.393 [+0.356, +2.441] |
| Segment order, 24, moved | Phy | 8 | -1.165 [-1.563, -0.826] | +2.462 [+1.301, +3.780] | +1.431 [+0.552, +2.387] |
<!-- /transfer -->

- In the 70 cases, mean Phy F1 was 91.08% without recovery,
  92.97% with it and 93.62% for OrthoFinder-Phy. The last two
  differed by -0.65 pp [-1.67, +0.26]. On the ten larger cases
  the difference was +0.12 pp [-0.84, +1.59]. Seq versus
  OrthoFinder-Seq differed by -1.92 and +1.09 pp, respectively.
  [R654](R654_contrasts.tsv) uses 160 fresh comparator runs and
  preserves within-seed pairing. The divergent Phy condition
  lost 0.20 pp precision versus control. Seq lost recall in both
  larger-panel conditions despite a gain in precision.
- On YGOB, Phy gained 3,998 true calls but 653 false ones.
  Its precision loss persisted in the paired pillar intervals.
  AtAlpha and TGD are restricted to putative within-pillar labels
  for partial proteome sets, not confirmed genome-wide truth.
  The 50-pillar blocks are a sensitivity analysis, not proven
  independent chromosomes. Their Phy precision intervals include
  zero. All 20 new high-confidence disagreements occurred in
  complementary joins without a direct primary hit, as did 490
  agreements (R710b).
- Artificial duplicated-founder histories exposed errors between
  ancestral copies: 7,617 of 7,630 added native errors in R466.
  In R487, Phy precision decreased on all eight 24-taxon histories
  with both original and permuted segment order. The stressor
  changes order within proteins, not file order. Neither design
  estimates prevalence in real proteomes.

### Did exact sequence overlap explain the yeast result?

The 16-species YGOB test measured co-membership, not native
ortholog pairs. Of 83,404 genes, [69 in ten pillars](R1013_exact.tsv)
had identical full-length matches to development proteins, ignoring
case and a terminal stop. The 69 genes encoded nine distinct strings.
Omitting them, or all 188 genes in their pillars, left the number
of true and false **additions** unchanged. The directions of both
precision and recall changes persisted. For example, Phy precision
fell by 0.069 pp [-0.093, -0.047] without those ten pillars.
This is an exclusion at scoring time, not a removal from inference.

A [second check](YEAST_EXPOSURE.md) used the earlier DIAMOND screen
to measure sequence similarity, not to call orthologs. The earlier
development input had 7,633 fewer QfO entries. Substituting the
corrected set used for scoring [changed no binary assignments](R1013_changes.tsv)
(71,714 positive genes, 6,952 positive pillars). This does not
mean identical alignments. Fourteen exact matches were screen
negative, and one screen-negative pillar contained an exact match
([cross-tabulation](R1014_classes.tsv)). Lack of a reported hit
is not evidence that a family lacks homologs.

The changes below are recovery minus same-mode control.
"New" counts only pairs absent in the control; its precision
is distinct from dP for all scored calls. A false pair contributes
half to each endpoint. Only the two screen strata partition the
original counts. The first three rows of each mode overlap.
[All six score sets](R1015_scores.tsv), [gains and losses](R1015_changes.tsv)
and [paired pillar intervals](R1016_effects.tsv) include both
modes; OrthoFinder comparisons are fixed, not re-selected.

<!-- overlap_yeast -->
| Mode | Mask | Pillars | Reference pairs | New TP / FP | New P (%) | dP (pp) | dR (pp) | dF1 (pp) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Seq | All | 10,250 | 597,090 | 12,301 / 1,298 | 90.46 | +7.703 | +2.023 | +5.560 |
| Seq | Omit exact genes | 10,250 | 596,256 | 12,301 / 1,298 | 90.46 | +7.710 | +2.026 | +5.562 |
| Seq | Omit entire pillars | 10,240 | 595,389 | 12,301 / 1,298 | 90.46 | +7.580 | +2.029 | +5.476 |
| Seq | Screen positive | 6,952 | 578,995 | 9,516 / 901 | 91.35 | +7.937 | +1.605 | +5.538 |
| Seq | Screen negative | 3,298 | 18,095 | 2,785 / 397 | 87.52 | +5.926 | +15.391 | +9.674 |
| Phy | All | 10,250 | 597,090 | 3,998 / 653 | 85.96 | -0.068 | +0.670 | +0.316 |
| Phy | Omit exact genes | 10,250 | 596,256 | 3,998 / 653 | 85.96 | -0.068 | +0.671 | +0.316 |
| Phy | Omit entire pillars | 10,240 | 595,389 | 3,998 / 653 | 85.96 | -0.069 | +0.671 | +0.317 |
| Phy | Screen positive | 6,952 | 578,995 | 2,812 / 207.5 | 93.13 | -0.014 | +0.486 | +0.248 |
| Phy | Screen negative | 3,298 | 18,095 | 1,186 / 445.5 | 72.69 | +1.298 | +6.554 | +3.642 |
<!-- /overlap_yeast -->

Screen-negative pillars contained 18,095 of 597,090 reference
pairs. Of 3,298 such pillars, 2,893 were singletons, compared
with 2,017 of 6,952 positive pillars. Their different composition
precludes attributing the contrasts to homology alone. The
analysis was retrospective and adds no independent test set.

### Why did yeast precision decrease more overall than in either stratum?

The [whole-pair count](R1027_pairs.tsv) helps interpret the 445.5
new Phy errors allocated to the negative stratum. Of 653 added
pairs joining distinct reference pillars, 390 joined two negative
pillars and 111 spanned strata, so 501 touched a negative pillar.
Of the same 653, 391 joined two singletons and 127 involved one
singleton. "Negative" and "Singleton" below count distinct FP
with at least one such endpoint. The columns overlap. A singleton
is a one-gene **reference** pillar; this does not establish whether
a protein really lacked a homolog.

<!-- composition -->
| Mode | Mask | New FP | Negative | Singleton | Neg. share before (%) | After (%) | Within (pp) | Shares (pp) | dP (pp) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Seq | All | 1298 | 529 | 813 | 2.77 | 3.40 | +7.8754 | -0.1728 | +7.7026 |
| Seq | Omit matching pillars | 1298 | 529 | 813 | 2.78 | 3.40 | +7.7549 | -0.1751 | +7.5799 |
| Phy | All | 653 | 501 | 518 | 3.41 | 3.67 | +0.0320 | -0.1005 | -0.0684 |
| Phy | Omit matching pillars | 653 | 501 | 518 | 3.42 | 3.67 | +0.0321 | -0.1006 | -0.0685 |
<!-- /composition -->

On all pillars, Phy precision was 55.92% before recovery and
57.22% after it in the screen-negative stratum, compared with
95.78% and 95.76% in the positive stratum. Thus the slight
shift in the share of predictions toward negative pillars
outweighed a small positive average within strata. In contrast,
the Seq within-stratum gains were much larger than the adverse
change in shares. "Within" weights each stratum's precision change
by its midpoint prediction share; "Shares" weights each change
in prediction share by midpoint precision. Their sum equals
the total precision change before rounding. See [strata](R1028_strata.tsv),
[whole-pair totals](R1028_burden.tsv) and [precision](R1028_precision.tsv).
This [retrospective identity](YEAST_MIX.md) does not estimate
what filtering on either label would achieve. Neither label was
available to the inference algorithm.

### A change in refinement at 50 species

The [nested test](BROAD_PROTOCOL.md) kept 48 species, their sequences
and their true relationships fixed. Each of eight new simulated
histories contributed four nested inputs. All 192 inferences completed
and an independent [readback](R753_verified.tsv) verified all 384
full and shared score rows. Below, F1 is the mean percentage across
histories on the shared 48. Changes compare recovery with its control
in pp, with 95% intervals from 20,000 paired seed resamples. Do not
count an input size or a pair as an independent history.

<!-- broad -->
| Mode | Input taxa | Control F1 | Recovery F1 | OrthoFinder F1 | dP | dR |
| --- | --- | --- | --- | --- | --- | --- |
| Seq | 48 | 68.31 | 73.88 | 69.97 | +2.44 [+1.91, +2.99] | +9.93 [+8.58, +11.19] |
| Seq | 49 | 68.28 | 73.92 | 70.04 | +2.47 [+1.99, +2.95] | +10.11 [+8.67, +11.39] |
| Seq | 50 | 66.88 | 75.37 | 70.03 | +3.48 [+2.92, +4.11] | +14.37 [+13.14, +15.76] |
| Seq | 51 | 66.98 | 75.45 | 69.94 | +3.47 [+2.94, +4.04] | +14.32 [+13.53, +15.51] |
| Phy | 48 | 86.98 | 92.29 | 95.00 | -0.57 [-1.25, -0.13] | +9.33 [+8.06, +10.75] |
| Phy | 49 | 86.86 | 92.31 | 94.92 | -0.56 [-1.21, -0.16] | +9.55 [+8.11, +11.11] |
| Phy | 50 | 83.83 | 90.55 | 96.58 | -1.21 [-2.13, -0.40] | +11.60 [+9.92, +13.23] |
| Phy | 51 | 84.02 | 90.54 | 95.20 | -1.32 [-2.40, -0.47] | +11.36 [+9.98, +12.67] |
<!-- /broad -->

At 50 species, Seq with recovery exceeded OrthoFinder-Seq by 5.34 pp
F1 [3.41, 6.87]. Phy with recovery fell short of OrthoFinder-Phy by
6.03 pp [-7.48, -4.57]. The latter difference reflects lower recall
(-12.52 pp), despite a 1.74 pp higher precision point estimate.
See [R707](R707_effects.tsv), including the full-input and
neighboring-step contrasts. Recovery improved Phy F1 over its own
control, but lowered precision in seven of eight histories here.
The [origin counts](R755_origins.tsv) assign all 11,954 added errors
to complementary joins, 10,881 between founders with short stems.
Isolated-copy joins added 11,258 true pairs and no observed errors
in six active histories. This does not imply error-free recovery in
other settings. [R766](R766_channels.tsv) separates their contributions.

Moving from 49 to 50 taxa decreased the share of true pairs together
in a candidate by 5.40 pp. [Replaying refinement](R787_effects.tsv)
assigned -5.39 pp to the change of branch and -0.01 pp to the change
of sample under the specified decomposition. The large-copy split
accounted for -10.95 pp, partly offset by other branch changes.
These are candidate pairs, not final predictions.

In a [post hoc ablation](COPY_DOWNSTREAM.md) with recovery at 50
species, skipping only that split raised Phy F1 to 96.10% (change
+5.55 pp [2.90, 8.10]). Precision increased 0.12 pp and recall
9.79 pp. The same change reduced Seq precision by 5.91 pp and
Seq F1 by 0.53 pp. The guide files did not change. The experiment
neither eliminates the Phy precision loss relative to the control
nor establishes transfer of the ablation. No deployment decision
uses these exposed results. See [R794](R794_effects.tsv).

### Does the same copy split limit recall in QfO?

Yes, at a precision cost. Start from the canonical Phy control,
**before** enabling family recovery. Hold the primary HMM search
and graph constant. Change only the indicated refinement steps,
rebuild expanded candidates, infer the species tree again, and
reconcile the gene trees. Unchanged, verified raw gene trees could
be reused. The numbers below are the F1 percentages of the
**delivered native pairs**, not the accuracy of treating all
members of a large candidate as orthologs.

| Disabled step | Pairs | VGNC | SwissTrees | TreeFam-A |
| --- | ---: | ---: | ---: | ---: |
| None | 5,953,050 | 90.21 | 83.13 | 61.58 |
| Medium only | 6,053,886 | 90.20 | 83.60 | 62.08 |
| Large only | 7,515,383 | 97.03 | 83.21 | 68.98 |
| Both | 7,606,481 | 97.03 | 83.67 | 69.30 |

Disabling the large split alone gained 3,044 true calls and lost
87 on VGNC. False calls increased from 13 to 83. In TreeFam-A
it added 4,339 true and 756 false calls and removed 342 true and
47 false calls. Recall rose 9.18 pp but precision fell 2.05 pp.
Disabling both splits gained 9.53 pp of TreeFam-A recall at a
cost of 1.89 pp of precision. Even removing the medium split alone
failed the exact VGNC precision and F1 checks: 5 recovered, 8 lost,
13 errors unchanged. The precision decrease was 0.0000101 pp.
This is a decision under the fixed guard, not evidence that such
a small difference is biologically important.

The offline official QfO workflow retained every submitted pair in
each of the three interventions. All 27 endpoint-specific values
of precision, recall and F1 matched the local calculation exactly.
These validate scoring, not the inferred biology. See [R800](R800_scores.tsv)
for counts at all stages, [R801](R801_effects.tsv) for paired
effects, [R805](R805_native.tsv) for independent readback and
[the protocol](COPY_QFO.md). No change to the primary results.

### How much of the split does recovery undo?

Now add family recovery to each of the four settings. R812..815
used the same primary graph, chose representatives afresh and
repeated the second HMM search, rooting and reconciliation. Matched
unrooted gene trees could be reused. The three scores apply to the
final set of native pairs under each setting. Recovery dR compares
to **the same policy without recovery**. The last column instead
follows the actual true pairs added by family joins in the original
setting. How many would already be present with the indicated split
policy and no recovery? It excludes changes due only to rerooting.

<!-- copy_recovery -->
| Policy | Endpoint | Pairs | P (%) | R (%) | F1 (%) | Recovery dR (pp) | Original joins in base |
| --- | --- | --- | --- | --- | --- | --- | --- |
| observed | VGNC | 6,852,974 | 99.94 | 92.41 | 96.03 | +10.20 | 0/2437 |
| observed | SwissTrees | 6,852,974 | 95.80 | 74.17 | 83.61 | +0.55 | 0/76 |
| observed | TreeFam-A | 6,852,974 | 95.96 | 49.05 | 64.91 | +3.71 | 0/1583 |
| no_medium | VGNC | 6,943,200 | 99.94 | 92.40 | 96.02 | +10.20 | 0/2437 |
| no_medium | SwissTrees | 6,943,200 | 95.81 | 74.91 | 84.08 | +0.55 | 0/76 |
| no_medium | TreeFam-A | 6,943,200 | 96.01 | 49.52 | 65.34 | +3.65 | 12/1583 |
| no_large | VGNC | 8,152,239 | 99.64 | 94.75 | 97.13 | +0.19 | 2366/2437 |
| no_large | SwissTrees | 8,152,239 | 95.82 | 74.51 | 83.83 | +0.78 | 0/76 |
| no_large | TreeFam-A | 8,152,239 | 94.00 | 55.52 | 69.81 | +1.00 | 1200/1583 |
| neither | VGNC | 8,220,617 | 99.64 | 94.75 | 97.13 | +0.19 | 2364/2437 |
| neither | SwissTrees | 8,220,617 | 95.82 | 75.25 | 84.29 | +0.78 | 0/76 |
| neither | TreeFam-A | 8,220,617 | 94.08 | 55.84 | 70.09 | +0.98 | 1213/1583 |
<!-- /copy_recovery -->

Disabling only the large split reduced the VGNC recall gain from
10.20 to 0.19 pp. The no-recovery predictions already contained
2,366 of the 2,437 VGNC positives added by the original joins,
1,200 of 1,583 TreeFam-A positives but none of the 76 SwissTrees
positives. Thus recovery and less splitting are not additive or
interchangeable. With recovery, omitting this split raised the VGNC
false-positive count from 13 to 83. Disabling only the medium
split lost three VGNC positives on balance with no decrease in
errors. Neither observation supports changing the default.

These are [development contrasts](COPY_RECOVERY.md), not new
official submissions or fresh runtime estimates. See the
[rooting control](COPY_RECOVERY_ROOTS.md), [pair movements](R816_changes.tsv),
[overlap](R816_overlap.tsv) and [effects](R817_effects.tsv).
The SwissTrees F1 gain of 0.68 pp when both splits were disabled
with recovery had a paired family interval of 0 to 1.72 pp.

### Was that gain due to the species tree?

The two QfO guides shared 42 of 76 nontrivial rooted clades.
Supplying the original guide to its own families reproduced the
original predictions. Swapping guides while holding the families,
unrooted gene trees and membership constraints fixed **did** change
predictions. With the medium split active and the original families,
the swap added 73,819 pairs and removed 89,781. None of the affected
pairs changed a VGNC or SwissTrees decision. TreeFam-A gained 54
true and two false calls but lost 91 true and eight false calls.

Average the two orders of changing the families and the guide. The
contributions below sum to the F1 change (pp) from disabling the
large split before family recovery was introduced. The family term
includes the resulting alignments, gene trees, bypass decisions
and constraints. It does not isolate an alignment effect.

<!-- guide_swap -->
| Medium split | Endpoint | Families | Guide | Combined |
| --- | --- | --- | --- | --- |
| On | VGNC | +6.824 | 0 | +6.824 |
| On | SwissTrees | +0.072 | 0 | +0.072 |
| On | TreeFam-A | +7.498 | -0.095 | +7.404 |
| Off | VGNC | +6.830 | 0 | +6.830 |
| Off | SwissTrees | +0.072 | 0 | +0.072 |
| Off | TreeFam-A | +7.314 | -0.092 | +7.222 |
<!-- /guide_swap -->

Rounding affects sums. The TreeFam-A precision cost also came
mainly from changing the families (-2.079 pp with the medium split
active), not the guide (+0.032 pp). The SwissTrees F1 interval was
0 to +0.239 pp with the medium split active, from 20,000 paired
draws of 18 families. These swaps explain this intervention only;
they do not compare inferred trees against a known species history.
See [protocol](COPY_GUIDES.md), [movements](R824_moves.tsv) and
[the full contrasts](R825_effects.tsv).

### Would a second set of families help?

Consider positives called by OrthoFinder-Phy but missed by R138
after an earlier separation into groups. Disabling the large-family
copy split reunited 675 of 691 such VGNC relationships in candidate
families, none of 48 SwissTrees relationships and 5,085 of 5,446
TreeFam-A relationships. The resulting pipeline called 605, zero
and 2,783, respectively. In TreeFam-A, 2,302 relationships were
still missing **within** the enlarged families. The gains were
not free. Across all TreeFam-A scores this change added 3,152
correct calls and 692 errors, removed 332 correct calls and 49
errors, and reduced precision by 1.96 pp. VGNC precision fell by
0.31 pp. Counts refer to observations within scoring units.
See [question](PARTITION_PATHS.md), [paths](R993_paths.tsv) and
[changes](R993_movements.tsv).

The [agreement analysis](SPLIT_AGREEMENT.md) classified each extra
pair by the subset of alternative copy policies that predicted it
and whether an agreeing policy predicted it before recovery. Simply
adding the union supplied 680 VGNC positives and 73 errors, 95
SwissTrees positives without scored errors, and 3,414 TreeFam-A
positives and 706 errors. TreeFam-A precision fell 2.04 pp. Among
all 16,384 ways to accept or reject the 14 classes, mean F1 reached
at most 84.02% without the precision and F1 requirements and 82.47%
with them. Even the latter assumes no cost or side effects outside
QfO. The protected mean rank could not improve. This is a limit for
these evidence classes, not for family recovery in general
([counts](R911_endpoints.tsv), [limits](R911_limits.tsv),
[independent checks](R912_checks.tsv)).

A [different substitution](FAMILY_EXCHANGE.md) used the second
partition's own species tree. Keep a block of candidate families
only if every earlier group and call survives and neither protein
in any new pair had an earlier partner from the other's species.
On the same 50- and 51-species stress histories, the mean gains
in F1 were 4.88 and 4.85 pp ([paired intervals](R916_effects.tsv)).
Of 25,295 additional pairs on QfO, six were scored, all TreeFam-A
positives. Mean F1 increased only 0.0025 pp. Here and below, even
a positive change of this size falls short of the 0.20 pp criterion
for further tests against R138. See [R914](R914_scores.tsv) and
[R916](R916_panel.tsv).

Keeping the same inferred species tree, a second partition could
supply calls for species lacking any partner. Require the new
partition to retain every old group and pair before accepting a
component. This [one-guide comparison](SINGLE_GUIDE_COST.md) gave
a misleading impression in isolation: Phy F1 improved 4.55 and
4.22 pp in the 50- and 51-species simulations on the full inputs,
respectively. On QfO only six of the 4,190 additions had labels.
All six were TreeFam-A positives. The change in five-score mean F1
was +0.0025 pp. Filtering before tree reconstruction gave the same
decisions and reduced the estimated additional workload from
2,930 to 705 gene trees. This is not an observed speedup.
See [R926](R926_scores.tsv) and [R928](R928_work.tsv).

Requiring [reciprocal matches along two branches](PATH_QUARTETS.md)
improved mean F1 by 0.099 pp but lost precision on two benchmarks.
On OrthoBench the five scored direct matches were correct; the
errors came from pairs added indirectly by the family join.
On TreeFam-A the reverse occurred: all three new errors were
direct matches. Thus dropping the indirect calls alone would not
protect precision. Neither intervention met the acceptance rules.
See [R931](R931_checks.tsv) and [R932](R932_effects.tsv).

Rather than replacing an entire family, another test kept new pairs
from a second set of trees only where neither gene had a partner in
the other species. Removing new calls incompatible with local gene
relationships or the species tree left 177,788 additional pairs.
VGNC scored 337 as true and 18 as false; SwissTrees scored six as
true and none as false; TreeFam-A scored 270 as true and 41 as
false. The assessments overlap, and unassessed pairs count in
neither category. Mean F1 rose 0.275 pp, but precision fell 0.079 pp
on VGNC and 0.126 pp on TreeFam-A. Even recovering every remaining
VGNC positive without a further error could not restore the R138
precision if all these calls were retained. See [protocol](DONOR_PRUNING.md),
[checks](R939_checks.tsv), [point estimates](R940_effects.tsv) and
[paired intervals](R940_paired.tsv).

For the earlier separations above, the alternative trees in this
experiment supplied 605 VGNC and 2,771 TreeFam-A positives. Of
these, 581 and 2,647 filled vacant partner slots, but only 326
and 244 passed the consistency checks. None of the 48 SwissTrees
relationships was supplied. Unlike the unrestricted comparison,
this second partition used the original species tree.
See [donor paths](R993_donors.tsv).

Two [ways](DUAL_WITNESSES.md) of applying [HMM evidence](COMPONENT_WITNESSES.md)
illustrate the remaining difficulty. Requiring reciprocal evidence
and agreement on additional partners before pruning admitted
107 true VGNC pairs without errors, no scored SwissTrees changes
and 11 true TreeFam-A pairs with two errors. Requiring support
that connected earlier fragments **after** pruning instead added
46 true VGNC, six true SwissTrees and 13 true TreeFam-A pairs, again
with two TreeFam-A errors. The SwissTrees F1 change was +0.144 pp
(paired interval 0 to +0.473). Both methods lost TreeFam-A precision
and neither increased mean F1 by more than 0.055 pp. See
[R951](R951_effects.tsv), [R955](R955_effects.tsv) and the
[paired estimates](R955_paired.tsv).

Would an error-free choice among the proposed components have helped?
Just 12 components contained both correct and incorrect additions
among those assessed; they accounted for 17 of 18 VGNC and 23
of 41 TreeFam-A errors. Keeping only the components with scored
positives and no scored errors would raise mean F1 by 0.255 pp.
Allowing any whole-component choice that preserved precision and
F1 would give at most 0.268 pp. Both calculations use the true
labels. Neither is a prediction rule. See [error concentration](R954_exposure.tsv)
and [conditional bounds](R954_limits.tsv).

### Are the conflicts unavoidable?

Removing all proposals involved in a conflict at once could discard
several valid alternatives. Of 1,524,641 proposals for vacant slots,
269,819 could not be retained even if all other proposals could be
chosen freely. Each would introduce an incompatible triple or a
four-vertex path with the fixed calls. This test ruled out 142 of
634 new VGNC positives and 664 of 2,915 new TreeFam-A positives. It
did not rule out any of the 69 VGNC errors or 578 of the 680
TreeFam-A errors. The surviving set need not itself be compatible.
Even allowing every surviving true addition and no new errors
would give at most 83.55% mean F1 and a mean rank of 4.6.

Instead of removing every remaining conflict at once, the next
test removed the weakest conflicting HMM matches first, including
ties. Among the 278,196 additional calls, VGNC scored 342 as true
and 14 as false, SwissTrees six as true and none as false, and
TreeFam-A 318 as true and 34 as false. Mean F1 increased by
0.299 pp but precision fell by 0.061 pp on VGNC and 0.087 pp on
TreeFam-A. Waiting to resolve conflicts between proposals therefore
did not preserve precision. See [protocol](UNAVOIDABLE.md),
[verification](R996_checks.tsv), [added and lost calls](R997_attrition.tsv)
and [five-score results](R997_panel.tsv).

A [further test](SUPPORTED_COMPLETION.md) started with 10,623 of
these 278,196 pairs that had uncontradicted reciprocal HMM support.
Adding links required by local consistency brought the total to
27,480. Keeping only components without unresolved conflicts left
12,107 pairs, of which 7,481 were initial matches and 4,626 were
additional links. On VGNC the two sets added 186 and two true
calls, respectively, and one and zero errors. On TreeFam-A they
added 25 and 18 true calls and four and three errors. No retained
addition was assessed by SwissTrees. Mean F1 increased 0.100 pp but
both measured precisions fell. Even choosing only true additions
from all 27,480 links before the final checks would improve mean
F1 by at most 0.161 pp. See [call origins](R1002_origins.tsv),
[precision and recall](R1002_effects.tsv) and [scores](R1002_panel.tsv).
This rules out attaining the 0.20 pp threshold with this narrower
source of evidence, not other ways of inferring missing relationships.

### Could the sequence method exchange misplaced copies?

Swapping genes between groups can separate paralogs without joining
the entire groups. Using only reciprocal HMM matches to assign two
copies to separate [tracks](COPY_PHASE.md) changed 142 cross-species
predictions on QfO. In the scored subset, two VGNC true calls were
added and two errors removed. There were no other score changes in
the five benchmarks. The improvement of 0.0013 pp in mean Seq F1
fell short of the 0.2 pp requirement. No tested variant gained even
0.01 pp. Selecting changes using the true answers and ignoring
whether they could coexist in a partition would allow a gain of
1.96 pp in the same two-group contexts. That difference measures
how little of the opportunity the rule used, not an estimate of
recoverable accuracy. See [coverage](R935_coverage.tsv),
[movements](R936_effects.tsv) and [bounds](R936_panel.tsv).

## Functional annotations

GO, EC and FAS are not orthology F1 scores. These means apply to
the scored subset of QfO submissions. Shared counts require a score
in both runs, not merely the same pair in each input.

<!-- functions -->
| Mode | Measure | Control | Recovery | Scored before | Scored after | Shared | Changed |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Seq | GO | 0.47240 | 0.47254 | 145,312 | 166,541 | 139,018 | 0 |
| Seq | EC | 0.93163 | 0.92497 | 186,064 | 208,534 | 185,160 | 0 |
| Seq | FAS | 0.77822 | 0.76041 | 38,543 | 39,685 | 117 | 0 |
| Phy | GO | 0.49024 | 0.48713 | 84,021 | 97,467 | 82,194 | 0 |
| Phy | EC | 0.96538 | 0.95604 | 118,067 | 127,032 | 115,979 | 0 |
| Phy | FAS | 0.76312 | 0.74556 | 176,308 | 95,376 | 2,359 | 0 |
<!-- /functions -->

No shared pair changed value. Differences in GO and EC reflect
different sets of pairs receiving scores. FAS randomly subsamples
without a user-supplied seed; the two retained samples are not
matched. Do not treat its sample fractions as complete annotation
coverage. See [R721](R721_functional.tsv).

The [original-family control](R774_transitions.tsv) scored
0.49063 for GO and 0.96762 for EC. Expansion changed these means
by -0.00039 and -0.00224. Recovery changed them by a further
-0.00311 and -0.00934. No shared scored pair changed its value
in any of the three pairwise comparisons. The larger decreases
reflect the composition of the new calls. Among complementary
joins without a significant direct primary hit, 8,273 of 788,666
pairs received GO scores and 5,110 received EC scores. Relative
to the retained subset, their contributions to the changes were
-0.00373 and -0.00963, partly offset by other changes. Neither
the absence of a primary hit nor a lower functional score implies
an incorrect assignment. The same category recovered 65 SwissTrees
positives. See [R774](R774_channels.tsv) and [R700](R700_bins.tsv).

Accounting for **both** searches makes the distinction clearer.
Among the 788,666 joins without a direct primary hit, 27,910 had a
direct supplementary hit and 760,756 had neither. The former
recovered 35 VGNC positives and no SwissTrees positives, the latter
9 and 65. In TreeFam-A the latter class added 279 positives and
16 negatives. Most additions are unlabelled in each assessment.
The subset with no direct hit contributed -0.00366 to the change
in GO and -0.00963 to EC (7,936 and 4,838 scored additions). A
direct-hit requirement would discard genuine orthologs. These
counts describe the calls, not a second-search ablation. See
[R777 counts](R777_pairs.tsv) and [score contributions](R777_function.tsv).

[R734](R734_scores.tsv) checks the raw scored subsets of all ten
configurations. Proteins (%) is the fraction of 984,137 QfO input
proteins participating in at least one submitted cross-species pair,
not recall. Each n is the **number actually scored**. FAS eligibility
was the submitted count, even for independently subsampled runs.

<!-- coverage -->
| Configuration | Submitted | Proteins (%) | GO | GO n | EC | EC n | FAS | FAS n |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OrthoFinder-Seq | 163,277,439 | 76.22 | 0.40704 | 1,979,084 | 0.75364 | 1,660,940 | 0.56175 | 10,933 |
| OrthoFinder-Phy | 14,215,382 | 74.67 | 0.46955 | 163,557 | 0.93613 | 175,361 | 0.69142 | 53,367 |
| Broccoli | 14,898,908 | 71.48 | 0.46598 | 166,769 | 0.91687 | 190,000 | 0.67824 | 45,445 |
| SonicParanoid | 15,248,739 | 68.83 | 0.45438 | 197,930 | 0.87276 | 244,356 | 0.73668 | 53,329 |
| Hieranoid 2 | 10,411,881 | 65.95 | 0.46448 | 146,269 | 0.94138 | 165,960 | 0.74332 | 83,290 |
| OrthoMCL | 14,378,089 | 65.12 | 0.46375 | 175,181 | 0.92133 | 220,622 | 0.73375 | 102,197 |
| OrthoHMM2-Seq | 10,764,572 | 63.74 | 0.47254 | 166,541 | 0.92497 | 208,534 | 0.76041 | 39,685 |
| OrthoHMM2-Phy | 6,852,974 | 62.61 | 0.48713 | 97,467 | 0.95604 | 127,032 | 0.74556 | 95,376 |
| FastOMA | 15,008,180 | 59.47 | 0.43689 | 171,132 | 0.89717 | 178,598 | 0.65437 | 18,224 |
| ProteinOrtho | 4,695,385 | 55.57 | 0.48634 | 89,609 | 0.96317 | 143,135 | 0.81359 | 2,744,946 |
<!-- /coverage -->

OrthoHMM2-Phy covered 616,121 proteins (62.61%) versus 74.67% for
OrthoFinder-Phy. Higher mean GO and EC scores for OrthoHMM2-Phy do
not mean that the same predictions received better scores. The shared
84,253 GO pairs had the same mean (0.49318), as did the shared 107,080
EC pairs (0.97073). The latter accounted for 84.29% and 61.06% of
the respective EC samples. On the remaining EC pairs the ordering
reversed (0.87719 versus 0.88187). Only 262 FAS pairs were scored in
both runs, making a same-set explanation of the overall FAS gap
particularly inappropriate. [R735](R735_overlap.tsv) gives all paired
contrasts against recovery Phy. No pair scored by two methods in
these contrasts changed its value. Of the 30 raw files, 6 had recovery
scoring receipts, 6 comparator execution hashes, 12 later hashes and
6 retrospective readbacks (Broccoli and Hieranoid 2). Retrospective
agreement is not proof of the original execution environment.

## Efficiency

The first two timing studies used the shared Threadripper, 32 physical CPU
cores, 128 GiB per allocation and nested 4/8/12-proteome OrthoBench
inputs. Three balanced sequential blocks per study, fresh outputs,
no reuse of predictions. The boundary includes required CLI
preprocessing through inference, not optional exports. Times and
memory are medians. Ratios are medians of within-block ratios,
not ratios of displayed medians. In the later study divide R138
by its e5c control. Peak is task memory, distinct from sampled
RSS and anonymous memory. The last column alone uses the earlier
study, dividing full OrthoFinder by its own e5c control.

<!-- cost -->
| Proteomes | Mode | Control s | Recovery s | Wall ratio [range] | CPU ratio | Recovery GiB | Peak ratio | Earlier OF-Phy / control |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 4 | Seq | 109.6 | 118.8 | 1.140 [1.045, 1.268] | 1.065 | 1.47 | 1.022 | 10.503 |
| 8 | Seq | 347.3 | 328.7 | 0.977 [0.946, 1.250] | 0.976 | 2.76 | 0.961 | 8.626 |
| 12 | Seq | 621.2 | 624.1 | 1.060 [0.853, 1.127] | 1.011 | 4.22 | 1.005 | 5.869 |
| 4 | Phy | 1231.1 | 1309.0 | 1.068 [0.946, 1.126] | 0.982 | 3.20 | 1.022 | 0.920 |
| 8 | Phy | 2857.6 | 2103.0 | 0.949 [0.736, 0.950] | 1.026 | 3.53 | 0.930 | 1.366 |
| 12 | Phy | 4526.7 | 3198.1 | 0.816 [0.618, 1.002] | 1.045 | 4.64 | 0.892 | 1.031 |
<!-- /cost -->

The 4-proteome Seq median exceeded the 10% wall-time objective.
[Bottleneck records](R613_attribution.tsv) separate five individual
wall overages and one CPU overage; summed worker times are not
wall time. The added stages took a median 12.68% of control time
on the smallest Seq panel. No individual peak-memory ratio exceeded
1.10. [R712](R712_recovery.tsv) reports the two extra stages within
full inputs; together they occupied 1.74-2.93% of Seq and 0.19-0.73%
of Phy elapsed time, not the cost of all downstream changes.

Control scientific products matched across the two studies, yet
median control wall times in the later window were 1.65-2.71 times
the earlier values. The load and time ranges did not overlap in each of six
comparisons ([R713](R713_drift.tsv)). Do not divide an earlier
OrthoFinder time by a later R138 time, normalize away host activity,
or claim that Phy is generally faster from these data.

### Did the small Seq overhead recur?

A separate check rotated three builds through each of three
sequential blocks on the same four proteomes (73,266 genes).
All nine runs reproduced their respective R179 scientific outputs.
Original: canonical control without recovery (`e5c44d89`).
Frozen: R138 with recovery (`967f2b39`). Release: the later
development build with recovery (`f9409c9d`). Each run used
a new process and output directory. This measures end-to-end
cost including startup, not time spent compiling.

<!-- startup -->
| Resource | Build | Reference | Build median | Reference median | Paired ratio [range] | Ratio MAD |
| --- | --- | --- | --- | --- | --- | --- |
| Wall (s) | frozen | original | 163.05 | 145.75 | 1.119 [0.901, 1.124] | 0.005 |
| Wall (s) | release | original | 158.85 | 145.75 | 1.090 [0.855, 1.274] | 0.184 |
| Wall (s) | release | frozen | 158.85 | 163.05 | 0.974 [0.950, 1.134] | 0.024 |
| CPU (s) | frozen | original | 919.64 | 881.54 | 1.046 [1.043, 1.050] | 0.003 |
| CPU (s) | release | original | 923.28 | 881.54 | 1.058 [1.006, 1.092] | 0.034 |
| CPU (s) | release | frozen | 923.28 | 919.64 | 1.014 [0.962, 1.039] | 0.025 |
| Peak (GiB) | frozen | original | 1.49 | 1.42 | 1.053 [1.020, 1.065] | 0.013 |
| Peak (GiB) | release | original | 1.50 | 1.42 | 1.030 [1.008, 1.070] | 0.021 |
| Peak (GiB) | release | frozen | 1.50 | 1.49 | 1.010 [0.947, 1.016] | 0.007 |
<!-- /startup -->

The median paired increase over the control exceeded 10% again
for R138 (11.9%). With the later build it was 9.0%, but the range
included both a decrease of 14.5% and an increase of 27.4%. Relative
to R138 the later build used 42.1% less elapsed time for the search
for missing species (median ratio 0.579, range 0.474 to 0.650).
Together the two added stages took 8.90 s rather than 15.92 s
(medians). The paired ratio for the entire command was 0.974.
The later build took longer in block C despite the reduction in
search time. Mean host activity outside each task ranged from
182.3 to 186.3 busy logical CPUs out of 192. These data neither
isolate a single code change nor establish a consistent total
speedup.

See the [plan](R614_plan.tsv), [measurements](R615_records.tsv),
[time in the two added stages](R978_blocks.tsv) and
[independent ratio checks](R978_ratios.tsv). The median absolute
deviation (MAD) is unscaled. Memory is for the full task. No
OrthoFinder comparison uses these observations.

### Recovery and OrthoFinder in one timing window

All 16 fresh runs qualified in the [four-block design](DIRECT_WINDOW.md).
These comparisons concern one selected 4-proteome input (73,266 proteins),
the size with the highest relative Seq overhead in R179. Recovery
is on for **both** OrthoHMM2 modes. OrthoFinder 3.1.5 stopped after
clustering in Seq and ran the full pipeline in Phy. Each treatment
occupied every position once and followed each other treatment once.
The first two columns of estimates are separate medians. The next
columns describe the four ratios within blocks, dividing OrthoFinder
by OrthoHMM2. MAD is the unscaled median absolute deviation. A ratio
above 1 favours OrthoHMM2 for the resource indicated.

<!-- direct_cost -->
| Resource | Mode (OF / OH) | OrthoFinder | OrthoHMM2 | Paired ratio [range] | Ratio MAD | Ratio > 1 |
| --- | --- | --- | --- | --- | --- | --- |
| Wall (min) | Seq / Seq | 15.69 | 4.91 | 3.436 [2.917, 4.420] | 0.270 | 4 |
| Wall (min) | Phy / Phy | 27.87 | 35.86 | 0.816 [0.720, 0.954] | 0.076 | 0 |
| Wall (min) | Phy / Seq | 27.87 | 4.91 | 6.247 [5.367, 7.208] | 0.694 | 4 |
| CPU (h) | Seq / Seq | 0.79 | 0.31 | 2.553 [2.368, 2.934] | 0.118 | 4 |
| CPU (h) | Phy / Phy | 2.04 | 3.49 | 0.597 [0.580, 0.620] | 0.014 | 0 |
| CPU (h) | Phy / Seq | 2.04 | 0.31 | 6.560 [6.276, 7.387] | 0.175 | 4 |
| Peak task (GiB) | Seq / Seq | 2.00 | 1.54 | 1.318 [1.265, 1.370] | 0.038 | 4 |
| Peak task (GiB) | Phy / Phy | 6.44 | 3.20 | 2.070 [1.708, 2.149] | 0.044 | 4 |
| Peak task (GiB) | Phy / Seq | 6.44 | 1.54 | 4.122 [3.808, 4.390] | 0.150 | 4 |
<!-- /direct_cost -->

OrthoHMM2-Seq took less time in all four Seq comparisons, and less
than one fifth of full OrthoFinder time in all four blocks. That
last comparison spans different inference tasks. For equivalent
phylogenetic workflows OrthoHMM2 took more time and CPU in every
block, but used roughly half the peak task memory. Neither a general
speed advantage nor equality of the Phy pipelines follows.

[Whole commands](R1009_records.tsv) include startup through inference.
[Stage records](R1009_stages.tsv) are durations for OrthoHMM2, but
cumulative, whole-second milestones for OrthoFinder. Mean competing
activity ranged from 183.1 to 188.8 of 192 logical CPUs. Local
backup work overlapped A3, B4, D2 and D3. File inventories also ran
during the panel. A comparison on a shared host cannot separate
their contribution from other contention or scheduling. No timing
was excluded, rescaled or pooled across studies.
[Run statistics](R1011_resources.tsv) and [ratios](R1011_ratios.tsv)
also report anonymous memory and sampled RSS, which are not the
task peak. The four blocks are technical repeats, not a sample
of biological datasets.

### Why did the species-tree files differ?

The [product check](R1011_outputs.tsv) found no difference across
the four runs per mode or the earlier references in the measured
OrthoHMM2 products. These include candidate, alignment, gene-tree,
pair and reconciliation fingerprints for Phy. For OrthoFinder-Phy,
the same 88,890 distinct pairs, partition and rooted topology
occurred in every block. The raw species tree alone had three
different hashes among the four blocks. None matched the earlier
tree file from job 101906.

A [post hoc check](R1047_families.tsv) sorted each family FASTA
by identifier. The contents of 24,052 OrthoFinder input family
files agreed. Of 12,236 family alignments, 7, 6 and 9 differed
from A in B, C and D, respectively. Removing gaps restored
agreement in every family. The [species alignment](R1047_species.tsv)
had 1,047,329 to 1,047,334 columns. Its site-pattern counts
differed, ruling out a change in column order alone.
B and D had identical species alignments and trees despite
differences among the wider sets of family alignments.
The largest range in any of the six corresponding [branch
lengths](R1047_branches.tsv) was 0.00019. These are differences
in intermediate and output values, not merely serialization.
The comparisons locate variation but do not identify a stochastic
step, establish a cause or exclude additional differences on other data.

## Limits and alternatives

[R645](R645_counts.tsv) covers 11,940 method-arm entries in 147
screens. There were 8,554 Phy and 1,969 Seq five-endpoint entries,
plus 1,417 conditional QfO projections. These include duplicates,
development-exposed cases, ablations and non-deployable diagnostics.
They are not independent tests. There were 6,765 distinct Phy
and 1,694 distinct Seq complete precision-recall vectors.
The [empirical envelopes](R645_envelopes.tsv) and
[filtered limits](R646_limits.tsv) preserve the trade-offs.

- Broadening primary search increased sensitivity but the Seq
  precision decline was 1.52-1.58 pp on exposed simulations.
  The Phy comparison had 31 joint successes, not 35 (R677).
  Adding earlier profile links could also lower OrthoBench
  precision sharply (R599a/b).
- Changing aligners, rerooting all trees, relaxing copy filters,
  changing graph grouping, profile-based rescue, signed splits,
  inferred-tree consensus and parsimony were tested, not assumed
  equivalent. See [negative results](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/REJECTED_EXPERIMENTS.md)
  and the [experiment registry](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/EXPERIMENTS.tsv).
- R338 reached 82.92% Phy after point checks against the canonical,
  historical and selected panels, but lost precision on both
  20-taxon transfer strata with few completed pairs (R355).
  The best unrestricted Phy mean, 84.69% in R642, cost 4.24 pp
  TreeFam-A precision and lost precision on two other endpoints.
  Even without the precision constraint the best observed Phy
  mean rank was 4.1. No result justified changing the guards.

The [joint analysis](PRECISION_PRICE.md) uses all 136 screens with
all five measurements, not the 11 with conditional projections. Keep
F1 at least as high as **both original controls on every endpoint**.
First impose the same requirement on precision, then remove only
that requirement. These are best *observed development* values,
not a statement about attainable performance. Recall and F1 maxima
may use different methods.

| Mode | Objective | Strict (%) | No precision restriction (%) | Largest P loss at unrestricted maximum (pp) | Limiting endpoint |
| --- | --- | --- | --- | --- | --- |
| Seq | Mean recall | 77.02 | 78.13 | 1.68 | OrthoBench |
| Seq | Mean F1 | 77.14 | 77.14 | 0 | None |
| Phy | Mean recall | 75.14 | 77.58 | 4.22 | TreeFam-A |
| Phy | Mean F1 | 82.98 | 84.69 | 4.22 | TreeFam-A |

Initial point checks accept 1,567 distinct Phy and 866 Seq profiles.
The 4.22 pp loss refers to the better **initial** precision, not
R138 (4.24 pp). The 84.69% leader also lost F1 against R138 on
one endpoint. Excluding its entire screen (R642) left a maximum
of 83.99%; dropping other single screens did not remove this
leader. These omissions are not independent resamples. Conversely,
matching both controls in precision but dropping the F1 rule did
not improve the strict maxima here. Dropping *both* checks raised
the best Phy recall only to 77.60%, with a worst precision shortfall
of 23.86 pp. Neither this comparison nor the stricter one including
R138 changes any decision. [R907](R907_frontiers.tsv) preserves
all objective coordinates, [individual records](R907_leaders.tsv)
including ties, and [omissions](R907_omissions.tsv).
[R908](R908_checks.tsv) independently verified the bounds using the
source scores, including differences too small for these tables.

Dropping one benchmark could conceal losses. Among distinct Phy
precision-recall profiles, 2,239 matched or exceeded both controls
in precision and F1 on the four endpoints other than TreeFam-A.
Restoring TreeFam-A ruled out 672, all on precision despite higher
F1. In 40 of the 1,736 different four-endpoint profiles, settings
identical on those four endpoints had *different* pass decisions
once TreeFam-A was included. For Seq, omitting OrthoBench was more
consequential: 714 of 1,580 profiles failed when it was restored.
These are retrospective point comparisons, not validation rates.
The methods were developed with access to all five endpoints.
See [R806](R806_omissions.tsv) and [R807](R807_collisions.tsv).

The following **optimistic calculation is not a method**. Keep
every scored call of recovery Phy and add every eligible missed
positive within the connected union of its expanded candidate
families and final memberships. Assume zero new errors, even
when the resulting calls would be incompatible with each other.

<!-- limitations -->
| Endpoint | Control FN | Rescued | New FN | Remaining FN | Reachable FN | Optimistic F1 (%) |
| --- | --- | --- | --- | --- | --- | --- |
| OrthoBench | 17,082 | 240 | 0 | 16,842 | 1,480 | 76.18 |
| VGNC | 4,259 | 2,449 | 7 | 1,817 | 477 | 97.09 |
| SwissTrees | 1,054 | 76 | 9 | 987 | 119 | 87.22 |
| TreeFam-A | 23,800 | 1,696 | 82 | 22,186 | 3,256 | 71.28 |
| Three Kingdoms | 1,667 | 676 | 0 | 991 | 41 | 93.09 |
<!-- /limitations -->

This gives at most 84.97% mean F1 for add-only changes confined
to this scope. Even deleting all existing errors gives only 86.53%.
It is not an upper bound on changing the candidate families.
With prior errors retained, reaching the individual goals still
requires at least 2,054 TreeFam-A and 250 Three Kingdoms positives
outside the union. [R679](R679_envelope.tsv) preserves the original
weighting and smoothing. The next scientific question is how to
bring disconnected homologs into a common candidate without
combining paralogous copies. Testing a new answer requires a new
protocol and untouched independent data, not selecting another
rule on these transfer results.

## CPU count, file order and identifiers

All 1,600 installed CLI runs completed. The experiment crossed 80
already evaluated cases, two modes, recovery off or on and five
conditions. It used the isolated R724 installation, not a new sample
of histories. The 320 unchanged four-CPU runs reproduced the
archived groups, pair sets and counts. Changing to one CPU produced
identical scientific files in all 320 comparisons. Neither statement
establishes invariance to different input representations.

The [R780 protocol](REPRESENTATION_PROTOCOL.md) changed one thing
at a time. Order was reversed within each FASTA, or gene identifiers
or file stems were replaced. Each comparison below counts how many
**pair sets** differed from the original four-CPU run of the same
mode and recovery setting after identifiers were restored. Same F1
counts the changed recovery sets that nevertheless preserved the F1
score. The last three columns are **recovery minus control** in
percentage points within each representation, not changes caused by
renaming. They average conditions within each seed, then seeds.
The 70- and ten-case studies remain separate.

<!-- representation -->
| Cases | Mode | Change | Control sets | Recovery sets | Same F1 | dP | dR | dF1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 70 | Seq | One CPU | 0 | 0 | 0 | +0.213 | +3.128 | +2.510 |
| 70 | Seq | Reverse | 0 | 2 | 0 | +0.213 | +3.128 | +2.511 |
| 70 | Seq | Rename genes | 1 | 19 | 2 | +0.211 | +3.171 | +2.533 |
| 70 | Seq | Rename files | 0 | 0 | 0 | +0.213 | +3.128 | +2.510 |
| 70 | Phy | One CPU | 0 | 0 | 0 | +0.011 | +2.481 | +1.888 |
| 70 | Phy | Reverse | 0 | 2 | 0 | +0.011 | +2.482 | +1.889 |
| 70 | Phy | Rename genes | 16 | 27 | 3 | -0.010 | +2.563 | +1.937 |
| 70 | Phy | Rename files | 2 | 2 | 0 | +0.010 | +2.481 | +1.888 |
| 10 | Seq | One CPU | 0 | 0 | 0 | +3.659 | -0.354 | +2.055 |
| 10 | Seq | Reverse | 0 | 0 | 0 | +3.659 | -0.354 | +2.055 |
| 10 | Seq | Rename genes | 0 | 1 | 0 | +3.658 | -0.356 | +2.054 |
| 10 | Seq | Rename files | 0 | 0 | 0 | +3.659 | -0.354 | +2.055 |
| 10 | Phy | One CPU | 0 | 0 | 0 | +0.012 | +0.076 | +0.044 |
| 10 | Phy | Reverse | 0 | 0 | 0 | +0.012 | +0.076 | +0.044 |
| 10 | Phy | Rename genes | 5 | 3 | 0 | +0.012 | +0.100 | +0.056 |
| 10 | Phy | Rename files | 1 | 1 | 0 | +0.012 | +0.076 | +0.044 |
<!-- /representation -->

The primary directed hit identities and scores did not change.
Of the 27 changed Phy recovery pair sets in the main gene-renaming
test, three first differed at unrooted topology, nine at rooted
topology and 15 at final partition, using the fixed inspection order
of [R888](R888_first.tsv). This is not a causal decomposition. In
that test mean Phy precision changed by -0.010 pp [-0.084, +0.038]
with recovery, versus +0.011 pp [-0.027, +0.040] on the original
names. The mean F1 gains were +1.937 pp and +1.888 pp respectively.
No conclusion about general precision preservation follows from
the sign on one naming convention.

[R782](R782_attempts.tsv) records attempts. [R783](R783_contrasts.tsv)
contains 1,280 representation and 800 between-arm comparisons.
[R784](R784_effects.tsv) uses 20,000 paired seed resamples per
panel, and [paired interactions](R784_contrasts.tsv) compare changes
in the recovery effect under identical resampled histories.
These are sensitivity tests, not extra biological replicates.

### Which ties account for the identifier effect?

Change only the choice of representatives (R) tied at the third
distance from the median length, the name-dependent tree-root (T)
choice at equal duplication and loss cost, or both. Within an
otherwise unchanged run use the other convention for these choices
only. Compare the resulting calls, after mapping identifiers back,
to the other convention's original calls. The counts below agree
in both directions. They are shown once, not pooled as replicates.

<!-- tie_choices -->
| Cases | Mode | Arm | Switch | Sets different | Sets restored | Pairs different | Resolved | Introduced | Remaining |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 70 | Seq | recovery | R | 19 | 19 | 444 | 444 | 0 | 0 |
| 70 | Phy | control | T | 16 | 14 | 199 | 194 | 0 | 5 |
| 70 | Phy | recovery | R | 27 | 16 | 666 | 533 | 0 | 133 |
| 70 | Phy | recovery | T | 27 | 8 | 666 | 128 | 0 | 538 |
| 70 | Phy | recovery | RT | 27 | 25 | 666 | 661 | 0 | 5 |
| 10 | Seq | recovery | R | 1 | 1 | 33 | 33 | 0 | 0 |
| 10 | Phy | control | T | 5 | 5 | 874 | 874 | 0 | 0 |
| 10 | Phy | recovery | R | 3 | 0 | 833 | 15 | 0 | 818 |
| 10 | Phy | recovery | T | 3 | 2 | 833 | 818 | 0 | 15 |
| 10 | Phy | recovery | RT | 3 | 3 | 833 | 833 | 0 | 0 |
<!-- /tie_choices -->

All 480 unchanged comparisons matched their original calls.
On the 70-case panel, switching the two choices together removed
661 of 666 Phy discrepancies with recovery, but five differences
in two cases remained. The same two cases had residual discrepancies
in the Phy control. There is no reason from this experiment to
prefer either convention. A resolved difference need not be a
correct call. These are counts of distinct decisions within
cases, not counts of independent genes or of changed F1 values.
The Seq control had no such representative or root choice and was
not part of this intervention. See [design](TIE_EXPOSURE.md),
[full comparisons](R898_details.tsv) and [effects](R898_effects.tsv).

In both arms the unrooted trees differed in three histories even
though the aligned sequences agreed after restoring identifiers
and disregarding row order. In a [factorial check](TREE_ORDER.md)
of the affected families, all 16 crossed cases followed the order
of sequences supplied to FastTree, not the anonymous tokens assigned
to them. These are four families evaluated twice per arm, not 16
independent examples. Changing row order in addition to the earlier
switches removed all five residual pair differences in each arm,
in both directions, with no new differences. The twelve targeted
runs repeated only those three histories. This explains the observed
discrepancies, not whether either order is preferable. See
[R972](R972_scope.tsv) and [case results](R972_residuals.tsv).

In the biological benchmarks, [including all representatives tied
at the cutoff](MEDIAN_BOUNDARY.md) raised the number of secondary
requests by 10.6% on QfO. It added 12,098 and removed 4,294 Phy
calls on that input. None of the five Phy scores changed. Seq lost
five and added two TreeFam-A positives. Using **every** member of
the eligible groups instead improved mean F1 by 0.292 pp for Seq
and 0.139 pp for Phy. It lowered precision on VGNC for Seq and on
OrthoBench for Phy, with 2.49 times as many QfO requests. Thus
neither the inclusive rule nor the broader diagnostic justified
a change. See [R966](R966_coverage.tsv), [R967](R967_panel.tsv)
and [workload](R967_work.tsv).

### Does one integer score point matter?

In [R900](SCORE_STRESS.md), the two modes, three input sets and
nine combinations of score changes gave 54 products. All six
unmodified cells reproduced the locked outputs. Keeping proposals
fixed, changing the admissions test by the equivalent of one raw
score point in either direction removed 4,037 or admitted 4,120
QfO hits. Neither change on its own altered the measured rates.
With those decisions fixed, adding one point to the novel secondary
scores *before ranking* lost 14 true Seq TreeFam-A pairs, no scored
false positives, and 0.0251 pp of F1. The same loss occurred at
all three admission levels. No other endpoint score changed in
either mode.

This does **not** mean that assignments were stable. In QfO, across
the eight perturbations the largest symmetric differences from
the original were 8,378 cross-species Seq pairs (+1 at both steps)
and 5,459 native Phy pairs (-1 at both). Even changing ranking alone
by -1 added 521 Phy pairs and removed 1,943. [Pair counts](R901_counts.tsv) and [score effects](R901_effects.tsv)
refer to different populations. This stress test is neither a model
of observed execution failures nor a worst-case bound or a proposed
approximation.

## Repeating inference with a later build

The selected recovery build (`967f2b39`) and a later build
(`f9409c9d`) produced identical scientific files in all eight
completed comparisons: 266,009 files, including 52,999 gene trees.
The checks covered search results, graphs and groups. For Phy,
they also covered alignments, gene trees, the species tree,
reconciliation, pair calls and the evidence for recovery.
Each later run used 32 physical cores and 128 GiB. The first
runs used the CPU counts shown. This comparison changes build
and sometimes CPU count together. It is neither a scaling
experiment nor a test of each change in isolation.

<!-- deployed -->
| Input | Proteins | Prior Seq CPUs | Prior Phy CPUs | Seq files | Phy files | Gene trees |
| --- | --- | --- | --- | --- | --- | --- |
| OrthoBench | 251,378 | 8 | 8 | 8 | 43,824 | 8,681 |
| QfO | 984,137 | 12 | 32 | 8 | 121,544 | 24,295 |
| Three Kingdoms | 443,217 | 8 | 8 | 8 | 92,365 | 18,458 |
| YGOB | 83,404 | 8 | 8 | 8 | 8,244 | 1,565 |
<!-- /deployed -->

See the [plan](R540_plan.tsv), [accepted runs](R542_records.tsv),
[stage times](R542_stages.tsv) and [comparison](R977_products.tsv).
Each fresh run used new input copies and empty output directories.
The table excludes two QfO Seq runs that stopped before producing
final groups. Two earlier jobs did not reach inference: the startup
check detected an extra process (109030) and the exclusive run lock
prevented concurrent execution (109033).

## Limits of reproducibility on the largest input

Keep four experiments separate. None changes the selected predictions
or the number of timing replicates.

1. **Fresh deployment runs.** On QfO, the first Seq attempt with
   `f9409c9d` stopped on signal 11 (job 109282). The second
   (110010) rejected contradictory scores for a repeated directed
   hit. The search, weighted graph and pre-recovery memberships
   survived both attempts ([R708](R708_checks.tsv), [R767](R767_checks.tsv)).
   These checkpoints are not completed predictions. A third run
   (110603) matched all eight scientific files from R144. The
   fresh Phy run (109283) matched all 121,544 scientific files
   from R139, including 6,852,974 ortholog pairs. The separate
   verification (109284) checked both sets of products.
2. **Replaying downstream work with the stock installation.**
   Both modes matched on four inputs ([R744](R744_inventory.tsv)):
   OrthoBench with four or 12 proteomes, Three Kingdoms and YGOB.
   The primary searches and identical raw gene trees were reused.
   No paired QfO replay qualified. Of the first two attempts,
   one stopped during Phy, the other had one fewer significant
   hit and one fewer link in Seq despite matching final Seq files
   ([exclusions](R744_exclusions.tsv)). In the observed attempt
   (110817), four of 17,173,639 Seq nominations differed from
   R809, all below significance. All 17,173,639 Phy nominations
   agreed but 99 integer scores differed, including six significant
   hits. Hit identities were unchanged. One of 99,044 overlaps
   with the primary search contradicted its score and the program
   stopped. The [replay](R889b_counts.tsv) of the 99 discrepancies
   matched R809 in every case. The [checkpoint](R890b_boundary.tsv)
   and [partition records](R890b_layers.tsv) locate the failed
   comparison but do not identify the cause.
3. **Isolated computation.** The [paired probes](R862_pairs.tsv)
   compared the usual profile lookup with one using a dedicated
   neutral row. Both versions passed on both release-build pairs.
   In two of six other build pairs the stock tests stopped, with
   differences in six or eight comparison values ([R873](R873_events.tsv)).
   The alternative passed all eight tests. [R864](R864_inventory.tsv)
   and [R865](R865_timing.tsv) also checked the profile arrays for
   118 proteomes and 11 substitution matrices. Agreement on these
   arrays alone does not establish end-to-end repeatability. This
   alternative is not part of R138.
4. **The alternative in downstream execution.** Using this lookup
   only for secondary search in a matched pair of instrumented
   R724 processes, [R892](R892_replay.tsv) reproduced R144 and
   R139, including the 6,852,974 Phy pairs. The primary results
   and raw unrooted gene trees were reused. [R893](R893_parity.tsv)
   checked all 17,173,639 nominations per mode against R809.
   No candidate, score or E-value changed; 569,944 passed. All
   [260 profile comparisons](R893_stages.tsv) in each mode and the
   before/after sequence checks matched. The 99 scores previously
   inconsistent with R809 therefore agreed here. This pair neither
   replaces failed stock runs nor establishes that the alternative
   caused the difference or prevents future failures. See the
   [scope](LOOKUP_CHALLENGE.md).

The agreement on fixed simulations and successful benchmark replays
does not establish general stability. Preserve failed runs, check
the repeated hits and verify scientific products even when the
program exits successfully.

### Checking repeated scores

All 99,044 positive, non-self repeated hits in a consistent QfO
search agreed, including 26,000 that were not the current winners
(39 tied, 11,028 runners-up, 14,933 lower). These are not error
counts. The older guard caught the observed conflicting leader but
could miss a difference involving a runner-up. On twelve deliberately
inconsistent inputs it flagged five. Both [proposed checks](HIT_AGREEMENT.md)
flagged all twelve and retained every ranking, margin and score on
the two unmodified inputs. Neither detects discrepancies in a hit
that occurs only once.

In four warm paired comparisons of ranking alone, the
[initial check](R947_effects.tsv) added a median 1.807 s of CPU
on QfO and 0.340 s on four proteomes. The [prior-offset version](R958_effects.tsv)
added 1.460 s (range -0.003 to 2.832) and 0.244 s (0.202 to
0.293), respectively, each measured against the incomplete guard
in its own blocks. Even the latter represented 14% and 211% more
CPU in those specific steps. Neither comparison measures total
pipeline overhead or the difference between the two new checks.
In [six balanced comparisons](R985_effects.tsv) on the compact
case, a stable integer sort reduced the ranking CPU time of the
prior-offset version by a median 0.091 s (26.6%). Packing a third
field for the row number saved only 0.049 s (14.4%). The latter
missed both cost requirements in the [protocol](COMPACT_ORDER.md).

The [repeat comparison](R987_effects.tsv) against the original
incomplete check gave 0.109 s additional CPU on the compact input
(range 0.105 to 0.115) with the stable sort. On QfO the sparse check
did not change. Its median extra cost was 1.305 s (-0.112 to 1.438).
These differences were 76.7% and 12.7% of the ranking step,
respectively, using the median paired ratios. The QfO excess was
less than 0.001% of the CPU time in the earlier full R144 run.
This comparison indicates scale only. All 20 ranking fingerprints
matched the earlier inputs and outputs, including the warmups,
and the check caught all twelve deliberate contradictions.
The decision to use the new checks in `508da156` favours detection
over the lower absolute cost of checking only the winners.

The new build passed [local tests](R998_suites.tsv) and
[continuous integration](https://github.com/JLSteenwyk/orthohmm/actions/runs/52218389283).
The first integration environment failed four legacy cases and
skipped four more. With MCL 14-137 and FAMSA 2.5.2 all 24 passed.
Cumulative statement coverage was 88.64% with unit and integration
tests and 92.29% after targeted tests without JIT. The CPU checks
do not establish GPU equivalence. The [two fresh runs](R962_products.tsv)
on 73,266 proteins reproduced all registered fingerprints of the
selected build, including 33,780 Seq and 34,503 Phy groups and
the Phy gene trees. This checks a separate software revision on
one small input. It is neither another timing replicate nor a
demonstration that the original QfO problem is resolved.

## Reproduction

Run the [portable audit](AUDIT.md), then consult
[REPRODUCE.md](REPRODUCE.md) for exact revisions, installation,
inputs, fresh commands and the regenerated simulation example.
The [source archive check](R1021_builds.tsv) reproduced every
installed Python file and CPU kernel for the four listed application
commits (37 files in the control and 45 in each later build).
This used the same host and dependencies, not a cross-platform test.
All [118 proteomes](R1025_inventory.tsv) could be recreated from
archived source files, including exact nested inputs. This is not
equivalent to downloading them today. The Three Kingdoms
`Xeno.fasta` (UP000186698) requires the historical file. The
[provider comparison](R1024_provider.tsv) found 36,429 proteins
in UniProt 2026_04 rather than the 36,461 used in this study.
This is a different accession and taxon from the QfO correction.
No input or result was replaced.
Run `python -B report_cards.py` here to verify these numeric tables.
An isolated reader independently rescored the 12 arms (ten entries
in the comparison plus the two controls) on the five endpoints
and the four OrthoHMM2 arms on YGOB. It read reference files
directly, not labels inferred from earlier assessment outputs.
[R828](R828_labels.tsv) checked 23,934 VGNC positive pairs and
90,085 signed tree relationships against archived official labels.
[R827](R827_scores.tsv) and [R829](R829_check.tsv) agree with the
prior counts in all 64 rows, including 4,116 family-level count
and weight records for OrthoBench, SwissTrees and Three Kingdoms.
The largest rate difference from the earlier raw readback was
2.23e-16 or less, and from the historical external comparator
table less than 4.31e-12. These are scoring checks on unchanged
predictions, not an independent replication of model fitting.

R725 regenerated all 80 cases with a clean installation. A separate
installation of the application with the stock Leiden extension
matched the eight frozen outputs in [R726](R726_replay.tsv).
These checks do not establish portability to every platform.

[R745](R745_tests.tsv) links the test inventories to the 42 Python
source files at each freeze. For release01, 2,649 unit tests and
24 integration tests passed, with two skips and 6,703 of 7,553
statements covered (88.75%). Running 147 targeted tests with JIT
disabled brought the combined total to 6,968 (92.25%), including
557 of 572 in the five recovery modules. JIT-compiled code is
not fully visible to Python line tracing. These are cumulative
line counts, not branch or native instruction coverage.

At research revision dbd2b19b, the [research suite](R979_results.tsv)
passed 1,855 tests with no skips against the installed R138 build.
Two Numba warnings concerned caching functions with dynamic globals.
These are not application tests or an addition to line coverage.
The extended [research tests](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/R1017_results.tsv)
passed 2,176 tests in 653 modules without skips or failures. The
two caching warnings recurred. All 1,603 Python files in the
campaign and the installed R138 build were checked before and
afterward. Separately, 21 tests of the figure and document
tools passed. A [fresh export](R1031_products.tsv) reproduced
118 of 118 hashes, including 18 graphics in multiple formats,
the workbook and supplementary PDF. This last test reused the
Iris reports only after confirming the new graphics had the same
hashes as the inspected ones.

The [log](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/RESEARCH_LOG.md) gives command histories, decisions,
failure reasons and resource scopes. The [configuration](BEST_CONFIG.json)
and [branch-specific ledger](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/EXPERIMENTS.tsv) bind the results to
the application and research revisions. Raw datasets, scientific
products, logs and binaries are not committed to the application.

### Scope of the historical checks

The last snapshot **before** the two history checks was research
[`7eedf002`](https://github.com/JLSteenwyk/orthohmm/tree/7eedf0029d285232b116c5ab0c8a4af0094ef8f5/benchmark_tools/recall_campaign)
and application [`508da156`](https://github.com/JLSteenwyk/orthohmm/tree/508da156359b215bc2b35bc63097ddb2dacd809b).
These are not the revisions compared for accuracy. The 1,216
experiment identifiers include plans, checks, failures and
infrastructure. The 1,285 ledger associations in R981 count
some experiments more than once when they name several files.
The history contains 1,850 versions of 1,610 scripts or compiled
source files and 2,827 table or JSON asset histories at this
snapshot.

Of 410 later receipts through job 112193, 321 directly identified
a committed version of the same driver named in the command.
Another 19 contained that evidence in a nested record. All 410
log fingerprints agreed with the execution history. For 65 the
reader could not match a digest of the named driver, and five had
no recognized invocation under this test. Four of the latter were
the R715 and R725 simulation checks with a command outside the
campaign directory. R962 used two monitored CLI runs instead of
a GNU time wrapper. These are limits on attribution, not five
missing runs. Neither ancestry nor a matching import proves
which driver ran. The test does not establish complete dependency
histories. [Source attribution](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/R982_drivers.tsv)
does not use the two inventory jobs as evidence for themselves.

The [allocation counts](https://github.com/JLSteenwyk/orthohmm/blob/research/recall-20261225/benchmark_tools/recall_campaign/R918_dispositions.tsv)
include both inventory jobs, through 112204. R917 added 565
allocations to the 1,863 in R655 and updated the attribution of
four without recounting them. Of 2,428 distinct allocations,
2,242 completed, 159 failed, 26 were cancelled and one timed out.
2,410 started and 2,407 have archived logs. The jobs include
simulations, engineering checks, retries and work that never
started. These are not rates of failure in production or counts
of eligible timing replicates. Local arithmetic and publication
checks are recorded separately.
