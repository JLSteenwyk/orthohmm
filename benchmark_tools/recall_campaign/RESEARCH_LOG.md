# Recall campaign, 25 December 2026 (UTC)

## R000. Design locked before trials

The objective is in GOAL.md. Use branches research/recall-20261225 (from
44d8e6f5, resource supplement e3c01905) and perf/recall-20261225
(from e5c44d897f46a50435c0d4aadfd3f2d2aee9dfdb). Both clean at branch
creation. No development on the data-bearing archive or the two parent
branches. No manuscript edits until a frozen production change is confirmed.

**Controls.** Verify the matched December panel against Table S4 (10
configurations, 5 scores each, unweighted ranks averaged on ties). Keep
its original values for provenance. For changes compare like with like:
the fresh e5c44d89 production high_sensitivity runs with canonical result
collection, CPM 0.1, seed 4, k=4, cap 100, E < 1e-4, default refinement;
Phy adds satellite_v2, MAFFT auto, FastTree, inferred minimum-variance
rooted species tree, species-overlap rooting, positive-paralogy pair rule.
Use complete headers and input ordering from each archive. Do not mix
historical arrival and canonical outputs. Verify frozen CLI groups and
native pairs against the scorer, not just against the old table. Reuse
competitor rows only on the corresponding input and scoring convention.

**Acceptance, specified before new trials.** For each mode require
delta precision >= 0 at full scorer precision on *each* of OrthoBench,
VGNC, SwissTrees, TreeFam-A and Three Kingdoms vs its frozen control.
Check against the historical table too; flag any shortfall and do not
promote it silently. Preserve BUSCO precision 1. Require nondecreasing
F1 per endpoint and improvement in five-score mean and mean rank for a
claimed overall win. Treat >=2 percentage points recall on at least two
endpoints (including one primary) as substantive; report distance to the
more ambitious numerical targets in section 3 even if this passes.
Record all changes in raw counts, coverage and conditional GO/EC/FAS
separately. Marginal precision refers only to scoreable additions;
an empty denominator is NA. Distinguish negatives from unlabeled pairs.
Reject a primary simulation F1 drop >0.005 per condition; investigate
smaller systematic losses in P or R, and check YGOB for transfer.
Aim for <=1.10x wall and <=1.10x peak memory in matched measurements;
higher overhead requires documented justification, not automatic release.
Intervals do not override point gates. No changing cutoffs retrospectively.

**Design.** Real benchmarks and past simulations have informed development.
Use existing RefOG split and group-level/family/taxon strata as sensitivity
checks, not independent evidence. Hold back YGOB from optimization. For new
variable-length Zombi simulations reserve seeds 73261101-73261105 for
validation and 73261201-73261210 for one final confirmation after a code
freeze (old panels 20261001-10, 20261101-10, 913754001-10 excluded).
Use existing seven conditions and compare paired seed-level metrics. No
new holdout outcomes before selection; retire exposed seeds permanently.
Use paired 20,000 draws (seed 61125) of families for OB, SwissTrees and
BUSCO, pillars for YGOB, seeds within condition for simulations. Resample
the same units in both arms; reconstruct the statistic after resampling.
No naive pair bootstrap for VGNC (shared labels/FP dependencies) or
TreeFam-A (single pooled reference); use dependency analysis/descriptive
contrasts and disclose what is unidentified. Report paired differences
and descriptive 95% intervals, not independent superiority tests.

**Inputs.** ARCHIVE = sibling orthohmm. WORK = ARCHIVE/benchmarks/work.
SPEED = WORK/speed_20261221. REC = WORK/recall_20261225 (fresh, with
logs, cache, tmp, results). 1.1 TiB free at start. Budget <15 GiB for
compact graph/profile replays, <30 GiB for development screens initially;
recheck before larger inference, reserve >=200 GiB for fresh validation.
Use Slurm on bizon only, no interference with other analyses. Use 32
physical cores/128 GiB for matched end-to-end runs, new outputs and no
cached predictions, log competing load and balance order. Scratch
diagnostic costs are not production estimates. Keep raw inputs, references,
traces and jobs in place. Do not publish binaries or raw data.

## Prior evidence reviewed

- HMM_HILLCLIMB_20260829.md: generic second passes, pair-seeded profiles,
  profile-only fallback, weaker self-calibration and profile-profile repair
  failed earlier screens. Don't assume looser expansion improves accuracy.
- results/hillclimb_campaign_status_20261016.json and comparison_readback_v27
  (16941f80): cap 400 helped Three but lost OB/VGNC/SwissTrees; broader
  satellites lost VGNC and SwissTrees. Deferral of high-copy splits (<=500)
  rescued VGNC/TreeFam-A but shifted functional coverage and (combined
  medium+large) OB. Test more discriminating recovery, not that same preset.
  Ambiguous singleton deferral, shared-hit and protected union are not wins.
- speed_campaign/RUNS.md, manuscript Tables S1-S4 and Dec25 NAR PDF: speed
  checks demonstrate equivalence *within* order. The fresh frozen QfO
  pair file SHA-256 is 83ff64afcc8ee292ad6bddb7b2e25903d9dfcec7d9475f1d7651dfcf6c4893e7,
  identical to the 5,953,050 pairs audited by qcanread23-98170.json.
  The prior matched panel instead used 5,959,560 pairs. Never attribute
  the difference to search acceleration.

## R001-R003. Diagnostic record

Run Python 3.10 outside both code trees with PYTHONPATH in this order:
SPEED/head35/new, research root, benchmark_tools/recall_campaign (absolute).
Pin PYTHONHASHSEED=0, OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=
NUMBA_NUM_THREADS=1, PYTHONDONTWRITEBYTECODE=PYTHONNOUSERSITE=1,
NUMPY_MADVISE_HUGEPAGE=0, CUDA_VISIBLE_DEVICES empty. Use REC/tmp and
REC/cache for TMPDIR and NUMBA_CACHE_DIR. See logs under REC/logs, one
per job. For each d in ob, three, qfo, use the commands below, each in a
new Slurm allocation (--hint=nomultithread, one task, bizon). Names below
are directories relative to REC/results. Never replace a previous receipt.

    python replay.py $d R001-$d
    python baseline.py $d R002-$d
    python search_trace.py $d R003-$d
    python report.py

R001 (07b2e659): 106653/106655/106654, 8/8/12 physical cores, 32/32/72
GiB. Captures RBNH, singleton and profile edges, all significant profile
hits and thresholds, four successive partitions, and the refinement.
Require complete numeric-cluster index equality with Seq plus equality
of the materialized partition. Timings include tracing. OB and Three
passed; QfO pending. Nothing in this step reads reference annotations.

R002: 106660/106661/106659, 1 core, 8/8/18 GiB. All passed, including
official OB script and unrounded independent counts, independent and
native BUSCO and exact QfO Phy raw categories for every annotated pair
including VGNC eligible negative identities. The native QfO score receipt
uses the same pair-file digest as the frozen Phy run. For QfO Seq use
cross-species closure and the identical native eligibility and prior
conventions; calculated locally, not a fresh Nextflow assessment.
The 14 absent SwissTrees identities in SWISS_SEQUENCE_ALIAS_AUDIT_20260917.md
refer to earlier input material, not proof of absence on the corrected
inputs. All SwissTrees positive pairs map here, with 3 within-species;
2 VGNC and 592 TreeFam-A positives are also within-species. Retain them
in denominators. BASE_RESOURCES.tsv is one run per mode, descriptive,
not matched timing effects. For Phy group closure pairs are NOT native
ortholog predictions. Use native_pairs for the latter.

At canonical order Phy mean F1 0.7924774851, mean rank 5.4; Seq mean
0.6975056296, mean rank 8.2. The candidate family ceiling already misses
3,777/4,259 VGNC, 944/1,054 SwissTrees, 20,513/23,800 TreeFam-A,
1,626/1,667 BUSCO, and 15,602/17,082 OB final false negatives (raw,
unweighted). A candidate family is a search space, not a prediction.
For example, if its cross-species closure were used on VGNC, 18,065
eligible negatives would be predicted instead of 13. Do not broaden
pair acceptance indiscriminately. Mechanism localization follows.

R003: 106664/106665/106663, 2/2/4 cores, 10/10/18 GiB. All input genes
are encoded using the native reader. For the designated pair universe
run both directions with the intact target proteome, target frequency
filter and full background. Verify ranked 5000 prefixes against native
cap 100; diagnostic HMM scores outside the cap are counterfactual only.
Require exact membership AND scores of all retained directed hits.
OB 30,665/78,484 and Three 6,919/14,704 directed significant hits, both
matched. QfO 123,105/227,870 likewise matched. No default or manuscript change.

## Prior methods reviewed

Length sensitivity and reciprocal evidence motivate score calibration
checks ([Emms and Kelly 2015](https://doi.org/10.1186/s13059-015-0721-2)).
Differential loss makes reciprocals alone unsafe; independent taxon
evidence is a possible veto ([OMA](https://pmc.ncbi.nlm.nih.gov/articles/PMC2639434/)).
Assess tree conflicts and network agreement separately, informed by
[OrthoFinder](https://doi.org/10.1186/s13059-019-1832-y),
[version 3](https://www.nature.com/articles/s41592-026-03126-6) and
[Broccoli](https://doi.org/10.1093/molbev/msaa159). These motivate
experiments, not assumed benefits or substitutions for native HMM search.

## R004-R006. Where relationships disappear

R001 QfO passed: 90,687,327 hits, exact four-pass reconstruction of
391,680 final groups. Pre-refinement there were 306,048 groups (217,263
singletons); after refinement 302,469 singletons. R004 independently
recovered native cross-species pair identities from the postorder event
stream for **every** family, with unambiguous bypass intact. Checked
complete native equality and root-HOG count and removed-pair accounting.
R005 linked the 21 requested steps; R006 added biological strata and
verified the competing inputs by full membership and source hashes.

    python tree_layers.py $d R004-$d
    python stages.py $d R005-$d
    python strata.py $d R006-$d
    python collect_stages.py

One core each, 8-22 GiB. TRACE_inventory.tsv records allocations by job
and receipt hashes, inclusive diagnostic GNU time cost (peak individual
process RSS, not sum across workers). All 18 jobs passed. BASE_RESOURCES
records separate original production stages. No per-decision timing is
inferred from whole-stage timing. Run tiny tests with pytest on
test_campaign.py, test_scoring.py and test_stages.py.

| Reference | Present positives | Direct hit | Initial Leiden | Seq | Candidate | Final | Missed after co-clustering before refinement |
|---|---:|---:|---:|---:|---:|---:|---:|
| OrthoBench | 39,242 | 15,936 | 17,150 | 19,651 | 23,640 | 22,160 | 0 |
| VGNC | 23,934 | 22,930 | 23,138 | 19,990 | 20,157 | 19,675 | 3,155 |
| SwissTrees | 4,316 | 2,377 | 3,222 | 3,122 | 3,372 | 3,262 | 48 |
| TreeFam-A | 43,542 | 21,805 | 31,618 | 21,317 | 23,029 | 19,742 | 10,282 |
| Three Kingdoms | 7,352 | 3,660 | 5,260 | 5,176 | 5,726 | 5,685 | 107 |

Raw counts, **not** the official weighted or prior-adjusted percentages.
The last column requires disconnection by refinement, not rejoined by
candidate expansion. It is not a causal estimate. TRACE_lost.tsv is a
mutually exclusive latest-opportunity attribution, not a waterfall of
irreversible errors. 2,774 of those VGNC pairs are reciprocal best hits.
Simply undoing refinement would give 125,289 eligible VGNC false calls
from cross-species group closure, versus 16,039 Seq and 13 native Phy.

**How to read the diagnostics**

- TRACE_coverage: number of genes and scored relations incl. negatives
  where applicable. All parsed and encoded and all 563 corrected SwissTrees
  identities present. Within-species QfO positives cannot be emitted.
- TRACE_evidence: presence, eligibility, shared occurrences, minimum 4,
  frequency mask, shortlist 5000, top 100 by ungapped extension, positive
  Viterbi score (not a separate CLI gate), E < 1e-4, top and mutual best,
  thresholded RBNH edge and connected component. In each block before/lost/
  gained compare to previous row, except independent "other" probes
  vs all positives. "would_pass" is *counterfactual* direct significance.
  Counts include evidence in either direction. An RBNH edge requires
  an endpoint threshold, not necessarily a reciprocal pair. Non-prediction
  stages have no official precision; explicit negative support is shown
  for the two tree references only. Connectivity includes unannotated genes.
- TRACE_flow: initial grouping; singleton-assisted grouping; re-clustering
  with profile edges on RBNH (not on the previous singleton edges); last
  singleton pass; refined Seq; broader candidate families; events; root-HOG
  filter; final satellite constraints. Candidate/earlier closure is a
  diagnostic, not a native prediction. For OB/Three tree event labels do not
  define OG membership: root splitting first changes those group scores.
  All counts before weighting or priors; OB marginal precision uses its
  weights, all others use raw eligible additions without priors. The
  alternative earlier grouping may disappear and reappear. Pair IDs,
  LCA type, high/medium duplication support and per-stage indicators are
  retained in R005-*/<endpoint>.npz. Bypass=5, high/medium duplication=4/3,
  uncertain=2, speciation=1, no cross-species LCA=0. MSA, tree estimation,
  marker selection and rooting have no intermediate calls: attribution to
  these requires counterfactual replay, not labeling each loss a tree error.
- TRACE_groups, TRACE_fragmentation, TRACE_controls: group distributions,
  pieces per reference and verified OrthoFinder3 MCL and official groups
  (not later N0 HOGs; neither is its native QfO pair submission). Final
  OB split 53/70 vs 39/70; BUSCO 118/255 vs 15/255. Smaller groups alone
  are not proof of a worse assignment: OB precision is much higher.
- TRACE_strata: descriptive raw fractions within overlapping strata,
  not benchmark scores or independent samples. Species distances are
  from inferred marker tree lengths; tied cutpoints make VGNC near/far
  uninformative. Length asymmetry does not establish fragmentation;
  residue entropy is a composition proxy. SwissTrees Pfam order differences
  are annotation differences, not verified domain rearrangements. Raw Phy
  recovery 64.4% vs 80.9% with different vs matching Pfam orders; TreeFam-A
  5.2% at length ratio <0.5 vs 45.3% overall. Duplication strata concern
  mapped families; true loss and timing require simulations.

## Follow-up hypotheses (development, not release gates)

R007: start/middle/end diagonal ranking can miss shifted homologs.
Compare raw postings, length-normalized count, distinct query positions,
coherent diagonals and combined priority on three full reference traces.
R008: finish full label-free top-four combined search separately, retaining
the baseline HMM and E-value; do not assume acceptable cost. R009: test
whether unambiguous reciprocal subgroups with compatible third-species
support can replace some high-copy singleton splits without displacing
any accepted calls. Screen both individually before combining. A group
closure on extra data does not constitute fresh Phy validation.

## R007-R011. Seed and singleton tests

Site setup and standard single-thread numerical environment as above.
Run from REC with the compiled frozen application first on PYTHONPATH:

    gcc -std=c11 -O3 -march=native -Wall -Wextra -Werror -shared -fPIC -fopenmp $CAMPAIGN/rescue_rank.c -lm -o rank1.so
    python $CAMPAIGN/rank_probe.py $d R007-$d
    python $CAMPAIGN/rescue_search.py $d R008-$d
    python $CAMPAIGN/screen_islands.py $d R009-$d
    python $CAMPAIGN/tree_experiment.py $d R010-$d
    python $CAMPAIGN/check_rescue.py $d R011-$d
    python $CAMPAIGN/collect_stages.py
    python $CAMPAIGN/screen_report.py R009

R007, R009 and R011 use one core; R008 uses 12/12/24 for OB/Three/QfO,
R010 uses 5/8/14 respectively. R011 follows R008; the latter filters
before ranking while R007 ranks before filtering, so R007 is a lower
bound. R007 (TRACE_ranking) combined = (4 times coherent adjacent
position count + distinct query position count) / sqrt(target length+40),
with monotone displacement tolerance 8. Four places, >=4 postings:
+7,179 OB, +2,301 Three, +895 VGNC, +851 Swiss and +11,097 TreeFam-A
direct positives, also +823 and +6,127 explicit negatives for the two
tree references. Not estimates of final orthology. R008 OB emitted
5,533,643 hits (3,139,890 identical control hits; 2,393,753 novel;
36,534 probes independently checked); R011 confirms 7,182 additional
direct positives. At 12 cores the extra search alone costs 623 s plus
I/O and preparation, driven by 455 s ranking. A production version would
need to avoid reranking every query vs each target separately.

R009 (28 paired screens): restore only singleton genes separated from
a prior nonsingleton component. Require reciprocal best normalized HMM
hits against all targets, union in evidence order, prohibit repeated
taxa. Vary alignment score, best-vs-second margin, same-species competitor
veto, witnesses, conflict and density. Phy tests only genes still alone at
candidate stage; no other pairs removed and no marker update in this screen.
Eligible single-copy outcomes match the existing bypass rule conditional
on an unchanged backbone. These are screens, not production times or proofs
of unchanged marker selection. Job costs include scorer and I/O. Per-rule
wall and CPU are grouping only; HWM is cumulative in the process.

All Seq trials pass point gates (lower starting precision); mutual
increases five-way mean F1 from 0.69751 to 0.71894, rank 8.2 to 8.0.
Only 30copy-0-clique passes Phy: require every cross-pair, minimum
normalized score 1, gap >=0.30 and no stronger same-species paralog.
It adds 1,540/0 VGNC TP/FP, 572/24 TreeFam-A and 17/0 Three; other
two unchanged. Phy mean 0.79248 to 0.80266, rank 5.4 unchanged.
TreeFam-A precision margin only 0.00001126. R009 is not a release.
R010 hypothesis: use actual alignments and inferred gene trees for these
isolated genes rather than one gene per species. Cap at 500 initially
to bound worst-case tree work. Keep previously selected marker tree fixed.
R011 is orthogonal validation of search hits. R012 will address dispersed
fragments already supported by significant HMM edges without new search.

## R012-R018. Occupancy, overmerging and direct-evidence interventions

R011 Three confirms 3,034,892 exact hits, 2,719,273 new directed hits
and 11,053 reference probes checked. 2,178 vs 2,304 new direct positives
with 1 vs 4 additional places. Test both (R017) before optimizing cost.

R012 restricts the miss counts to cross-species eligible positives for
QfO. Of 1,667 missing BUSCO pairs, 1,480 have disjoint candidate species,
but only 240 have two unique-copy groups. OB misses: 14,254 of 17,082
already share species across candidate boundaries. VGNC: 3,302/4,257
disjoint single-copy, only 165 if the same pre-refinement group is
excluded. SwissTrees and TreeFam-A: 129/1,051 and 10,762/23,208, dropping
to 129 and 930 if same prior groups excluded. These are ceilings, not
evidence that all such joins are correct. For Phy, 12/13 VGNC FP and
4,838/5,889 OB FP involve candidates with >=6 copies in one species.

R013: for each group pair use unopposed or reciprocal best HMM hits
between different species. Rank by summed margin-weighted support over
the geometric mean group size; require disjoint species on each join.
No Phy improvement clears both point gates. Best passing Seq mean
0.69924 (rbh_margin). R014 only removes native pairs so only QfO
can change. Counterfactual removal rules based on normalized score
deficit, best-runner-up gap, reciprocal support, same-family alternatives,
and medium confidence. See REJECTED_EXPERIMENTS.md for both screens.

R015 evaluates R010 disjoint restored candidates with real trees. Sum
of per-family wall time is not a command runtime. R016 uses average
linkage on symmetric HMM similarities restricted to high-copy families
and isolated subsets. Evaluate splitting retained groups, restoring
shattered groups, and both. R017 recomputes RBNH, both singleton and
profile passes, Leiden and refinement and satellite candidates using
the additional scores (initial hit order first; earlier hits win ties).
Candidate closure here is never a Phy prediction. R018 attempts to graft
intact, disjoint families with distinct ancestral locations, retaining
their original calls and adding cross-child pairs. Diagnostic unconstrained
variant removes the location requirement but not disjointness. For Seq
the paired comparison instead reduces maximum join size 200 to 100.

Reproduction (all paths relative to CAMPAIGN except scratch data):

    python scope.py $d R012-$d
    python other_reports.py R012 scope
    python screen_bridge.py $d R013-$d
    python screen_report.py R013
    python screen_conflicts.py qfo R014-qfo
    python other_reports.py R014 scores --datasets qfo
    python score_shadow.py $d R015-$d
    python screen_partition.py $d R016-$d
    python screen_graph.py ob R017z-ob control
    python screen_graph.py $d R017$k-$d union$k --extra $k
    python screen_graft.py $d R018$k-$d --extra $k

1 core except R017 (4). k=1,4 for R017 and 0,1 for R018. Trials with
one updated mode hold the other mode at the frozen control for rank.
Timing of replay excludes inference stages not recomputed. Input hash,
job and resource receipts remain in REC. No candidate selected yet.

## R015-R028: 2026-12-25 22:58 UTC, experimental stage

CI for 4a745513 passed. Source for R012-R018 in 9b147ded;
R017 needs the follow-up import fix here. Pending R008 QfO;
the extra=1 tables are partial. Tables are identified by experiment
and optional last digit for number of secondary hits. Job receipts
record resources, jobid and hashes, not whole-pipeline performance.

R015 measured actual FAMSA + FastTree root and pair responses, with
the frozen species tree. All family restoration adds 1890/55 TP/FP
VGNC, 3426/457 TreeFam-A, 0/0 SwissTrees, 0/2 OB, 55/0 Three.
Average Phy F1 0.8154271 but precision fails. R027-28 assess fast
MAFFT instead without changing the tree model (QfO only initially).
R016,19,22 ask how to focus Seq duplication cuts. At least 45 recurring
taxon-pair anchors with 15% gaps and >=60% coverage in the weaker
child (45_certain_contained) adds 0.00865 mean F1 but loses 3.84 pp
SwissTrees recall. Anchors are not statistically independent. Such a
threshold has a taxon-count floor. Seek evidence for generalization.
R017 control 106822 and Three rank1 106823 failed: spawned worker
imported the legacy package via a research helper. Pin new build before
imports and postpone reference loading. Retry 106864 reproduces OB
Seq + candidate exactly. Retry Three 106865. Successful other arms
106824-6. R0180 Phy no rules pass. R0200 3/60 pass. Best either_many
improves mean F1 by 0.00528. R0210 1/54 passes Seq. R023 tests
whether a close same-species copy shares native orthologs, conditional
on the inferred duplication. R024 maps each actual multipass profile
to a strict final majority (>=80% pure) then uses strongest external
votes to bridge disjoint memberships. 13/27 Seq, 11/27 Phy pass. Best
Seq matched_0.0 adds 66/3 OB, 8/2 VGNC, 24/0 SwissTrees, 349/9 TreeFam-A
and 255/0 Three, mean F1 0.704018. Best Phy twoway_0.0 0.793076.

R025-26 ask whether one to three representatives per non-singleton
incomplete Seq group suffice in a late search. Choose nearest to upper
median length (deterministic ID tie); only query unrepresented species.
Rank exact full-alphabet 5-mers at posting frequency <=64 by (positions
+ 4*coherent)^2/(target length+40); at least one increasing coordinate
pair with diagonal shift <=8. Only best target to original HMM pipeline.
Check overlapping scores exactly; never change existing significant hits.
OB and Three preliminary: one representative, Phy either_matched
adds 240/28 and 703/0, three adds 240/29 and 730/0. No promotion.

Commands after R016, use each d=ob,three,qfo unless indicated:

    python screen_graph.py ob R017bz-ob control
    python screen_graph.py three R017b1-three union1 --extra 1
    python screen_balanced.py $d R019-$d
    python screen_support.py $d R020$k-$d --extra $k
    python screen_support.py $d R021$k-$d --extra $k --mode seq
    python screen_paired.py $d R022-$d
    python screen_inparalogs.py R023-qfo
    python screen_profiles.py $d R024-$d
    gcc -std=c11 -O3 -march=native -Wall -Wextra -Werror -shared -fPIC -fopenmp sparse_seed.c -lm -o $REC/sp1.so
    python sparse_search.py $d R025-$d
    python screen_sparse.py $d R026-$d
    python tree_experiment.py qfo R027-qfo --aligner $CAMPAIGN/fast_align
    python score_shadow.py qfo R028-qfo --input R027

k=0 or 1, use screen_report.py for three-dataset runs; other_reports.py
for partials. 1 physical core except R017 (4), R025 QfO (4), R027 (8).
Each configuration is a screen, not a statistically independent test.

## R029-R040: 25 December, 23:20 UTC, development

R019-R028 source 6890628c. CI passed on 0d98a751. R017b1-three
recovered 862 TP, lost 140, zero FP. R025 all overlaps bit-exact on
scores; novel directed significant hits OB 64,084, Three 134,288, QfO
637,139. CPU s (search block only) 95.51/363.76/3047.25; whole jobs
in R025_jobs. R026 16/66 Seq, 7/66 Phy pass. Top 3_margin_similar Seq
mean F1 0.724348, mean rank 7.6. Phy 3_either_strong mean 0.806619,
rank worsens to 5.6. No go on either alone. 1_either_matched adds
427/20 TF, delta P -0.0000866; do not round this away. Comparisons
of modes use both corresponding experimental arms if the design is
paired, otherwise only the indicated mode changes.

R029 is about possible paralogy: for each pair, count the third taxa in
which both have different preferred hits and compare with the same-hit
count. Test support by independent reciprocal hits and margin from a
runner-up, and by high edge weight relative to direct match. R030
applies corroboration to new restored tree pairs only. Specific_0
(reciprocal, stronger cross-species match than either same-species
competitor in absolute score) gives VGNC +1679/1, TreeFam-A +1053/44
and no SwissTrees change. Specific_5 +1572/0 and +1013/41. 33 of 160
settings pass the three QfO point gates (includes redundant controls).
R031 length-coherent islands: 72 variants still sharp TF precision
constraint. R032 measures upstream resolution effects at 0.05 and 0.2.
R033 recomputes the root, tree reconciliation and satellite rule on
the original input trees, does not realign. R033check 106917 validates
a small slice. Raw alternative runs 106918-20 and 106921 stopped on
unresolved stars (no eligible min variance edge) or midpoint loss of
a leaf. On a three-leaf tree of form (a:t,(b:0,c:0):t), midpoint
returns (b:0,c:0) without a in this environment; confirmed on both
OB and Three. Defined experimental fallback to the control root for
those exact exception classes, no family exclusion, strict control
replay and audit via logs/r33c*.log, jobs 106923 (OB, 31 fallbacks),
106924 (Three, 101) and 106932 QfO. Main control matches all groups and
native pairs on OB and Three. R034 first job 106925 refused to run at
package check due to old research import path. Fixed by preloading
verified production build before simulation imports. Fresh runs 106926
and 106929 cover all 70 *development* simulations, 4 physical CPUs.
Inputs and truth checked against published development hashes.

R035 TreeFam-A isolated losses 9,832. Above size 500: 2,828
(1,982 in just one family; highly dependent). Of remaining 7,004,
3,426 recovered by FAMSA/FastTree, 3,543 discarded at duplication,
35 at root. VGNC 1,128/3,137 above 500, 119 apparent duplications below.
R036/37 quantify 501..1000 without changing lower-bound inclusion.
R038/39 score alternative guides for isolated groups only, up to 4000.
Use average linkage with maximum directed normalized HMM score, or
equal blend with cosine similarity of local HMM score vectors scaled by
the lesser of the strongest local HMM matches. Diagnostic upper bound
at species-disjoint nodes. Not classified as standalone phylogenetic
inference; assess concordance with genuine R010 tree support. R040
combines representative cross-species joins with single-copy islands;
the two sets must be disjoint. Sequence copy splits are applied only
to groups unaffected by any join. Screen costs reuse cached evidence.

    python screen_witness.py R029-qfo
    python screen_witness.py R030-qfo --source R010
    python screen_coherent.py $d R031-$d
    python screen_graph.py $d R032l-$d resl --resolution 0.05
    python screen_graph.py $d R032h-$d resh --resolution 0.2
    python reroot_guard.py $d R033c-$d
    python sim_cli.py R034b-dev --end 14
    python sim_cli.py R034c-dev --start 14
    python opportunity.py R035-qfo
    python tree_experiment.py qfo R036-qfo --minimum 501 --limit 1000
    python score_shadow.py qfo R037-qfo --input R036
    python screen_guide.py R038-qfo direct
    python screen_guide.py R039-qfo diffusion
    python screen_combine.py $d R040-$d

1 core unless stated. R032 only OB (2) and Three (3), R033 2/2/4 for
OB/Three/QfO, R034 4, R036 5. Keep full method code, job receipts and
alternative outcomes; do not tune to particular families or taxa.

R040: 48/80 Seq, 18/50 Phy pass per-endpoint frozen precision/F1.
Run python screen_report.py R040 for individual arms; python checkpoints.py
for replacing *both* arms after report.py. Full precision joint ranks matter.
R040-additive: Seq 0.74528 rank 7.2, Phy 0.81904 rank 5.4. Phy gains OB
209/28 TP/FP, VGNC 2007/0, SwissTrees 56/0, TF 1000/38 and Three 631/0.
No call removals. Important: rank improvement vs fixed second arm
(5.2) disappears jointly because Seq passes Phy in TF. SwissTrees
precision 0.95480424 above canonical 0.95464765 but below historical
0.95517675. Neither an overall release nor independent validation.
R040-with-cuts raises Seq to 0.75725 but loses 156 net true pairs in
SwissTrees, versus 134 net gained without cuts; prefer no cuts for now.
Do not conflate the disjoint joins (assuming a speciation node joining
already reconciled subtrees) with a de novo realignment. Test support
and fidelity in an end-to-end implementation.

## R041-R055. Secondary search, independent evidence and simulation replay

As of 23:54 UTC. Research parent b4b1a4dd, application native selector
cbf58d76 (trial01, compiled CPU_TARGET=native; flags as in R000), CI
trigger e9239d19 only on this development branch. The selector is internal
and does not change production CLI outputs. Added to the existing CPU
scorer, preserving the full search-space E-value and band. R048 counted
81647/174836/802108 significant hits in OB/Three/QfO, of which
64084/134288/637139 novel. All new hits and scores match R025 exactly.
Overlap scores also unchanged. R048f portable positional selector on OB
matches too. R048 costs are for the separate verification harness, not CLI
deltas. Search suites: 992 passed, one skipped. The initial workstation
coverage check failed due to 7.13.4 vs 7.16.2; isolated test dependency
directory on PYTHONPATH, not a system change: 13 passed. Research suite:
44 passed with trial01 imported before pytest (legacy collection may
import a checkout without secondary.py). CI 51858308447 succeeded;
51860993810, 51863626889 and 51866296167 to follow.

- R041: 15/264 point passes, no benefit to suppressing all but the
  largest descendant or testing clade occupancy at higher levels.
- R042/43 extend over true singletons and remaining members where taxa
  are absent. More Three recovery but none of 66 Phy variants holds OB
  precision. On Three 5_either_strong adds 713 vs 614 from R026.
- R044: midpoint:same__inside gives net VGNC +4 TP, Swiss -23 TP/-3 FP,
  TF +166 TP/-36 FP. R045 midpoint:equal swaps whole-family rooting only
  where root-group partition unchanged; net +5/0, -9/-3, +31/-26. In
  contrast to R033c, no change to membership. R046 average_ordinary_matched
  uses the less stringent link criterion if combined membership is at most
  1.5 genes per represented species; gains 44/0 VGNC, 56/0 Swiss, 418 TF
  TP, 669 Three TP. Check agreement before combining.
- R049 first 14 dev cases: mean Phy F1 +0.0162 and no new FP with that
  rule, +0.0136 and mean 1.07 extra FP with either_strong. Conditional
  midpoint alone costs 0.00007 mean F1. R034/R049 tables incomplete until
  both batches are validated. Regenerate with python dev_report.py; full
  interaction rows retained with scratch receipts. No holdout access.
- R051 starts with all calls between previously isolated genes. R009
  sequence-isolated genes assigned by satellite expansion excluded.
  Test support from independent alignments, HMM guides and within-copy
  ambiguity. See negative results.
- R052/53 require two ordered reduced-alphabet words, at most one new
  target, unchanged full HMM scoring. R054/55 apply identical R026 rules.
  At three representatives, either_strong improves Three 614 to 653 or
  629 with no FP; OB +209/20 and +209/19 vs +209/28 with the full alphabet.
  Results are development only. All times use UTC, not log-local timestamps.

Reproduction (per dataset d, plus qfo-only variants, subject to R000
environment; B=campaign, T=trial01, REC as in common.py):

    python screen_boundaries.py d R041-d
    python sparse_search.py d R042-d --extend
    python screen_sparse.py d R043-d --source R042
    python root_decisions.py R044-qfo
    python root_family.py R045-qfo
    python screen_adaptive.py d R046-d
    python tree_experiment.py qfo R047-qfo --aligner $B/fast_align --minimum 501 --limit 1000
    python score_shadow.py qfo R050-qfo --input R047
    python consensus.py R051-qfo --include-large
    # With trial01 first on PYTHONPATH:
    python check_secondary.py d R048-d
    python check_secondary.py ob R048f-ob --fallback
    python sim_replay.py R034b-dev R049-dev
    python sim_replay.py R034c-dev R049c-dev
    gcc -shared -O3 -fopenmp -fPIC -std=c11 -Wall -Wextra -Werror maskpilot.c -o $REC/mask1.so
    python maskpilot.py d R052-d 7
    python maskpilot.py d R053-d 6 --cap 32
    # With frozen implementation again:
    python screen_sparse.py d R054-d --source R052
    python screen_sparse.py d R055-d --source R053

## 26 December UTC, R056-R079

Complete R034 (70 Seq, 67 Phy). No species tree for divergent
20261109 and divergent_turnover 20261109/10; those are failures,
not zero scores. Investigate marker coverage before selection. R049
development pairing on successes: mean over conditions +.01180
Phy 3:average_ordinary_matched:original (minimum delta P -.00018);
3:either_strong +.01041 (min P delta -.00119). Equal-partition
midpoint alone has mean F1 effect -.00006, worst -.00035, mean
P effect +.00008. Seq 3:margin_similar +.0176 F1 (min -.00006).
No new holdouts accessed. R042/43 and R052-55 all complete.

R056-R059 probe alternative duplication checks, satellite votes,
mutually exclusive RBHs and inheritance separately. Marginal results
and rejections in *_scores.tsv and REJECTED_EXPERIMENTS.md. R060
combines disjoint joins of complete uncut candidates, exclusive
reassembly within shattered groups, and whole alternative rootings
conditional on exactly equal final partitions. Neither join touches
a gene in the other. New pairwise calls are only the cross-product
between disjoint taxa, retaining within-subtree decisions. Replacing
the rooted gene tree can both add and remove pairs. No-root control,
and add-only variants included. R060 achieves joint ranks 7.2/5.0
Seq/Phy; 48 Phy configurations pass frozen and historical precision
and frozen F1 gates. R068/R069 reduce alphabet for secondary seed
nomination only. R069-stable improves paired mean F1 to .744445
Seq and .825588 Phy, ranks 7.2/4.8. Net Phy TP/FP 240/20 OB,
2443/0 VGNC, 67/-3 Swiss, 1654/66 TF, 761/0 Three. Note for TF
1736/94 added, 82/28 removed: net P increases, but there are new
mistakes. R077 dual-seed .826137 Phy, same joint rank, almost
certainly more expensive. Only AGGREGATES.tsv replaces both methods
for joint rankings. Single-arm *_screen ranks are conditional.
R000 acceptance unchanged. No promotion at this point.

R070: sparse production leaders and copy features in app 70ef0c64
(trial03, unactivated). Early test job 107037 exposed mixed Numba
array types. Fixed, tests 107039; parity 107040-42 on all inputs,
including 15,603,249 leader records from 90,687,327 QfO hits.
R071-R075 failed before scores due to missing group_stats import
(jobs 107045-59, dependency 107050 canceled before start). Retained
logs, new IDs with b suffix. Corrected R071b..75b use trial03;
R072b pending QfO. R063-R067 isolate copy and rival evidence.
R061/R062 and dependents still underway. Cost rows measure only
their own step (add upstream costs), not fresh end-to-end claims.

Reproduce in R000 environment (d in ob three qfo, replace labels
with corresponding iteration, trial03 first for R070-75 only):

    python root_overlap.py d R056-d
    python satellite_vote.py d R057-d
    python screen_clades.py d R058-d
    python inparalog_lift.py d R059-d
    python joint.py d R060-d
    python maskpilot.py d R061-d 6 --cap 32 --extend
    python screen_sparse.py d R062-d --source R061
    # R063/064: sources R043/R062; R065..067: R043/R026/R062
    python screen_adaptive.py d R063-d --source R043 --amount 5
    python screen_competition.py d R065-d --source R043 --amount 5
    # use amount 3 for R066
    python joint.py d R068-d --source R054 --limited
    python joint.py d R069-d --source R055 --limited
    python check_evidence.py d R070-d
    # inputs R071b..75b per EXPERIMENTS.tsv
    python combine_seeds.py d R071b-d R025:012 R042:4
    # R076..079 sources R071b, R073b, R074b, R075b
    python joint.py d R076-d --source R071b --limited
    python dev_report.py
    python checkpoints.py

## R080-R094. Resolving copies, predictive checks, profile complementarity

All R008 and R011 checks finished. R008 top four over QfO consumed
72,338.58 CPU s in addition to primary search for 304,333,130
Viterbi evaluations and 34,332,760 significant hits (including
rediscoveries). Use screen_report.cost(REC / "results/R008-d/manifest.json")
and manifest totals for R008_jobs. R0181, R0201 and R0211 are now
complete. All five-dataset Phy policies of R0181/R0201 fail strict
gates. R061-67 and R072b complete; extending the reduced alphabet
search from three representatives to all genes fails Phy precision
even under adaptive settings; see also R086.

R080-R081: reciprocal matching through postorder species splits,
with or without supporting same-side copies, did not improve the
R069 gate. R082b compares R060/R068/R069 vs hybrid nominators.
Across 67 complete development pairs R069:either_matched has mean
F1 delta .025615, P .000050, R .036058. Largest gains divergent
and divergent_turnover. Mean precision delta -.000109 in divergent
and -.000566 in uneven sampling: investigate individual outcomes.
All seven condition-level F1 gains positive for both modes. Seq
70 paired F1 delta .032304, precision .00305. None restored marker
connectivity. R087b isolates the three failures, scores every
directed sequence pair across disconnected single-copy components
at existing calibration. Two have zero significant hits out of
637,020 comparisons. One has 26 reciprocal links, all true. Do not
invent phylogenies from disconnected data.

R083 reconstructs the full R069 group and pair predictions, rather
than just annotated pairs. Exact agreement; outputs in scratch, paired
intervals in R083_intervals (20,000 family draws), effects in R083_scores.
No claim of significant precision improvements where intervals include 0.
14,078 of 16,842 remaining OB FN now lie across groups with overlapping
taxa. Within TF, 9,039 in shattered components, 7,273 in overlapping
taxa and 3,007 in one root group. In Three, 373 of 906 lack a direct
hit but could pass scoring if retrieved. R084/85: a candidate
duplication mapped strictly below the species tree root can unify
groups with species overlap without asserting inter-group orthology.
At length ratio >=.90 and reciprocal group evidence R084 adds
153/0 OB TP/FP, 0/0 Three; QfO native pairs unchanged by construction.
The risk of unscored mergers requires independent group-level assessment.

R090: re-examine Seq duplicate components after R069. Separate
components when reciprocal best-hit cores with >=.15 separation
overlap the largest lineage across >=10 taxa and >=50% of the
smaller core taxa. Attach remnants by the strongest cross-taxon
leader with deterministic fallback to the main core. Increases Seq
to .75122. Removes 0/94 OB, 17/1851 VGNC and 28/373 Swiss TP/FP.
Eight-taxon simulations cannot activate this rule. Add an independent
larger taxon check (prospective: 16 lineages for seeds 73261301..05,
variable length and existing baseline and high-turnover conditions,
no extrapolation if the mechanism is not triggered). Reserve YGOB.
R089 reprojected older profile evidence with little effect; R091b-94
assess new profiles; R088 tests choosing among eight nominations by
ungapped extension (BLOSUM62 drop 15), not a change to the HMM score.

Operational: R082 107103 invalid integer label in diagnostic error
message, R087 107119 rejected non-frozen import before work, R091/92
107134-38 worker import failure (old research package shadowed trial
build; canceled affected jobs). Retried only as b after preserving
Python path across imports of archived scorers, logs retained. R091b
first worker run passed. R071b, R073b through R079 are at aa000107.

    python screen_vertical.py d R080-d
    python screen_vertical.py d R081-d --multi
    python candidate.py d R083-d
    python screen_ancestral.py d R084-d
    python screen_ancestral.py d R085-d --within
    python joint.py d R086-d --source R072b --limited
    python marker_ceiling.py R087b-dev
    python profile_iteration.py d R089-d
    # application trial03 first on path (70ef0c64)
    python dev_channels.py R082b-dev
    gcc -shared -O3 -fopenmp -fPIC -std=c11 -Wall -Wextra -Werror ungapped.c -o $REC/extend1.so
    python extend_search.py d R088-d
    python screen_backbone.py d R090-d
    python refit.py d R091b-d
    python refit.py d R092b-d --weight henikoff
    # R000 environment for scoring again
    python screen_refit.py d R093-d R091b
    python screen_refit.py d R094-d R092b
    python dev_report.py
    python checkpoints.py

## R095-R102. Implementation cross-checks, 26 December 01:09 UTC

R093 unweighted rebuild: best Phy mean .82646, Seq .74563, vs .82559
and .74444 before the extra pass. R092b/R094 on weighted profiles in
progress. R095 compares both nomination and handoff (11 channels). Keep
k6 as the low-cost reference; 3:margin_similar and 3:either_matched
reproduce the R069 F1 without any reference-based change. Extension:
Phy .82786176, +240/24 OB TP/FP, VGNC +2450/0 (-7 TP), Swiss +117/0
(-9 TP -3 FP), TF +1756/98 (-82 TP -28 FP), Three +820/0. R101 finds
larger mean recall gains but a marked divergent/turnover outlier (see
rejections). A rank from screen_report replaces just one arm; use
checkpoints.py for final joint rankings.

Public port (not a default change): 9be871f1 K=6 reduced word
nomination, full-residue banded scoring; ba4de689 three representatives,
copy recovery and disjoint family joins, independent repeated-copy cores
for Seq. Native replays verify OB 51,127, Three 87,945 and QfO 470,900
new directed significant hits including the normalized score for every
row. R096f also matches on OB with the portable nominator. R097 checks
1,678,732 gene IDs for exact choices, taxon masks and both sets of labels
including unreferenced families; matches stored R083 and independent
R090 reassembly. Public 308f5e64 groups proposals across proteomes
(up to 2^22 per block), recalculating E against the original target
proteome sizes. R098 at 32 cores 128 GiB confirms identical significant
hit sets from 311,272 / 1,381,016 / 17,173,639 proposals respectively.
Search seconds (not full CLI timing): 22.67 / 31.61 / 215.74 including
10.08 / 12.12 / 32.26 s indexing and 2.79 / 8.32 / 87.37 s multipair
Viterbi. R096 has eight cores, R098 32; do not divide the timings to
claim speedup. Test jobs 107160 (10 passed), 107170 (one test expected
a different edge order; explicit witness case corrected), 107171
(22 passed), 107177 (11 passed). R100 rolls the same words and skips
overfull postings in both native and portable paths. Logs in $REC/logs,
runs under $REC/results. Sample launches with trial05 (9be871f1 search),
trial06 (plus ba4de689), trial07 (308f5e64) first on PYTHONPATH:

    python seed_ablation.py d R095-d
    python check_secondary.py d R096-d --reduced
    python check_secondary.py ob R096f-ob --reduced --fallback
    python check_recovery.py d R097-d
    python check_missing.py d R098-d
    python bounded_index.py d R100-d
    # trial03
    python dev_channels.py R101-dev --extended
    python -c 'from dev_report import gather; gather("R101",("R101",))'

Run reserve_panel.py validation with the isolated zombi_env_v1 Python,
unset PYTHONPATH, no user packages, 2 cores. R099 job 107175 generated
only 20 native draws, 35 cases, confirmed identical T/G histories for
matched simulation seeds; five additional manifest placeholders are
not generated. Manifest 26873613f00ead7b72d59f237fc7e85c0c1fed59c42bfbf30895002aac8187b6;
verified receipt 86c3da7e3a93b06e4706bf46083dd15f02f14f44412fb60e592a4174c34e41ea.
R102: sim_cli.py R102pN-validation --stage validation --manifest
$REC/simulation/validation/verified.json --sha RECEIPT_SHA --start N
--end (N+7) for N=0,7,14,21,28. Frozen build only. 4 CPUs. This panel
is validation, not independent final confirmation.

## R095-108. Production integration, development replication and validation

Application branch sequence: cbf58d76 secondary seed/scorer, e9239d19
enable feature CI, 70ef0c64 sparse evidence, ba4de689 disjoint families
and recurrent copies, 9be871f1 nine-class coherent k6 nominations, 308f5e64
reuse search profiles, c7bcea3b bound postings, bb9626ab CLI integration.
Tests at integration: 2,604 unit passes and 2 optional skips, 23 integration
passes with MCL 14-137 and FAMSA 2.5.2 on PATH (107205, 107209); initial
107206 lacked FAMSA and the host 2001 MCL did not implement current flags.
Confirmed remote heads. R096/R096f verify reduced target nominations and
HMM scores with native and portable prefilters; R098 and R100b use the same
scientific output at different worker counts. R097 verifies candidate groups
for all 1,678,732 genes against R090-backbone. R105b applies the real guard
and recovery writer projection to original trees and checks the entire
R083 Phy partition and native pairs (OB 986322, Three 1434094, QfO
7384439). R105 107195-97 harness originally missed global constraints
for bypassed families. Apply all constraints as in the CLI; do not change
the reference. R106 107202-3 (trial10, files as in bb9626ab) confirms
R082b TP/FP/FN for all 27 completed predictions across both modes for
20261101 and 20261110, matching one disconnected-marker failure.

R087b -> R107b marker sensitivity: of 637020 exhaustive cross-component
attempts, two cases had no significant support. One had 54 directed
hits, produced 7 joins and 45 marker families, 4/5 true unrooted splits
(RF 2) and Phy P .98637, R .44876, F1 .61687. No evidence of adequacy
as a general replacement. R107 107207 corrected integer serialization,
107208 verified. No change to the default species-tree procedure.

R099 107175 generated 35 validation cases (manifest SHA256
86c3da7e3a93b06e4706bf46083dd15f02f14f44412fb60e592a4174c34e41ea). R102 and R108
are fresh 4-CPU simulations, not matched speed tests. Driver attested
trial10 against a pre-commit build receipt, test only. Reconstruct and
checksum calls, scores, native and input files, membership, truth and
case identities with simulation_report.py. FPR denominator all cross-
species pairs minus true pairs. Fragmented and merged count original
simulated family IDs split and predicted groups containing multiple such
IDs, respectively, not necessarily errors under duplication. Independently
summarize missing outcomes; zero F1 only for a labeled sensitivity contrast.
Bootstrap 20000 paired draws (61125) within condition. Four Phy failures
in each arm, same disconnected taxa cases. R108 mean across completed
seeds and conditions: Seq (35) +.001364 P +.031350 R +.023036 F1;
Phy (31) -.000099 P +.027082 R +.016963 F1. Gains 2997/50 Seq, no losses;
2200/37 Phy, losses 21/19 TP/FP. Positive F1 gains all seven condition
means. Divergent turnover 73261101 -1.011 pp Phy precision: 31 new errors
within one duplicated family via disjoint joins. No use of reference IDs
for inference. Validation R108 now development-exposed; reserve 73261401-05
for one recheck before final. Do not access 73261201-10, 73261301-05 or
YGOB before freezing. R109 generation scheduled on 107217; no inference.

    # Trial package first, archived Leiden, research libraries, campaign.
    python check_secondary.py d R096-d --reduced
    python check_recovery.py d R097-d
    python check_missing.py d R098-d
    python bounded_index.py d R100-d
    python check_missing.py d R100b-d
    python dev_channels.py R101-dev --extended
    python specificity.py dev R103-dev
    python specificity.py d R104-d
    python check_roots.py d R105b-d
    python placement.py R107b-dev
    # From R000 scoring environment; use reserve_panel.py with Zombi interpreter.
    python reserve_panel.py validation
    python build_receipt.py trial10 trial10.json
    # sim_cli.py for each block i=0,7,...,28; omit --build and --freeze for R102.
    python sim_cli.py R108p0-validation --stage validation --manifest $REC/simulation/validation/verified.json --sha $SHA --start 0 --end 7 --build $REC/trial10 --freeze $REC/trial10.json
    python simulation_report.py dev R106 trial10.json
    python simulation_report.py validation R108 trial10.json --baseline R102 --sha $SHA

R100: all three full readbacks pass, identical counts/scores. Index wall
5.46 / 5.21 / 14.75 s; whole second search 14.11 / 20.89 / 210.16 s.
Retain proposal for reduced index memory and latency. QfO CPU actually
rose from 2049 to 2075 s overall, within likely contention noise. These
single stage measurements are engineering checks not publication times.

## R109-124. Guarding against differential copy loss

R109 (107217) uses the same generator with five unexamined seeds after
retiring R108. Verified manifest SHA256
749fe9166e18164d8c9646ba271005bfe9d332d62df9e1304ede4b46f77aaa53.
R111 control runs complete, no outcome inspection. Preserve final and
additional_large sets. ~904 GiB free. CI green 51875135151, 51875156214,
51875615006. R110 tested 96 ways of using the reciprocal-component method
after reconciliation. No improvement over existing Phy. Single-mode
ranks in *_screen.tsv replace that mode only. Always recompute both ranks
for the paired set in checkpoints.py. R112 (107226) failed parsing means
as individual seeds; R112b reads the original R082b case table. The R113
full panel path never used that reader (only subsequent correction to
screen_risk.py: separate input for the dev arm). Require exact R082b and
R108 TP, FP and FN at unrestricted, complete membership identity to R097.
All comparisons against R108 and R034 are now development, not independent
testing. Deltas in R112b/117/124 scores are within-seed, averaged within
condition. 67/70 and 31/35 successful Phy outputs respectively.

A whole-parent veto when two source families contain internal copies
protects against the largest simulation error but sacrifices many correct
joins. R117/118 count decisive best hits in *newly occupied* taxa. At
least two duplicated fragments and fewer decisive (>=.15 gap) internal
hits than represented taxa (2_few_votes) rejects fragile parents. Phy
.82359 mean, all point gates; Three +648/0 vs +761/0, TF +1677/91 vs
+1736/94 before removals, OB unchanged vs R083. No validation condition
mean loses P; two prior development conditions still do. Unrestricted
remains point leader. Disjoint full reversion preserves original core
boundaries by running the core split separately on reverted groups.

R114-115 107231-32 refused NUMBA_NUM_THREADS=1 before inference; b with
OMP and NUMBA set to 5. Score aligned identities divided by the mean
ungapped length. Verify gene labels and sequences against candidate
files. For a pair and its closest same- and opposite-species alternatives
in each species compare the proposed quartet pairing to both crossed
and within-species pairings. Support for the latter is compatible with
recent duplication. Test R010/036 and R027/047 alignments using the same
R051 union. Evidence is correlated; no independent-replication claim.
Both alignments available for 2229549 of 2323519. R116 filters new pairs
only. None pass (R116_scores).

R119/R120 instead examine 10291184 within-root pairs in all 24295
reconciled families. R120 codes are BEFORE rerooting; R122 obtains
the chosen roots, checks identical trees and all pair states, and
changes 600845 event codes. R123's 80 pair policies therefore supersede
R120. 38 pass QfO gates versus R083 (other endpoints unchanged for a
pair-only decision). one_margin: exactly one shared taxon at the node,
>2.5 percentage points over alternative aligned copies and no quartet
favoring crossed paralogs. +183/0 VGNC, +2/0 SwissTrees, +310/15 TF,
+.00281 in five-endpoint mean F1. R124 extra calls for this policy
have insufficient precision on simulations. R121 quantifies shared
taxon opportunity after R083. 9494/16842 remaining OB false negatives
involve a split (including isolated genes) in different candidate groups,
13.44 weighted recall points. This is an upper bound, not evidence
that joining would be correct.

    # dev package trial10, frozen Leiden first after that
    python phy_cores.py d R110-d
    python screen_risk.py dev R112b-dev
    python screen_risk.py d R113-d
    python cross_support.py dev R117-dev
    python cross_support.py d R118-d
    python guard_events.py qfo R122-qfo
    python screen_events.py qfo R123-qfo
    python simulate_events.py R124-dev
    # R000 environment; replace NUMBA_NUM_THREADS appropriately
    python quartets.py qfo R114b-qfo famsa
    python quartets.py qfo R115b-qfo mafft
    python screen_quartets.py qfo R116-qfo
    python native_alignment.py qfo R119-qfo
    python screen_native.py qfo R120-qfo
    python nested_scope.py d R121-d
    python risk_report.py R112b  # repeat for R117 and R124

## R125-136. Shared host timing pilots and choice of guarded recovery

R125-127,129: one job per launch at 32 physical CPUs/128 GiB,
fresh input copies, empty output and compilation cache, one pinned
launcher per cgroup. Same speed_campaign/panel_run boundaries incl.
process startup. Check primary hit arrays by gene names, species,
queries, targets and unrounded scores. Checkpoints are output only.
Pilot jobs do NOT estimate the primary treatment effect. E.g. other
activity ~157-162 logical CPU equivalents: the identical initial search
was already 104.88 vs 76.91 s in R125/126. Never infer that this extra
time was caused by the secondary search.

Trial10=bb9626ab, trial11=ae9f95dc, trial12=6f9ef942, trial13=967f2b39.
R128 107251-53: executing the copy rule without JIT exposed int32 index
overflow for large gene IDs; fix both pair keys and size products; add
regression at n=70000. R128b 107254-56 uses the actual first search and
actual additional search (up to three representatives), and also forces
isolated-copy stress by assigning all the singletons to one precursor.
Require exact leaders, competitors, family and singleton links, copy and
join decisions. On 4/8/12 taxa, vector ranking 0.147/1.233/2.940 s vs
12.768/0.894/1.982 s for sparse (JIT/cache state different; no general
speed claim). Bound compact ranking by 128 taxa, 2^21 gene-taxon cells,
2^23 input hits; bound non-JIT unions by 4096 edges and 2^17 source
labels, copy work by n_edges times squared taxa <=2^20. R130 107260-62
checks same groups as R097. Local focused test runs 107258 and 107271
passed 42/42 and 45/45 respectively. CI 51876375430 and 51877639040
all eight checks passed. 69 research tests passed on trial12 and trial13.

R131/132 vet each proposed link, not the component. Test reciprocal,
copy, number of different winners, and evidence proportional to size.
In dev and exposed validation simulations (Phy) 2_multitaxon (>=2
multi-copy sources and directed proposals >=sum of their richnesses)
recovers net 6517/24, 2143/0 TP/FP vs unrestricted 6823/28, 2179/18.
R133/134 precompute directed hits across source families where winner
score is positive and runner-up <=85% of winner. Recheck the evidence
on the entire proposed parent, counting only within-parent support.
For >=2 internally duplicated intact families, require either as many
votes as taxa or votes originating from >=half the taxa (few_and_unseen).
Not necessarily distinct homologs or independent observations. Keep Seq
unchanged as its original within-species veto, copy-density and core
rules are different. No algorithm has access to reference outcomes.
R133 Phy net 6537/24 and 2135/-4 TP/FP, 63 more true than 2_few_votes
on dev, same on exposed validation. R134 keeps 676 vs 648 new Three
true pairs; compared with R090-backbone sacrifices 85 Three TP, 40
TreeFam-A TP (3 fewer FP), 1 VGNC TP. No change in OB or Swiss scores.
R135 require exact R134 scores on all five endpoints as well as recovery
identities across all 1678732 genes (3 datasets, each mode). Phy verifies
vote guard against R083 whole-parent reversion. Check native pair sets
again against actual historical trees in R136. R135_intervals are
conditional paired resampling on exposed endpoints, not confirmation.
R131/133 score rows are mean differences within condition; sum counts
by multiplying by completed seeds, not by number attempted.

Reproduction (d = ob, three, qfo unless specified; all runs use fresh
REC/production or REC/results directories and Slurm as above):

    # R000 launcher environment, 32 physical / 128 GiB, exec, one at a time
    python fresh_cli.py ob4 seq R125-ob4-seq --pilot --receipt trial10.json
    python fresh_cli.py ob4 seq R126-ob4-seq --pilot
    python fresh_cli.py ob4 phy R127-ob4-phy --pilot --receipt trial10.json
    python fresh_cli.py ob4 seq R129-ob4-seq --pilot --receipt trial12.json
    python timed_results.py pilots --pilot R125-ob4-seq R126-ob4-seq R127-ob4-phy R129-ob4-seq
    # prepend trial11, then trial12, then trial13 to R000 PYTHONPATH
    python small_check.py 04 R128b-04  # also 08/12, trial11 (old API)
    python check_recovery.py d R130-d   # trial12
    python supported_join.py dev R131-dev
    python supported_join.py d R132-d
    python copied_taxa.py dev R133-dev
    python copied_taxa.py d R134-d
    python risk_report.py R131  # repeat R133; screen_report.summarize R132,R134
    python checkpoints.py
    python verify_supported.py d R135-d  # trial13
    python check_roots.py d R136-d --expected R135
    python other_reports.py R135 scores intervals remaining
    python sim_cli.py R137p0-recheck --stage recheck --manifest $REC/simulation/recheck/verified.json --sha 749fe9166e18164d8c9646ba271005bfe9d332d62df9e1304ede4b46f77aaa53 --start 0 --end 7 --build $REC/trial13 --freeze $REC/recheck13.json
    # repeat R137 with [7,14),[14,21),[21,28),[28,35)

## R137 recheck locked at 02:15 UTC, 26 December

Before scoring or fitting to any R109 outcome, choose R134-supported
(Seq unrestricted = R090-backbone, Phy few_and_unseen). App 967f2b39
remote, recheck13.json SHA256 86ef162932d9c00e136d21e39b1608f135e0c6f4ef717e0c5351fd63182d9c4b,
R135 complete. Prioritize the smaller duplicate-family exposure vs
R090-backbone over its +0.00148 mean F1. No alternative fits or selection
against R109. Check the predeclared R000 rules and inspect transfer. All
R108 outcomes are development only. The final set is still unobserved.

## R136-137 audited, 02:21 UTC

R136 verified 981463, 1371003 and 6852974 native pairs (OB, Three,
QfO). Same tree input digests and root choices as R105b. Of these,
25648, 146561 and 985400 pairs were across previously disjoint
components, NOT inferred events in joint trees. R129 and R125 match
all sequence results and the unmodified initial HMM arrays. Compact
recovery 0.25 vs 14.23 s, but primary search alone varied between
58.02 and 104.88 s. R127 3951 trees, CPU eligibility checks passed.
All 4 are pilot measurements only. See pilots_jobs.tsv.

R137 vs R111, all 35 cases complete per method. Seven condition-level
F1 deltas nonnegative in each mode. Seq average dP/dR/dF1
+.002366/+.031467/+.026137. Phy -.000026/+.021169/+.015986.
Seq adds 3218/32 TP/FP (none removed). Phy adds 2177/17, removes
20/5. The two case-level drops in precision were related histories:
seed 73261403 divergent Seq (+380/+15; dP -.005341), divergent_turnover
Phy (+352/+14, -3/0; dP -.005617). The latter condition mean dP
-.000585 is not a claim of precision equivalence. Examine mechanisms
without changing selection. Recheck not used to rank configurations
or tune. Accept for a fresh frozen comparison, not default promotion.

    python simulation_report.py recheck R137 recheck13.json --baseline R111 --sha 749fe9166e18164d8c9646ba271005bfe9d332d62df9e1304ede4b46f77aaa53

## R138. Candidate freeze protocol

Clean remote-tracking 967f2b39, use CPU-only native kernels. Rebuild in
REC/frozen01, compare all Python files against the actual tracked source,
compare native CPU libraries to trial13 (identical, only unused CUDA
binary differs), verify Leiden and both remotes. No default change.
The following runs are for validation only. No post hoc reselection.
All 4/8/12, QfO, Three and YGOB pairs of input manifests verified.
At least 865 GiB free; budget 200 GiB for validation, never remove raw
inputs or unique outputs. One launcher per matched timing, serial. Time
QfO-Phy first (R139); other fresh checks R140-R146. Jobs may compete
with ongoing shared-host science. No exclusive-host or DGX requirement.
Reserve R147-R152 for final/large generation and paired runs.

    ORTHOHMM_CPU_TARGET=native python setup.py -q build_py --build-lib $REC/frozen01
    python build_receipt.py frozen01 frozen01.json --status frozen

## R139-155. Independent execution started at 02:22 UTC

R138 receipt in R138_frozen.json (SHA256 912df5cb4d4bf34f69f21016811f998a4ee51a1a4e03629fa8c0c4539b4de204).
The old control remains e5c44d89. Protocol 31c3aa12; application 967f2b39.
Keep the native and compiler receipts, stage outputs, source digests,
per-case inputs, truth, logs and predictions under REC. For a rerun on
another machine, rebuild and version a new receipt rather than relabel
a different build. CUDA is not used. Frozen binary hashes can depend
on compiler and CPU. Resource comparisons are not based on simulated
runs. 854 GiB free at 02:30 UTC. Keep both successful and failed trials.

R139: 107284 at 32 physical, 128 GiB, local Slurm, dedicated timing
boundary, fresh QfO-Phy first. Other studies can run on the host.
R140/141: 107294/97 independent YGOB, 8p, new non-timing runs.
Accuracy-only runs use separate Slurm allocations and clean caches and
are never pooled with matched timings. Verify full input manifests,
native backend, output partition, pairs and absence of reused trees.
Files under REC/production and REC/confirmation, respectively. Commands:

    python fresh_cli.py qfo phy R139-qfo-phy --receipt frozen01.json --freeze-sha $FREEZE
    python accuracy_cli.py ygob phy R140-ygob-phy --freeze $FREEZE
    python accuracy_cli.py ygob seq R141-ygob-seq --freeze $FREEZE

Here FREEZE=digest(REC/frozen01.json) as above. Each launch is a fresh
process in a one-task allocation, physical CPUs (nomultithread). Use exec
without a time wrapper for fresh_cli; other jobs use /usr/bin/time -v.
Use production PIN path from R000, not the app bundled in this checkout.

R147/148: 107285/86. Fresh variable length realizations with ten seeds,
seven conditions. The related histories are paired, not 70 independent
replicates. In a separate extension use five other seeds at 16 taxa,
baseline and turnover. Only selected prefixes/conditions are executed,
not every row in the intermediate generator template. 80/80 distinct
case manifests verified. See confirmation_design, confirmation_proteomes
and confirmation_generation. R149/150: blocks of 14 cases, control vs
frozen. R151/152: blocks of five, 16-taxon extension. Both four cores.
Failures including missing connected species markers are reported.

    # generator jobs use ../zombi_env_v1/bin/python, 4 physical CPUs
    python reserve_panel.py final --freeze $REC/frozen01.json
    python reserve_panel.py additional_large --freeze $REC/frozen01.json
    # R000 environment
    python confirmation_design.py
    # STAGE=final, SEEDSHA=d38d85e8892ae52e9525c07524df55e0b79d6be4c7b8e6afe83efdd7aa745a9d
    # STAGE=additional_large, SEEDSHA=07283470fe0aa4492e2632040e975548d42a86d5b03abdd82f27821ad9bfadd5
    python sim_cli.py R149p0-final --stage $STAGE --manifest $REC/simulation/$STAGE/verified.json --sha $SEEDSHA --start 0 --end 14
    # replicate with R150 plus --build $REC/frozen01 --freeze $REC/frozen01.json
    # repeat [14,28),[28,42),[42,56),[56,70), update p0 to p14, etc.
    # similarly R151p0-additional_large and R152p0-additional_large [0,5),[5,10)

R153-155: 107291/98/99. Official Nextflow/Singularity QfO offline
scoring jobs (8 physical CPUs, 112 GiB, separate serial chain). Reuse
the canonical Phy native scoring identity already confirmed in R002.
For the locked Seq control and treatment use cross-species closure. For
the locked Phy treatment use the entire native set, including the
approved complementary predictions, not a clique. Convert unique gene IDs
to accessions only after confirming injectivity. Require zero mapping
loss. The assessments use the verified, reconstructed predictions to
overlap scoring with the expensive fresh inferences. For final claims
require an identical fresh set (gene-indexed group partition equivalence
or identical sorted pair vectors); not a second independent evaluation.
Report GO/EC/FAS separately; FAS subsampling not user seeded.

    python official_recall.py seq control R153 --freeze $FREEZE
    python official_recall.py seq candidate R154 --freeze $FREEZE
    python official_recall.py phy candidate R155 --freeze $FREEZE

## R151/R152, R156. Larger transfer and error attribution

10/10 paired cases, both modes, no failures. Five independent seeds with
16 species under baseline and turnover; these conditions do not cover the
full range of divergences. Macro changes, not pooled pair estimates:
Seq dP +0.036586, dR -0.003543, dF1 +0.020554. Adds 47 TP, no FP;
splitting removes 7,709 FP (4,914 internal, 2,795 stem paralogs), but also
524 TP (430 later internal copies, 94 in families with earlier duplication).
Phy dP +0.000118, dR +0.000762, dF1 +0.000443, 99 TP added, no FP
added, 15 stem paralogs removed by rooting, no TP lost. Positive mean
F1 in both conditions and both modes. Not a universal recall improvement.
Decompose simulation truth by dated *relative order* of branching in
the generating tree, not inferred gene trees. Confirm against independent
pair counts before reporting; retained TP/FP = control counts minus
removed. All 17 R137 new Phy errors were cross-family complements joining
paralogs that diverged before the first simulated species split.
No threshold changes in response. Source cases and tree histories stay
in REC/simulation. Jobs R156 107302-304; see R156_history.

    python simulation_report.py additional_large R152 frozen01.json --baseline R151 --sha 07283470fe0aa4492e2632040e975548d42a86d5b03abdd82f27821ad9bfadd5
    # each STAGE = validation recheck additional_large
    python simulation_errors.py $STAGE R156-$STAGE

## R149/R150, R157-160. Verification sequence

Submitted the complete 70 histories per arm, 14 per block; provenance
and Slurm IDs in EXPERIMENTS. Plan R157 attribution as R156 for final.
Fresh non-timing jobs R142-146 now queued (8p, QfO-Seq 12p). R158 after
YGOB; R159 after Seq; R160 after Phy. Verify full-set equivalence,
not merely aggregate scores. Recorded commands, d in ob, three, qfo:

    python accuracy_cli.py $d $mode $folder --freeze $REC/frozen01.json
    python ygob_confirmation.py R158-ygob
    python fresh_verify.py $folder R159-$d
    python fresh_verify.py $phyfolder R160-$d   # add --matched for R139
    python simulation_report.py final R150 frozen01.json --baseline R149 --sha d38d85e8892ae52e9525c07524df55e0b79d6be4c7b8e6afe83efdd7aa745a9d
    python simulation_errors.py final R157-final

## R161-R164. Limits of the frozen architecture, post-selection

Use the R138 code and verified R135 calls. One physical CPU per dataset
per diagnostic. Submit jobs to Slurm, collect only checked records.
No fitting; no eligibility to promote based on inspection of strata.

    # d = ob three qfo
    python ceiling.py $d R161-$d
    python sensitivity.py $d R162-$d
    python limits_report.py
    python error_channels.py $d R164-$d
    python other_reports.py R164 channels

R161 jobs 107325-27. Necessary conditions only; these bounds are NOT
attainable scores. Fix upstream partitions, candidate set, allowed roots,
size limit (200), disjoint taxon masks, no undoing reconciliation, and
segregation of previously split copies. Count positives reachable via
undirected connected components on the proposed links and retain all
original TP. Ignore order, incompatible paths, conflicts between different
true pairs, density/duplication vetoes and any new FP. Permit arbitrary
per-pair selection between the two eligible roots, intercepting only FP
that survive both choices. Orthogroup endpoints in Phy must retain all
old FP. Seq permanent FP limited to sources without enough reachable
spare copies for a ten-taxon split. The column root_only_tp_left includes
retained control pairs lost to core splits in Seq (there is no Seq root).
All observed TP inside and guaranteed FP preserved, upper scores monotone.

R161_limits: on Phy mean .824104, ceiling .834590 under current edge
filters, .862712 on the entire proposal graph (before length, gap,
score, copy margin and size/richness filters), .889666 with arbitrary
added links respecting the above structural constraints. Even the second
bound is below OF3-Phy .86896. This does not bound methods changing
upstream evidence, family definition, permitted splits or tree policy.
On OB, all proposals connect at most 118 additional TP; even arbitrary
links leave >=15,990 of 16,842 missing. On TreeFam-A the gap between
1,610 and 7,827 further bridge TP across the first two bounds motivates
checking required path conflicts. Seq bounds much looser because any
reachable split is allowed to eliminate all FP in the component.

R162 jobs 107329-31. Exposure check on old RefOG split and SwissTrees
duplication tiers. No claim these partitions are novel. Distance thirds
use the frozen inferred species tree, not independent divergence estimates,
and count raw positives. Ties at a boundary stay together; VGNC is too
tied for a near/far contrast. Taxon omission deletes incident scoring rows
with original weights/aliases still fixed, not leave-one-out inference.
All 92 per-mode taxon deletions improve F1. Six Phy precision changes
turn negative (1 OB, 2 Swiss, 3 TF), worst -0.00043744. Paired OB and
Swiss precision intervals include zero in Phy; see R135_intervals.
Connecting VGNC labels through shared protein IDs and FP in either arm
gives 16,836 Phy components. Removing any one leaves dP >= 0.00005050
(rounded) and dR >= 0.1018; this is a sensitivity check, not a CI.

R163 CPU verification in progress. R164 jobs 107333-35: in the old OB
validation half, dP -0.000869 Phy (128 TP in one RefOG, 20 FP in three),
-0.002586 Seq (130 TP, 53 FP). All such errors due to complementary
family joining. In SwissTrees low duplication, Phy gained 76 TP but lost
8 in one family via root choice, sufficient to reduce pseudocount P by
0.000353 despite zero new FP. Upper duplication loses one TP and three FP.
In VGNC 2,393/2,449 added Phy TP came from isolated copy recovery (zero
new FP), vs 20/676 in Three. In TreeFam-A that channel contributes
1,223 TP/72 FP while rooting adds 113/2 and removes 82/28. Not uniform
precision preservation outside the aggregate endpoint estimands.

## R149/150, R157, R166. Final locked simulations

All ten final jobs returned zero, 280/280 CLI runs, 70 case pairs per
mode. Initial HMM hit arrays and graph edges unchanged for every case.
All 14 mean condition F1 changes positive. No case removed or retried.
Use R150_conditions for per-condition uncertainty. For the overall mean
of paired case-level contrasts, R166 resamples ten independent seed IDs
with all seven conditions jointly (20,000 draws, RNG seed 61125).
Descriptive intervals, not confidence in universal noninferiority:

- Seq dP +.002128, dR +.031278 [.023014,.039395], dF1 +.025104
  [.017307,.032227]. 6,021 added TP, 49 FP, no losses.
- Phy dP +.000107 [-.000269,.000407], dR +.024813 [.019594,.030524],
  dF1 +.018881 [.014142,.023475]. 4,779 added TP, 42 FP; removed
  62 TP and 35 FP by root changes. dP negative in three seed averages.
  Divergent condition dP -.002007, dR +.076793, dF1 +.060492.
  Excluding any one seed (analysis only) leaves positive mean dP and
  dF1 >= .017725 across remaining conditions/seeds.
- R157 (107340): 32/42 newly introduced Phy errors and 32/49 Seq errors
  in divergent seed 73261205 family 73 with duplication before the first
  speciation, no losses. Recovery0000022/23 each join disjoint four-gene
  fragments carrying different ancestral copies. This is a genuine error
  even with complete species occupancy. See R166_concentration; the case
  is retained in all summary estimates. Do not tune on this example.
- R152 two-condition, five-seed larger panel independently summarized,
  not pooled with final. In particular Seq dR -.003543 [-.006871,-.000491].
  A universal recall or precision claim would not be justified.

    python other_reports.py R157 history --datasets final
    python confirmation_summary.py

## R163. Software verification

R138 CPU build first on PYTHONPATH, followed by the audited native
Leiden build and application test helpers, pytest-cov and coverage 7.16.2
in isolated REC/testdeps; same environment as R106. 6 physical CPUs for
unit and integration, 2 for NOJIT. Jobs 107332/336/341. See R163_tests
for JUnit and report digests and pytest times. CI threshold 85%.
2614 unit passes (optional CUDA and archival receipts unavailable), 23
integration passes, 45 additional NOJIT passes. Unit ran several source
modules via test fixtures as well as the frozen copies. Count statement
union only after SHA and line-spec equivalence (42 Python files); raw unit
report has 84 aliases. No modules omitted. 88.53% standard, 92.16% with
the separate fallback execution. Slurm CPU/RSS accounting unavailable
for these test-only jobs. R163 is not a timing panel.

    # from REC, STAGE = unit, int or py; TARGET = unit, integration or unit
    # for py only, set NUMBA_DISABLE_JIT=1 and add:
    # -k "family_recovery or secondary_search or recovery_evidence or recovery_pipeline"
    COVERAGE_FILE=$REC/.coverage-r163$STAGE python -m pytest --import-mode=importlib --disable-warnings -p no:cacheprovider -q --tb=short -rs --junitxml=$REC/r163$STAGE.xml $APP/tests/$TARGET --cov --cov-config=$APP/.coveragerc --cov-report=json:$REC/r163$STAGE.coverage.json --cov-report=term:skip-covered
    python coverage_audit.py

## R165. Whole-path feasibility

107337-39. Require at least one simple path where the entire set of source
families occupies distinct taxa and total size <=200. Each edge from
unfiltered proposals. Truncate at 200,000 neighbor visits per group pair;
keep undecided paths as possible (253 VGNC and 952 TreeFam-A relationships).
Relative to R161, rule out 9 OB, 1 VGNC, 2 Swiss and 102 TF additional
positives. Optimistic mean .862295, still permits mutually incompatible
decisions across paths. Not a feasibility claim or a reported F1 score.

    python compatible_paths.py $d R165-$d
    python other_reports.py R165 paths

## R167-168. Taxon-pair capacity; protocol for further exploration

R167 jobs 107343-45, R168 107346-48. With fixed upstream evidence and
the current rules, pairwise reachability does not imply joint recovery.
For each pair of different species, an intact source family containing
one species can join at most one source with the other. All true gene
pairs between the same two source families contribute a single weighted
choice. An optimistic maximum-weight matching can therefore credit each
RefOG or SwissTree independently. Pool other QfO endpoints separately.
R168 additionally pools BUSCO rather than separating each BUSCO group;
same value. Ignore all new FP, allow favorable selection of either
eligible root **per relationship**, ignore conflicts across different
taxon pairs and the order, density and vote tests. This is an upper
bound, NOT inferred or achievable performance. Does not constrain
methods changing the allowed source partitions, root decisions,
cross-family rules or prediction representation.

R167 uses sparse bipartite assignment with optional unmatched nodes.
R168 independently codes disjointness with taxon sets and solves a
capacitated LP dual; verify integer feasibility of a matching and cover
of equal weight for all 45 certificates. NPZ under REC/results/R168-*
and digests R168_certificates. Independent verification without a solver
in capacity_report. All 15 shared objectives match exactly. Logical
nesting and agreement with the realized R135 calls checked. All
proposal ceiling .844257 versus .832366 with today's filters; arbitrary
new proposals still capped at .865365 vs .868965 OF3-Phy. Of 9,410
possible new TF links via unfiltered proposals, 5,142 cannot be realized
simultaneously. Relaxing isolated-copy multiplicity from one to two
under arbitrary proposals gives .74093 TF (vs .71087); to three .75881.
The other relaxations change one assumption at a time, always from the
no-link-limit case. No claim any of these executions can match a bound.

    python capacity.py $d R167-$d
    python other_reports.py R167 capacity
    python capacity_audit.py $d R168-$d
    python other_reports.py R168 certificates
    python capacity_report.py

### R169+ exploratory arm, prospective

R138 remains the frozen production experiment. The preceding limits are
based on exposed data only. Investigate the distinct hypothesis that
intact single-copy islands can represent two post-speciation copies of
one clade, without assuming all their members are pairwise orthologs.
For each child clade and alternative parent, test HMM agreement across
outgroups, relative support versus same-species copies, conflicting
anchors and taxonomic coherence. Transfer pairs only to the outgroup side.
Keep species-tree inference, all retained calls and all previous tree
splits. Assess both membership and native predictions in all datasets
before considering an approach. Novel compared to R059 (singletons on
original groups), R081 (build components from scratch in species order)
and R084/85 (membership joins only; no new pair calls).

Treat as development. Never optimize on R137, R149-152 or YGOB.
No weakening of R000. Require >=0.002 absolute gain in five-endpoint
Phy mean vs R135, no loss in P or F1 per endpoint vs R135, R002 or
historical, plus generalization, cost and production checks to justify
reopening selection. Reserve as-yet ungenerated seeds 73261501-10
(seven conditions) and 73261601-05 (16 taxa) for any completely new
selection, not to displace or reuse R149-R152. Otherwise retain negative
experiments in research alone; no change to tested option or default.

### R169-171 post-freeze development (not confirmation)

- R169 screen_outgroup.py on all three exposed datasets. Of 46 star
  choices four pass point gates; none reach +.002 mean F1. majority_star
  adds 21 TP/22 FP VGNC and 123/83 TreeFam-A; even ignoring P the mean
  gain is .000343. high_star passes gates but gains .000009 (2 VGNC TP).
- R170 distinct test of whether a within-root withheld pair can be a
  resolution error. Use R119 alignments, R122 events, median polish of
  log(-log(identity)) with family/taxon-pair effects on speciation nodes.
  One copy-overlap species, alignment margin >.025, nonpositive quartet
  conflict, distance at most 1.25x expected, at least ten taxon-pair
  reference families and three reference cells per family. No changes
  to memberships. Of 121 hypotheses, 12 pass P and F1; only
  log_excess_1.25_one reaches the prespecified mean improvement (.002335;
  new .826439). Adds 84,549 native QfO pairs vs R135: VGNC +98/0,
  SwissTrees +2/0, TreeFam-A +284/9 TP/FP. Omitting the rate test fails
  TreeFam-A P. Followup here measures the QfO panel only. There is no
  evidence yet the extrapolation is safe on *other* native pairs.
- R171 re-derived agreement with R133 on completed exposed simulations
  (dev 67/70, validation 31/35; seven pre-existing marker failures).
  R170 adds 22/0 dev, 10/1 exposed validation vs 29/5 and 10/5 without
  rate. Too few additions to claim preserved precision on new inputs.
  Reproduce with screen_outgroup.py DATASET R169-DATASET,
  screen_divergence.py qfo R170-qfo, simulate_divergence.py R171-dev,
  followup.py R169, followup.py R170 --pairs-only, risk_report.py R171.
  Use R138 frozen environment. Resource rows for reuse screens are not
  whole inference times.

### R172-174 prospective duplication challenge (development)

Before generating: ten new Zombi seeds 73261701-73261710, 16 taxa, rates
20/16 for duplication/loss (twice turnover); ordinary and fast sequence
evolution paired on identical histories. R172 generation; R173 run
R138 Phy from scratch and test only log_excess_1.25_one and unadjusted
previous_one_margin against it as paired contrasts. Do not rescue
failures with supplied trees; report missingness. R174 seed-cluster
summary. Reject the add-on for consistent mean precision loss across
both conditions, >.005 mean F1 loss in either, or insufficient evidence
of generalization. No relaxed rules, no reselection on R149-152 or
YGOB. 846 GiB free; expect <10 GiB for these 20 small cases. Preserve
native simulations, commands, evidence, outputs and truth.

### R172-R175 verification progress, 03:30 UTC

R172 job 107354, stress_panel.py with the R147 generator environment.
Verified 20/20, 10 identical-history tests. Only the two turnover
conditions from the variable-length template are executed here.
Manifest 780dc5c1119177d07cfdfa883a8619766bad604a5e333481de24fa4fe792f155.
R173 jobs 107355-358: simulate production calls, verify pair counts then
recompute R170 contrasts only; no change to candidate data. Use
R138 package first in PYTHONPATH, OMP and Numba 4, BLAS 1, four CPU cores:

    python stress_cli.py INDEX 4d9bc740c489b0c6fcc221acd80319dcbf290f0543e3d1f96c3d73e8397b5030
    # INDEX = 0,1,2,3. Then run R174:
    python stress_report.py

R153: official controls agree to 1e-14 across all three QfO P/R/F1
endpoints for 9,003,271 canonical Seq predictions and zero mapping loss.
GO .47239837, EC .93163479 and FAS .778216995 on scored subsets, not
three additional F1 endpoints. Native assessments are serialized; do
not claim finer precision than written by each scorer.
R154 107298 and R155 107299 candidate assessments. R175 jobs 107359
and 107360 afterok, R000 environment, functional_contrast.py seq
and phy. Bind each raw GO/EC/FAS recorded pair to the FULL sets that
both methods submitted. Distinguish retained and prediction-specific
pairs from shared sampled pairs. Require R159/R160 fresh CLI identity
via functional_contrast.py link before interpreting candidate scores.
No assumption of pair independence. Control Phy from qcan23-98155,
bound to qcanread23-98170, native checksums and R002.

### R173b and R176. Existing cross-root convention

Two R173 readers stopped, preserving all evidence. 107355 (277.23 s,
498.11 CPU s, 241152 KiB max process) assumed the panel property of
native pairs within a single root was general. 107356 (245.28 s, 391.52
CPU s, 235108 KiB) correctly stopped rather than misclassify an unhandled
no-eligible-markers exception; 107357/8 cancelled before launch.
R173b reruns all from scratch, unchanged inputs, app and two rules.
Jobs 107361-64; R173 filenames for the complete audit. Recognize the
specific no-multispecies-single-copy-family exception separately from
disconnected markers. Reconstruct every local pair via emitted nodes
and bypass; verify all recovered cross-family pairs separately.
Do not drop a single native call, including calls across roots. The
new add-on is still confined to decisions within a pre-join root.

R176: diagnostic replay only. In both the control and the candidate,
species overlap and mapping-only conflict are different. With the
positive-paralogy rule, a mapping-only conflict can emit an uncertain
ortholog pair. A nested duplication reaching the species root can
split groups. If *any* satellite proposals exist the membership pass
also filters cross-root calls, even for unrelated families. Otherwise
the pass is not invoked. Thus pair emission can depend on the presence
of other proposals. This is an important pre-existing limitation of
the two output definitions, not a new source of cross-family predictions.
In the R173 turnover_73261705 example, all 220 such pairs were uncertain
mapping conflicts; all true according to simulated history.

Checked R102/108, R111/137 and R149-152 (validation, recheck, final,
additional_large). Exact agreement for 292 successful native sets,
8 marker failures. 115 completed cases per arm had no proposals.
Crossing native predictions occurred in 18 control cases (957 TP/49 FP)
and 19 treatment cases (967 TP/34 FP); all 2,007 of them were uncertain.
Arm totals pool the *respective* preselection and frozen versions
and are diagnostic, not an efficacy comparison. The other 31/arm
filtered 124/122 cross-boundary pairs, respectively. No new selection
or alternative scoring on reserved seeds. See R176_events. R004 and
fresh_verify enforce the stricter observed membership property for
the three real panels. Do not generalize it to all data. Future work
should isolate satellite-specific filtering from the root semantics,
then validate that distinct change on unseen histories.

    python audit_simulated_events.py STAGE R176-STAGE
    python other_reports.py R176 events --datasets validation recheck final additional_large

### R177. Can leaf-rate adjustment rescue high-copy trees?

Development only. Prior R116 tested quartets but not gene-specific rate
effects. Estimate taxon pair and family effects on log(-log(identity))
using R119/122 speciation calls. For each gene in an oversized split
component, use the closest proposed partner per species, then the median
deviation over species (>=3). For both FAMSA and MAFFT, require valid
alignment and a real reconciled pair for each added call; every R135
group must remain intact and the added pair must share a shadow root.
Test both aligners separately and require agreement. No production
changes. 107369 stopped: 255 FAMSA tree calls use the single-copy bypass
and have no alignment. 107370 explicitly excludes unaligned calls after
checking input artifacts and containment. 1,190,442 FAMSA and 1,140,327
MAFFT potential pairs before rate checks. R177b all 84 variants lower
VGNC AND TreeFam-A precision relative to R135, so there is no basis for
advancing to a full cross-dataset screen. E.g. MAFFT tree alone adds
443/59 VGNC and 3635/394 TreeFam-A TP/FP. Even the closest approaches
on the respective axes add 164/1 VGNC or 108/11 TF, insufficient for
the marginal precision required. SwissTrees has no gain. No rank claim.
R138 environment, one core, timing excludes cached tree construction.

    python screen_clock.py qfo R177b-qfo
    python other_reports.py R177b scores --datasets qfo

### R178/R179 matched timing protocol, 03:45 UTC before fresh nested runs

R178 re-admit the original 36 eligible 32 physical core, 128 GiB
measurements using speed_campaign/panel_design; verify run inventory,
stage and output identities, OrthoFinder 3.1.5 version, raw resource
traces, frozen summaries and eligibility. Preserve original serial order.
R179_plan from timing_design.py. No change to the R138 command or
fresh_cli.py. 819 GiB free; ~3 GiB/block for the prior six OrthoHMM2
runs; estimate <35 GiB for up to six new sets plus metadata.

Run R139 first; then serial 4/8/12 comparison. A: six fresh adjacent
pairs, both modes, three sizes, alternating treatment order. B,C:
rotate sizes, reverse mode and pair order in B. Aim at three fresh
eligible recovery runs per size/mode. Optional controls in B and C
depend ONLY on time left for two full double-arm blocks, estimated
from A and time available minus time for validation and publication.
If constrained, keep recovery repeats first and report the actual sample
size for every cell and any missing runs. No reranking by outcome.
Cannot treat the archived repeats as contemporary pairs. Use paired
candidate/control ratios within new complete pairs; separately compare
medians, ranges and MAD to archived results, disclose incumbent load,
shared-host noise, CPU time, memory changes, search and incremental
stage timings. Peak task memory and max summed RSS are not
interchangeable. Require unchanged primary search, exact biological
consistency among replicates, matched input manifest, no reused outputs,
OOM or affinity violations. Record retries; reject a run for failed
validation or allocation, not high load. Accuracy-only 8/12-core runs
remain separate. The timing panel can test portability/performance,
not unbiased superiority. Use one job per command, no GNU time wrapping
for fresh_cli (dedicated monitor); compare R179_plan to manifests.

    python timing_controls.py
    python timing_design.py
    # In R179_plan order. Candidate:
    python fresh_cli.py DATASET MODE RUN --receipt frozen01.json --freeze-sha FREEZE
    # Control: omit --receipt; use control's FREEZE column.

### R173b/R174. Reject within-root divergence rescue

R172 fulfilled 10 matched histories. 10/10 ordinary and 6/10 divergent
completed (three disconnected, one no eligible markers). Preserve
non-results; no imputation, no secondary tree. Compared with unmodified
R138 on successes, log_excess_1.25_one adds 90 TP/5 FP under ordinary
and 27/6 under accelerated evolution. Mean delta P -0.000018 and
-0.000125, respectively; mean delta F1 +0.000348 and +0.000272.
The complete paired-history subset (six seeds) gives delta P -0.000078,
95% percentile interval [-0.000146,-0.000016]. The unadjusted rule has
larger adverse P shifts. Reject as preregistered. Calls, logs and
receipts retained, see R173_attempts, R173_scores and R174_clusters.
These are development, never a replacement for the locked R138 trial.

### R140/141/R158/R180. Novel-taxon transfer completed

83,404 genes, 83,391 represented in the 10,250 pillars. Old
orthofinder_full named groups and diagnostic MCL checkpoint independently
re-read against admission and frozen results; OrthoFinder version 3.1.5.
The full comparison uses the archived output convention, not rerooted
HOGs. Membership includes within-species pairs and excludes genes outside
the curated universe. 20,000 paired pillar draws (seed 61125), intervals
descriptive under exchangeable pillars, cross-pillar FP split equally.
R180_comparisons has ordinary and within-baseline multiplicity-adjusted
intervals (two recovery modes by three metrics for each baseline).
These taxa were reserved for post-selection transfer; not family-disjoint.

Seq F1 .820386 -> .875984 (delta .055598, 95% .050454 to .060924);
P .724747 -> .801773, R .945104 -> .965335. Exact pillar matches
4,656 -> 5,089. Delta F1 vs OF sequence-only checkpoint .020256
[.014021,.026621]. Phy F1 .922337 -> .925499 (delta .003163,
[.002519,.003852]), exact 5,060 -> 5,124. R .901481 -> .908176,
but P .944180 -> .943496 (delta -.000684, [-.000934,-.000470]).
F1 vs OF full .923185: observed advantage .002314, interval
[-.001649,.006265], inconclusive. These do not support an unrestricted
precision-neutrality or superiority claim.

R180 identified every additional cross-source membership contrast.
All 4,651 map to 248 documented parents: 3,998 TP/653 FP, no removals.
HMM complementary joins 3965/632 across 235 parents; isolated-copy
recovery 33/21 across 13. 57 parents contain errors; 30 contribute
only errors on the labeled universe. Worst one contributes 110 errors,
top ten 419. No tuning or rule selection against these data. R158
and R180 cross-check scorer, input, version, native and event identities.
R140/141 GNU time figures include verification and max single-process
RSS, not 32-core matched runtime or cgroup memory.

    python ygob_confirmation.py R158-ygob
    python other_reports.py R158 scores paired context --datasets ygob
    python ygob_attribution.py  # R180
    python other_reports.py R180 concentration comparisons --datasets ygob

R178 stopped on nested keys 1/2/3 vs their JSON string equivalents
after revalidating timings. Direct JSON round trip reproduced the stored
summary; repeat entire readback with normalization only (R178b 107372).

### R181. Marker-failure extension (prospective, development)

Among only the already failed R034, R102 and R173b Phy inputs, quantify
whether single-copy eligibility or lack of joint taxon coverage matters.
Diagnose taxon components using single-copy, any family, any HMM hit,
reciprocal best alternatives and independent high-margin markers. Test
reducing the occupancy cutoff ONLY with connected, redundantly supported
evidence. Second arm: disjoint reciprocal HMM cliques (>=.15 bidirectional
runner-up margin and >=.75 length ratio as in R107b) including resolvable
genes from multicopy families. No reference guide tree. To warrant a
fallback require at least three distinct marker sources per represented
taxon **and** robustness to deleting any two source families, before
tree accuracy checks. Require >=80% of true nontrivial splits and robust
orthology on new independent histories before considering release.
Never count failures as successes in the original R174/R176 analyses.
No changes to R138, no tuning on held-out results. This diagnostic is
different from R087/107b, which did an exhaustive cross-component search
then combined single-copy groups for just three exposed dev failures.

R178b 107372 completed. Revalidated 36 original jobs including every
input and native output, frozen software manifests, logged timelines,
stage and resource measurements and all original summary values. All
18 existing OrthoHMM2 controls still match the frozen references.
On 4/8/12 median seconds were 61.2/159.7/376.9 control Seq,
607.5/1056.3/2209.9 control Phy and 642.4/1378.0/2755.9 full OF3.
These are *not* recovery-arm timings. See R178b_controls (scripts
refer to original label new-* for frozen e5c44d89) and R178b_stages,
which separates OrthoFinder cumulative milestones from OrthoHMM stage
durations. One host, competing load strongly variable, no guaranteed
time advantage attributed to a change without considering those records.

### R181/R182: sparse species placement, 04:01 UTC

Development failures only. R181 107374: even with *all* significant
initial HMM hits, the taxon graph is disconnected in 7/11 cases.
Single-copy families alone: 0/11 connected. Reciprocal cliques:
3/11 connected, adding disjoint cliques to single-copy families: 1/11;
minimum cut in each connected instance is just one independent source.
No option clears the three-source criterion. These are marker diagnostics,
not a change to the original success denominator.

R182 107375: between distinct single-copy taxon components, bypass the
prefilter and use the same bidirectional BLOSUM62/64-band HMM, both
top normalized scores separated from second best by >=15%, length
ratio >=0.75. All 154 original significant directed scores reproduced;
630 significant of 7,371,130 possible directions. Strict: E<1e-4 both
ways. Calibration sensitivity: maximum of both E values, test 10
within-protein shuffles of one proteome (73261991, species index,
draw) per species pair; largest threshold at which (null+1)/(10 x
observed) <= .01 in each unordered component pair. Descriptive control,
not FDR: permutations retain composition but not paralogy/architecture.
Process strongest links first, at most one join per source family, no
shared taxa. Across the 11 cases, strict 41 joins, 271 true and 0 false
cross-component pairs within markers; calibrated 51 joins, 326 true and
17 false. Only two cases satisfy the source gate for either; their strict
markers contain 85 true and 0 false *bridge* pairs. Other pairs not
included in these counts. Calibration fails its intended discrimination;
do not use it. These are not new orthology predictions.

    # PYTHONPATH: frozen01 before original new, then research and this directory
    python marker_support.py R181-failed
    python marker_null.py R182-failed     # 4 physical cores

R183: on these two development cases only, use all strict admissible
markers for inference instead of unconnected original markers. No use
of reference trees or injection of new hits into orthology. Compare
unrooted splits, distance, pair-level results vs matching Seq and
bridge recall; report rooted split agreement separately, do not rescue
the original failures retroactively. Require >=80% unrooted true splits
per case before considering further work; no R138 changes. Check exact
starting HMM and candidate SHA, input digests and equivalent settings.
R179 paired_timing.py also ready for checking block receipts: validate
resource traces, frozen commands, primary hits and raw upstream files;
test within/across block agreement, exclude pilots and unmatched runs.

### R183c / R184b: 04:09 UTC

R183 107377 wrapper flags leaked to CLI; R183b 107378 legacy helpers
modified spawned workers' search path. R183c 107379 isolated argv
and restored launch import order in child. R138 build, four physical
CPUs; change **only** marker selection in Phy. Same initial hits,
scores and candidate files as failed runs. All strict markers used
(95 and 166). Topology columns in both rows refer to the inferred Phy
tree; Seq rows use no tree. Relative to fresh Seq, P/R/F1 increased
in both cases. Phy bridge TP 37/743 and 140/7223 with no bridge FP,
vs Seq 9/743 and 30/7223. 4/5 and 10/13 unrooted splits, 4/6 and 10/14
rooted clades. Second misses the 80% split gate. Reject; 9/11 cases
had no robust support at all. No comparison with default Phy, which
did not complete. Do not count these as confirmation.

R184 107380-82 Seq splits may have labels >n on OB, QfO. R184b
107383-85 remap by sorted unique ID before calculating edge keys;
Three unchanged. For missed positives in distinct taxon-disjoint
groups, exclude groups with tree-split sources or shattered singletons
and count **any** significant hit across their whole groups in R002 +
R053, not just the benchmark genes. This tests a conservative subset.
upper_f1 grants every indicated pair without FP, not an inference
result. Scopes overlap. Mean length ratio >=.60 for "similar";
"strong" is the R005 direct score counterfactual.

Phy hit-free misses (OB/VGNC/Swiss/TF/Three): 659/17/485/231/438.
564/17/469/219/398 involve >=1 group with multiple taxa but only
5/8/222/39/56 involve two such groups. Even granting all simple
(both single-copy) disjoint misses gives only +.00374 Three F1.
TF has much less room than Swiss in this stratum. Test family-to-
sequence evidence, not only comparisons of populated profiles.

    python marker_tree.py R183c-failed   # frozen01 first, 4p
    python family_space.py DATASET R184b-DATASET

### R185 prospective: one local segment

Test sensitivity to distant homologs lacking *two* near-diagonal
contiguous words. One spaced 6-of-9 reduced-alphabet seed (positions
0,1,3,5,7,8; postings cap 32), ungapped BLOSUM62 extension of the
nine-residue window to X-drop 15. Min ungapped score 40, length
ratio >=.5, top nomination per representative per missing proteome.
Same bounded primary representatives as R053. R088 only re-ranked
already coherent contiguous nominations. Final scoring still production
BLOSUM62 HMM, per-target search space, E<1e-4, band 64; require
identical scores for prior hits. Test complementarity, then assignment
under R169 criteria against R135. No new selection on R137, R149-152
or YGOB. Frozen evaluations continue. 813 GiB free, expected <5 GiB
for compact nomination metrics and significant hits.

### R185-187, provisional at 04:17 UTC

R185 OB 107387, Three 107388 verified; QfO 107389 underway.
R186 107390/92/93 (QfO queued). Require retained groups with no
shared taxon, no disrupted tree sources, no shattered singleton, <=200
genes in union, one addition per group (no transitive rescue). Evaluate
36 arms per mode from spaced_bridge.policies, scored **only** on new
R185 directed hits, retaining primary + R053 competitors in margin
tests. "dual" requires qualifying votes from at least two query taxa.
"new" excludes all pairs of groups with prior primary or R053 hits.
Novel preliminary hits OB 54,567 and Three 121,039 after removing prior
scores. Strict dual .75 any in Phy: 158/0 additional Three TP/FP,
0/0 OB. This is incomplete, not a decision or change to R138.

Prospective R187: test all 36 add-ons in both modes on R034 and R102
development-exposed cases using the R133 counts to check identical
starting predictions. Unchanged marker failures remain failures. Treat
dP/dF relative to R135, not to the original pre-recovery control.
Require non-negative mean precision change on *each* of the development
and exposed validation panels, no condition-level F1 drop >.005,
positive net recovered TP on each, no repeated systematic loss,
in addition to R169 criteria on the real panel. No relaxed gate for
scarce errors. No predictions on held-out confirmation datasets in
this arm. Reject if not justified by the combined screens. If warranted,
use an independent duplication challenge before reopening selection.

    gcc -shared -O3 -fopenmp -fPIC -std=c11 -Wall -Wextra -Werror spaced.c -o $REC/spaced1.so
    # R138 environment, 6p, 1p and 2p respectively
    python spaced_search.py DATASET R185-DATASET
    python screen_spaced.py DATASET R186-DATASET
    python simulate_spaced.py R187-dev

### R145/R159-OB, R187c: 04:23 UTC

107314 completed. 107318 regenerated OB scores and verified the entire
partition on 251,378 genes: Seq F1 .715787279393, precision .794933378319,
recall .650974213420. Pre-recovery hits and edges unchanged. Recovery
stages 18.45 and 15.78 seconds. This is 8p accuracy only. R142 running.
Moved R146 (accuracy only, job 107316) after 107299 instead of after
107315. Same allocation, fresh inputs, same 8p slot available at end
of R155. Changes neither timing schedule nor biological methods.

R187 107394: reconstructed control search used full k5 default instead
of reduced k6, caught by exact ranking check. R187b 107395: passed rank
check but R133 contrast incorrectly used few_and_unseen for Seq, which
is explicitly unrestricted in R134; stopped by exact TP/FP/FN check
on dev 20261107. Only overlays affected, no production or scores for
earlier analyses. R187c 107396 binds controls to checkpoints.py and
verifies all counts for all 203 prior successes (70/70 and 35/35 Seq,
67/70 and 31/35 Phy). Use simulate_spaced.py R187c-dev followed by
spaced_report.py --simulation-only. Per-condition rows in
R187c_conditions. None of 36 Phy options meet both exposed simulation
gates. All 36 Seq clear the numerical gates; still require other checks,
including negative condition inspection. Phy dual_0.75_any yielded
4084/49 TP/FP dev (mean dP -.0001163) and 1215/2 dP +.0000554 on
exposed validation; even dual_strict identical. These are not
confirmation results. R186 QfO still pending.

R188 prospective: in exposed data, quantify whether *one* HMM link per
fragment fails to represent the full set of duplicated copies. Score
cross-product additions by (i) copy number, (ii) whether the new
relationship would span an inferred duplication older than an added
speciation (conditional on the supplied species tree and non-calls
as possible paralogy), (iii) how many divergent copies are represented
by the actual hit endpoints or their existing native orthologs.
No changes to the previous gates or to R138. Test simultaneous
compatibility, not just taxon sets or global number of votes. Never
use family IDs, organism names or reference data in proposing joins.

### R154, R188, R189, 04:32 UTC

R154 107298 verified QfO scoring on 10,764,572 Seq predictions against
R135 (three full P/R/F within 1e-14; R159 byte check pending). R155
107299 started. R188 uses R187c reconstruction and a signed species
tree compatibility check on each side. Count inferred incompatibilities
conditional on unreported pairs as possible duplications, not proven
paralogs. For a repeated taxon require an incident anchor on that copy,
or on one of its native orthologs not shared with any other such copy.
Reproduced unfiltered counts. In dual_0.75_any, unique_copies reduces
dev TP/FP additions from 4084/49 to 3342/21; validation 1215/2 to
1034/0. 11 of 45 clear both simulation point gates. R189 Three Kingdoms
158/0 becomes 4/0; absence of a nominated anchor is a strong veto.
Provisional until QfO. 131 local tests passed.

    python simulate_lineage.py R188-dev
    python screen_lineage.py DATASET R189-DATASET
    python lineage_report.py --simulations-only

### Prospective R190-192: internal HMM verification of a proposed join

On R186's three BASES for both modes, score the union of all induced
cross-fragment pairs, in both directions, using frozen CPU Viterbi,
band 64, BLOSUM62 and the real target proteome size. Verify overlap
with stored hits. Compare bidirectionally significant (E < 1e-4 both)
coverage per gene, taxon, or duplicated copy; test requiring each copy's
best support to reach at least half the best for its taxon. Distinguish
a complete bridge from a connected set with no weakly linked copy.
This is an additional search, not an exact optimization. Require R186
and R187c original counts, same criteria as R186 (+.002 mean, no P/F
loss per endpoint vs R135 and original guards; both exposed simulation
panels mean dP >= 0, positive added TP, worst condition dF >= -.005).
Inspect negative changes. If review warranted, require further transfer
and cost checks on unseen data; never retune on R149-152/R158. Hold
73261801..10 aside for a possible new stress test; R138 unchanged.
808 GiB free now, estimated <2 GiB new evidence, reuse previous features.

### R190-192, 04:39 UTC

R190 107401,107402 rescore both directions of 36,379 distinct
OrthoBench and all selected Three joins in 1.00 and 4.94 search-wall
seconds with four physical cores (excludes setup). Exact normalized
scores on stored overlap; same E-values on R185's hits. Found
40,681/201,803 additional significant directions respectively. R190
QfO queued behind R186. R191 107404 reproduces unfiltered TP,FP,FN
for every R187c case and every proposed matching. All 36 Seq and six
Phy subsets clear numerical simulation gates. E.g., require reciprocal
significance for every edge touching a duplicate, and at least one
supported edge. On dual_0.75_any Phy dev TP/FP +3707/22 and exposed
validation +1077/2; however all six passing Phy variants lose mean P
in the divergent condition (four extra errors, e.g., -.00002688).
R192 107405-06 Three with that rule +24/0 vs +158/0 unguarded;
still awaiting QfO 107407. Tests 134 locally. Initial pytest collection
caught a module name collision with research R117; existing tracked
module byte unchanged, the new module is join_support.py.

    python verify_spaces.py DATASET R190-DATASET
    python simulate_joins.py R191-dev
    python screen_joins.py DATASET R192-DATASET
    python -c 'from spaced_report import simulation; simulation("R191")'

### R193-194 prospective: gene-tree speciation blocks

9,039 TreeFam-A FN in shattered input groups. R051 and R116 tested
pair agreement between aligners; R177 tested divergence calibration.
Instead test whole events. Reconstruct the two daughter gene sets of
every rooted split in R010+036 and R027+047. Require daughter species
LCAs to lie strictly below the parent species LCA, not merely no leaf
overlap. Test repeated recovery of the *same bipartition of the same
leaves* across alignments, locally coherent nested events and outgroup
structure; distinguish supported lineage blocks from individually
matched genes. Ask whether a single high-confidence reciprocal HMM
anchor for a split can support co-orthologs. Constrain to reported tree
pairs between previously separate groups, inside shadow root groups,
and retain all existing assignments. Measure precision costs and an
optimistic upper from known positives. Test QfO first, other datasets
only if feasible. No new trees needed for QfO; 18,550 and 20,225
summed family seconds for FAMSA and MAFFT respectively (not matched
runtime and not CPU seconds). Both alignments only for diagnostics
unless shown affordable. Reuse R169+ gates and independent stress
requirements; require gain through pair calls before expanding to OB
and Three. Do not use confirmations for development. Space <2 GiB.

### R193b/R194: local speciation is insufficient (04:44 UTC)

R193 job 107408 stopped because an internal rooted polytomy need not be
binary. R193b 107409 explicitly leaves polytomies unresolved, retains
their union for species-LCA calculations above, excludes them as events
and counts them as not fully coherent. Of 382 families, 36 no-tree
bypasses. 663 unresolved internal nodes in 190/692 tree instances.
Verified rooted tree checksums, same assignments and species tree. Among
29,547 complementary FAMSA splits, 17,513 have new calls after requiring
all induced pairs present, no split of an existing group across alternate
roots, and at least one cross-R135 pair. 10,911 repeat exactly with
MAFFT (this count precedes checking all MAFFT pair calls).

R194 107410 QfO first-stage only. Species-compatible FAMSA blocks:
VGNC +176 TP/21 FP, TreeFam-A +886/150, no effect on SwissTrees.
Requiring exact bipartitions on both alignment trees +149/21 and
+552/65. Requiring a strong reciprocal anchor in addition +66/20 and
+414/6. Thus a strong anchor is not evidence for all co-orthologs.
12/72 policies preserve all QfO precision and F1 points, best
clean:dense dMean +.000437 holding membership benchmarks unchanged;
no change clears +.002 and all precision gates, no extrapolation to
OB/Three. R194_screen ranks are conditional on unchanged OB/Three
only, not joint performance. R194_ceiling gives optimistic gains even
assuming new FP cost zero. Research tests 137 pass.

    python speciation_blocks.py qfo R193b-qfo
    python screen_blocks.py qfo R194-qfo R193b
    python other_reports.py R193b summary --datasets qfo
    python other_reports.py R194 ceiling --datasets qfo
    python followup.py R194 --pairs-only

R195 prospective: condition support on exclusivity rather than presence.
For each whole daughter block from R193b identify whether a retained
assignment, or a stronger hit to an alternative gene of the opposite
taxon, crosses the block boundary. Test agreement with *all* such
witnesses. Compare independent coverage and alignment support at the
event rather than pair level. Retain the same QfO triage, do not change
selection. Also quantify candidate risk and optimistic block-wise ceilings.

R185 QfO verified at 04:44 UTC: 17,206,692 queries,
15,055,771 scores, 1,381,805 significant hits, 884,873 not seen in
either primary or R053, previously seen scores exact. 7,941.75 CPU
seconds whole job (shared load; 1,688.71 wall in search). Summarize via
spaced_report.search("R185"). R186 QfO running.

### QfO screens and R195 (04:47 UTC)

R186 end-to-end **projection** on development panel, not a new CLI.
QfO 107393. Against R135 plus the original guards, 7/36 Seq meet real
and exposed simulation checks, 4 exceed the .002 improvement rule.
Top winner_0.75_any .751222684 to .757445392: added TP/FP (raw counts)
145/16 OB, 2/0 VGNC, 79/0 SwissTrees, 66/9 TreeFam-A and 259/0 Three.
Dev simulations +6304/115; exposed validation +2309/8; one negative dP
dev seed. R186 Phy 8/36 pass the real points but none all guards.
R189 QfO 107400: 4/45 Phy survive both point and simulation gates,
best winner_0.75_any:placed dMean .001876, below .002. R190 107403
QfO 2,097,742 HMM directions; additional 625,448 significant. R192
QfO 107407: 17 Seq survive including original, 16 exceed .002; none
improves on the original. 2 Phy pass with best dMean .001271, below
.002. No default or R138 change.

R195 107411: among species-compatible blocks, 21 VGNC errors in 3
of 17,513 events and 150 TF errors in 23. Contradictory external
leaders in 11,048 events include 135 TF FP but would discard 810 TP.
Only four of 36 rules pass precision, none gain >=.002. The optimistic
no-FP statistic removes *entire* error-bearing blocks across these
QfO references; only a diagnostic; true error rates outside coverage
are unknown. R195_screen holds OB and Three unchanged for QfO triage.
Use scripts in bbd5757a plus block_veto.py:

    python spaced_report.py
    python lineage_report.py
    python joined_report.py
    python block_veto.py qfo R195-qfo R193b
    python other_reports.py R195 risk --datasets qfo
    python followup.py R195 --pairs-only

### R196-198 prospective: one standing sequence challenger

Lock only R186 winner_0.75_any on top of frozen R138 Seq. R196 generate
73261801..10, paired normal/accelerated, 16 taxa D20 L16 (R172 settings)
in a new folder. R197 run fresh Seq on each, verify R138 before overlay;
R198 require positive mean recall and F1 change and mean precision
nondecreasing per challenge condition vs R138. Inspect all negative
dP seeds and reject a seed dF below -.005. No tuning or alternative
policy selection on this challenge. Require real-data transfer, time
and memory investigation and a new untouched confirmation before a
production claim. Investigate +10% time/RAM and prioritize CPU cost
reduction. This is independent validation of an exploratory challenger,
not a replacement for the original locked confirmation. 803 GiB free,
estimate <2 GiB new generation and outputs. Frozen R138 jobs continue.

### R195b correction; R196b and R197, 04:53 UTC

A synthetic test found R195 could miss a prior assignment outside the
union of inspected genes. **Supersede R195 with R195b**, job 107415,
same command but inspect the complete g x taxon membership. 64 blocks
differ in prior outside count; 918 (not 871) valid events have an
external assignment; total group and native counts change for 30 of
36 variants. All 108 TP/FP/F1 comparisons match R195 exactly on
scoreable pairs; no decision changes. Keep R195 receipts for audit.

R196 107412 used application environment, failed before creating data
(ete3 unavailable). R196b 107413 in WORK/zombi_env_v1, 20/20 generated;
two mutation-rate conditions, 10 identical underlying paired histories.
Binding SHA256 808dad3cf12ff9d8865ed188ca0dfe8764a0129f86a2942f72714905cf0a0436.
R196c 107414 preflight tests only earlier R172 seed 73261701;
replay on round-trip float serialized edges with normal 16-species
refinement from retained hits, identical to the fresh frozen CLI
partition. R197 jobs 107416..19 (four batches, four physical cores per
batch) fresh R138 CLI first, then locked R186 Seq projection only.
No other rule. Costs of the replays include confirmation of previous
searches and are not production timings. 138 local tests passed.

    python block_veto.py qfo R195b-qfo R193b
    python followup.py R195b --pairs-only
    python other_reports.py R195b risk --datasets qfo
    $WORK/zombi_env_v1/bin/python stress_spaced.py
    python spaced_challenge.py 0 preflight --id R196c
    python spaced_challenge.py INDEX BINDING_SHA
    python spaced_review.py

### R197-198: positive transfer to independent stress challenge

20/20 complete, both condition gates passed. Independent readback of
partitions and every pair from the fresh Seq outputs and saved overlay,
and identical R138 repeat using retained edges. Ordinary turnover control
R .99036, 4/10 at ceiling; +598/26 TP/FP; dP +.000921, dR +.004179,
dF +.001956. Divergent +9,678/356 TP/FP, all 10 improve all metrics,
dP +.015195, dR +.064453, dF +.065578. Both (paired within seed)
dP +.008058 [.006284,.009834], dR +.034316 [.025047,.045387],
dF +.033767 [.025940,.042323]. No seed losses in any metric. 20,000
seed resamples, not 20 independent histories. These are projections
from correct R138 CLI reruns, not production software measurements of
the extra search. 129 MiB generated panel. Do not use these cases for
tuning. Continue to independent transfer and cost checks.

R199 now locked for YGOB Seq: reuse unaltered input, graph and scores
from R141 and baseline from R158. Require identical R138 and original
sequence memberships and nonnegative precision and positive recall
and F1 versus R138. Pillar co-membership scoring with paired bootstrap;
previously examined YGOB is a transfer check, not new independent
confirmation. No retuning. R200 quantify candidate-only incremental
search CPU and memory across all three real panels vs existing CLI,
and measure opportunities for exact filtering before integrating.
R138 remains frozen and Phy unchanged. Additional confirmation reserved
as in R169. <1 GiB for transfer expected, 801 GiB available.

### R199-200: reject further spaced search for release (04:59 UTC)

R199 107420 failed at score interface: YGOB membership keys must be
strings. R199b 107421 unchanged memberships; R199c 107425 checked
all four arrays and re-enumerated every added pillar pair. Both
original CLI and R138 controls reproduced. Of 146 new joins, 53 have
errors, 39 only errors; 7 account for half of 691 FP. 46 joins with
duplicated taxa account for 649 FP. Overall +972 TP/691 FP and no
removals. dF +.000370 and dR +.001628 but dP -.000501
[-.000658,-.000360] vs R138; fails precommitted gate. R199c descriptive
only. **No new selection on YGOB** and no redesign using R196-199
challenges, which remain the validation record for this one policy.
No port; do not replace R138.

R200 107422-24 measures the limits of avoiding directional questions
when a target taxon is already present after R135, or the source is no
longer eligible (6.58%, 1.93%, 4.33% OB/Three/QfO). No discarded query
could supply a join or reverse rival in the existing stored feature set.
The oversize column counts representatives in size-ineligible groups
*before* applying the size filter. R098 + R185 measured search CPU vs
e5c internal baseline totals 2.93/5.68/8.17%. Runs not matched, no
extrapolation to wall time, no implementation of that pruning. Column
pre_search_process_peak_gib is maximum process RSS through the end of
each diagnostic search, not a stage increment or process-tree RSS.

    python spaced_yeast.py R199b-ygob
    python spaced_attribution.py R199c-ygob
    python spaced_cost.py DATASET R200-DATASET
    python other_reports.py R199b scores contrast --datasets ygob
    python other_reports.py R199c concentration --datasets ygob
    python other_reports.py R200 summary search

### R201 prospective: parallel orthology evidence after R135

Sequence FP are substantial (14,201 VGNC after R135 vs 13 Phy).
R090 unweighted connected components are sensitive to even one bridge.
Diagnose whether *repeated parallel matches* support nontrivial splits
within remaining mixed groups. A parallel match requires two or more
distinct reciprocal best matches between the same two taxa inside one
R135 group. Test supported triangles vs isolated pair votes. Measure
scoreable TP and FP that are inseparable inside a supported component,
ambiguous assignments and between-component opportunity, not just the
number of edges or F1. No tree and no benchmark identifiers in graph
construction. R202 eligible only as a split step; a standalone patch
would have to remove measurable errors without any TP losses; only
consider it as part of a combined method if full endpoint P, R and F1
are maintained versus R135 in addition to R169 gates (including +.002
mean) and independent transfer. No use of the R185-199 search. For
evaluation use the exposed five development endpoints and R034/R102
only. Raw R090 edges cross-checked against the full search. Estimate
<1 GiB new compact arrays; 796 GiB available.

### R201 / R202 registration, 05:03 UTC

R201 107426-28 exact agreement with R090 reciprocal backbone restricted
to the R135 group, 520 MiB. With gap .15, reciprocal edges that have
a second independent cross-species match inside that group and close
at least one triangle. At R090 threshold (>=10 shared taxa, >=half
of smaller coverage), 1,043 QfO parents in scope. Splitting cores
would *necessarily* remove VGNC 3705 FP, 0 TP; Swiss 185 FP, 0 TP; TF
947 FP but 168 TP lost in 24 parents; no labeled changes in scope on
the two group tests. These are not final changes: 31,289/64,040
affected genes are unassigned. optimistic_zero_tp_loss_fp is per
endpoint separately, allowing all ambiguous pairs to be removed and
omitting every parent with a forced loss, not an achievable assignment.

R202: use the above R090 ten-taxon safeguard on all six parallel graphs
with/without triangle requirements and .05/.15 margins. Compare complete
core coverage, unanimous or majority independent votes from shared
taxa to place remaining copies, coverage of the parent species pool and
opposing high-margin witness vetoes. Reject whole parent changes when
any member has insufficient support. Require no TP loss per endpoint
vs R135 to advance standalone, >=.002 mean, unchanged earlier gates.
No selecting a favorable benchmark. No new information during inference
other than the R138 search; 1 GiB additional sufficient.

### R202 result and R203 protocol (05:09 UTC)

R202 jobs 107429-31. Across 66 complete-arm policies, 56 lose no
scored TP, 64 pass point gates, none reach the required .002 gain.
parallel_5_v5_0.6_0 cuts 18,772 cross-pairs in QfO and 1,628 OB.
Of those, 220 VGNC, 9 SwissTrees, 61 TreeFam-A known FP and no
scored TP; the remaining pairs must not be treated as correct removals.
Mean +.000845, rank 7.0 vs 7.2. No candidate. Reproduce R201/R202
in frozen01: parallel_support.py D R201-D, other_reports.py R201
opportunity, screen_parallel.py D R202-D, screen_report.py R202,
split_decisions.py R202. latter uses a full joint Seq/Phy R135 panel.

R203: residual copies can have very few leaders into anchored lineages.
Instead of placing each independently, use residual-only connected
components (all reciprocal .15 edges vs only parallel ones) and pool
their HMM matches without counting a target species twice. Check
unanimous, majority, opposing-vote veto and taxon-coverage rules, both
on shared and all anchored target taxa. Do not use paths through
anchored members, or force a split for unplaced components. Identical
R202 criteria; no additional search. <100 MiB.

### R203 and R204-205 registration (05:12 UTC)

R203 107432-34. Reproduce as R202 replacing screen_parallel.py
with screen_residual.py. Of 120 rules, 115 pass point gates but
44 avoid known TP loss. Highest F gains .003502 mean, at 9 Swiss
and 11 TF true calls lost. Best avoiding loss +.000865. Reject.

R204: in a duplication event with just one taxon on both daughters,
does the inferred species split agree if one side loses its offending
copy? Do sister copies align more closely than either does to a third
taxon? Do the aligned copies prefer the child predicted by the
species tree? Assess actual R138 reconciliations on the R002 QfO
trees using R122 and R119 for cross-checks, inside unchanged root
groups only. R205: add calls if sequence and species
evidence suggest a misplaced in-paralog. Whole event, exclude those
involving repeated taxa, or pairs supported by R119 quartet, R170
rate-adjustment or independent R123 HMM information. Keep calls within
each R135 group; no membership change. No tuning on earlier stress or
confirmation data. Check unchanged R169 requirements, development
simulation and new turnover stress if warranted. Reuse existing MAFFT,
no new search. <500 MiB needed, >780 GiB free.

R204 107435 failed before any scoring (GNU OpenMP initialized by
set_num_threads before fork). 107436 afterok canceled. Use R204b
107437; initialize the single alignment thread inside each worker.
R205b 107438 depends on successful evidence/coverage check.

### Placement replay, R204b and R205b (05:19 UTC)

107437 recovered all 908,203 R122 one-overlap rejected pairs in 13,277
families, verified alignment hashes. 211,806 have a unique species split
after assigning the shared taxon to one daughter; 58,837 also have
positive agreement in nonempty children. 107438: 100/150 rules preserve
point gates; none reach +.002 with gates. split_rate mean +.003335,
VGNC +42/3 and TF +267/204. split_clear_rate +.001056, VGNC +30/0,
Swiss +2/0, TF +42/1. Negative result. These are pair-only changes:
no effects on OB/Three membership, no claim of transfer. Run in R138
environment, 8 workers (first script), then one:

    python misplaced.py qfo R204b-qfo
    python other_reports.py R204b counts --datasets qfo
    python screen_misplaced.py qfo R205b-qfo
    python followup.py R205b --pairs-only

R179 timing_statistics.py prepared: do not mix archival and fresh
controls. Report medians and MAD (undefined at n=1), both ratio
directions on historical medians labeled unpaired. Only complete
contemporary pairs inform within-block overhead, not pooled ratios
across sizes. After each audit, compare 12-proteome outputs to 8-core
confirmation. 147 local tests.

### R206-208 prospective: learn confidence from ordinary trees

Use the software's *own* inferred decisions as a weak source of
supervision without reference labels. The inference problem is
whether the taxon-specific HMM score neighborhood predicts confident
relationships inside large families that refinement had broken into
singleton candidates. Preserve R138 all prior pair/group assignments.
At least one directed leader, same pre-refinement parent. Train only
using multi-copy, actually reconciled candidate families; exclude
any parent contributing isolated targets. No identifiers as model
features. Partition teacher by whole pre-refinement parent for held-out
teacher agreement. Exposed QfO/OB/Three reference labels enter only in
the downstream scoring code, never the fit, and must not be used to
calibrate probabilities. Compare fixed confidence thresholds and
family/domain shift; expose label quality and out-of-distribution risk.
Use fixed-seed CPU histogram boosting in research only. No change to
dependencies of public software. No claim predicted scores are calibrated
probabilities on a new species. R206 evidence; R207 teacher transfer;
R208 all groups and native pairs under precision gates. Preserve R169
criteria, only attempt simulation after opportunity. R201 upstream,
R135 responses, same settings on all three data sets. 790 GiB free;
estimate <3 GiB additional feature and prediction arrays.

### R155 and R206, 05:25 UTC

107299 native QfO Phy passed: 6,852,974 pairs retained, 50547d69...
VGNC .960272664119486 Swiss .8361231705448166 TF .6491398716454868;
P/R/F1 identical to R135 at 1e-14. No claim about independent R139
bytes yet. R146 started 107316; R175 started 107360.

R206 completed. Teacher raw positives are earlier native pair responses
to leaders in intact multi-copy families (strictly single-parent
candidates), excluding every parent containing a fragmented singleton.
Not reference labels. R207 seeded 61125 1/5 teacher parent holdout,
no refit on holdout. Models (local: no species clade features; all:
add inferred tree clades; parent: square-root downweight large training
parents). R208 policy: each model or minimum score across all, fixed
.8, .9, .95, .98, .99, .995, .999. Join in descending score until a
proposed union would exceed 1/2/4 copies per species. Only infer
additional cross-species pairs within accepted components above the
cutoff, never propagate unsupported pairs by co-membership. Evaluate
OB and Three using complete partition; audit coverage effect and lost
precision independently. Ignore scoring patterns during construction.
Nontrivial wins require all standards in R169 before considering new
stress seeds; report if teacher scores are not reliable outside
ordinary training families.

### R175, R206-208 results, 05:27 UTC

107359/60. QfO Phy GO .490236 -> .487128 (84,021 -> 97,467 scored),
EC .965382 -> .956037 (118,067 -> 127,032), sampled FAS .763116 ->
.745558 (176,308 -> 95,376). Differences in composition: 0 changed
values among all 82,194/115,979/2,359 shared scored pairs, respectively.
FAS sample random and unmatched (only 117 in common for Seq); not
overall coverage of scorable pairs. Results describe scored subsets,
no claim of functional neutrality. R175_identity requires byte hashes
of normalized sorted pair keys from R159/160 vs R154/155, *not*
raw CLI text vs the transformed QfO submission.

R207 107442-44 tree decision AUROC on unseen parents: all features
OB .893, Three .799, QfO .867, not reference-based accuracy. The
QfO model has 2,145/2,150 agreement at >=.99 but missing targets
depart sharply from training. Top-leader agreement fraction median
.85714 -> .31111; 22.94% outside central 98% for clade conflict counts.
R208 107445-47: 40/84 pass five score gates but none reach .002
mean. parent_0.8_4 gain .0047695: 333/5 VGNC, 741/74 TF, 28/0 Three
TP/FP. Best with intact gates parent_0.95_1 +.0005043, 35/0 VGNC,
24/1 TF. No promotion. All single-threaded, sklearn in research only.

    python teacher_data.py D R206-D
    python teacher_fit.py D R207-D
    python screen_teacher.py D R208-D
    python other_reports.py R206 counts
    python other_reports.py R207 held bins shift
    python followup.py R208

R209: the single edge can join two internally inconsistent families.
Test candidate vs next-best taxon score, then veto joins unless
cross-parent proposals have coherent support over *all* observed
relationships, including existing single-copy assignments. Test both
the direct condition and aggregates at fixed .8 and .9 operating
points, with clade-aware parent model and minimum across the three
models. Same R169 gates and existing receipts, <100 MiB new data.

### R209 (05:30 UTC) and prospective interaction screen

107448-50: parent_0.8_best_2 recovers 293/3 VGNC, 486/43 TF.
3/88 pass precision/F1 points. minimum_0.9_all_strong_2 gains
.000762 mean: 50/0 VGNC, 9/0 TF, 32/0 Three, no scored losses,
joins 1,842/182/4,519 QfO/OB/Three existing groups. Require
every direct prediction between those two source groups to be above
threshold in each model and no competing leader score at least as
strong in the other taxon. Doesn't confirm unobserved pairs.
Run screen_teacher_votes.py D R209-D then followup.py R209.
05:29 R139 QfO interim same hashes as old canonical graph, all
351389 candidate families, seeds and merge manifests; mutable
orthohmm_edges_clustered.txt contains the candidate set at this stage
and is **overwritten** after reconciliation, not a stable precursor.

R210 rederive T=R205b split_clear_rate for all sources on frozen
alignments and trees. R211 factorial: M=R084 ratio_0.0_0.0 (mutual
group votes; membership only under a within-clade duplication),
L=R209 minimum_0.9_all_strong_2 (repeated score consistency of
teacher votes, group + direct calls), T (within-root pair only).
Apply each on the R135 substrate and require compatibility, not
independent F1 additivity. Never use a relaxed criterion. R212:
cluster and taxon diagnostics of any apparent gains; R213 transfer
on R034/R102 ordinary and validation-exposed simulations. Evaluate
both native and ancestral-family membership when truth permits;
require concurrence with the original control. Default to no changes
when evidence or training classes insufficient. Never choose on
transfer labels. Consider only a combined method passing R169 gates
and stress it further on untouched seeds (73261901-10 for turnover;
other reserves unchanged). Reject an intervention that loses mean
precision on paired stress or underperforms eligible primary cases.
Compute stage cost by direct measurement; if too high, do not port.
Reserve <=3 GiB new data; 788 GiB free. QfO conditional precision/f1
points insufficient without full arm review.

### R210-214. Complementary errors move together (development only)

R210 (107451-53) recovered all 10,291,184 event identifiers and
identities for QfO and exactly the R205b call set (13,900). R211
(107454-56) combined disjoint, compatible overlays; all eight satisfy
the five full-precision point requirements, but only M1L1T1 improves
the mean by >=.002. Phy .824103889 -> .826802105; primary mean
.847882255 -> .851201737; rank unchanged 5.0. Additional TP/FP:
OrthoBench 153/0, VGNC 80/0, SwissTrees 2/0, TreeFam-A 51/1,
Three Kingdoms 32/0. M changes co-membership, NOT phylogenetic calls;
T changes native calls but not membership. R212 (107457-59) positive
dF1 after all single-species omissions and all individual family
omissions where available. Only 3/70 OrthoBench families benefit,
all in the historically exposed validation half. Omitting one family
reduces dF1 .004404 -> .000989. Family intervals include zero here and
for SwissTrees. Just 4/255 BUSCOs improve. QfO: 98,250 genes change
groups; 1,177,442 additional co-memberships vs just 17,430 additional
native pairs. Positive native precision is insufficient to validate
the much larger co-membership shift.

R213 (107460): for 98/105 eligible exposed simulations independently
reproduce R133 TP, FP, FN; M gains 163/0 and 176/0 ancestral TP/FP
in development and historical validation respectively. T gains 11/0
and 10/1 native; turnover 73261102 dP -.000337, dF1 -.000171. No
eligible free copies, so not evidence of L transfer. R214 (107461):
20 new 16-taxon paired challenges with locked choice and script
hashes, seeds 73261901-10. Target SHA256 07dd783dc6b3e4040390649d9732f575a95a492a5129862c6095ee2d70e8cd17.
Generation only, not eligible for any renewed tuning.

### R215-216: stress before considering any additional development

R215 (107462-65) combined_challenge.py <0..3> <target SHA>, four
physical CPUs each. Recompute R138 via production CLI, retain failures
and check scorer counts. Freeze native calls and memberships before
scoring. R216: independently reconstruct additions from predicted
sets, evaluate against ancestral and orthology truth separately. Report
all successful pairs by condition as well as averages over complete
histories with 20,000 paired seed resamples (61125). Flag every lost
precision and inspect every added false pair. No advance if mean
precision decreases by condition on either endpoint; require actual
exercise of L before interpreting transfer. No tuning or promotion
from these challenges. R138 unchanged. 157 local research tests pass.

### R217: fixed YGOB transfer test before inspecting new predictions

Test R211 M1L1T1 unchanged relative to R140/R158 Phy with the existing
YGOB pillar projection and 20,000 paired resamples. Only M and L change
memberships, so measure their separate contributions without using
them as alternatives for selection. T cannot affect this endpoint.
Reject for deployment if precision falls vs R138 or if F1 declines;
a positive result cannot establish replication for an unexercised
channel, nor offset any negative stress test. This is supportive,
not new independent validation; do not train on pillars or use to
revise the method. R140 read-only links; reserve <0.5 GiB.

### R217 rejection, R218-220 prospective local diffusion

R217 107466 fixed M1L1T1. YGOB trained (1,054 parents) and had 1,539
eligible teacher targets, no accepted L links. T adds 592 native calls
but cannot change this pillar endpoint. M alone changed five families
(25 additional TP, 171 FP), dP -.00027816 [-.00036817,-.00019797],
dR +.00004187, dF1 -.00011211 [-.00016597,-.00005072]. Reject despite
the favorable development point estimates. No retuning on yeast.

R218: 9,039 of 22,186 residual TreeFam-A misses in shattered parent
groups (R135). R032 globally changed CPM; R016/038/039 used linkage;
R010/036 attempted intact restoration; R080 used species-ordered
reciprocals. Instead cut only the induced graph of previously isolated
genes within each original pre-refinement component by Markov flow.
Use (G) the frozen network and (H) local HMM leader scores weighted by
within-taxon score separation. Use inflations 1.4, 2 and 3, intersect
the two assignments at each inflation. Require identical repeat at 2.
Quantify candidate ceilings separately for all, R135-unassigned and
intact R135 source groups. Never infer a pair from a common candidate
in Phy. Fit no reference labels. R219: reconcile changed local blocks
of up to 300 genes, only free of R135 assignments, from intermediate
inflation 2 G and H and consensus. Budget <4 GiB new evidence, 785 GiB
available. R220: assess projection of individual and consensus tree
calls vs R135, with separate HMM and tree support. Keep R000/R169
gates unchanged. Stop if optimistic gain precludes the improvement.
No sharing with YGOB or prior simulation decisions.

### R215-216 complete, 05:54 UTC

R215 fixed projection and R216 independent explicit-set reconstruction
agree for all 17 complete attempts. No species-tree coverage for
divergent 73261901,07 (disconnected markers), 10 (none eligible).
Ordinary T +28/9, dP -.00004916 [-.00014765,.00000295]; divergent T
+21/0. One added paralog pair in a family of 19 in 73261901; eight
in the 4 by 2 cross-product of a single 24-member ancestral family in
73261909; all within ancestral families. Seven complete histories with
two conditions: native +38/8 dP -.00003068. T fails prospective mean
precision despite imprecision of these estimates. M improves divergent
ancestral membership +1481/0 but no ordinary changes. No simulation
had a shattered-copy target for L. No retuning. Reproduce with
combined_panel.py in generator environment, combined_challenge.py
as above, combined_review.py, combined_yeast.py R217-ygob <target>
and other_reports.py R217 projection scores contrast --datasets ygob.
Cost rows R215_jobs capture all predictions and initial scoring;
R216 is local set verification and summary only.

R218 running (107467-69), MCL 22-282 one worker. G takes the max
undirected edge over reciprocal, expansion and final singleton edges;
H takes max over local HMM leader scores plus leader minus runner-up.
Inflation 2 exact repeated membership. 163 campaign tests pass.
R139 remains active. CI 34/46 tracked pushes green at last check,
one in progress and eleven queued (including research d8be4cf5);
frozen application CI successful.

### R218u (107470-72) and R218b protocol, 05:58 UTC

R218u: Before any clustering step, retaining intact sources is a
binding constraint. If only R135 singletons in shattered parents
can change, perfect recovery under those parents could add 230 VGNC,
2,647 TreeFam-A, 2 Three, 0 Swiss and 0 OB. With intact sources the
upper limits rise to 744, 8,609, 35, 0, 0; these are ceilings with
zero extra FP, not achievable claims. The R135 "shattered" error class
is broader than requiring both endpoints to be isolated within one
parent. R218u conditions on the latter.

The unsharded 1.4 inflation QfO computation was still at iteration
3 after four minutes (of 35 min allocated across eight invocations).
Run R218b (107473-75) for the main inflation-2 analysis on whole
disconnected parent groups distributed over 3w vs 2w+1 batches (w=2,
3,8 for OB, Three, QfO). Test exact partition equality under batching
and to the original when present; OB and Three match. No edits to live
jobs or score criteria. R218b is independent of the original jobs.
MCL_BIN must select mcl 22-282. R218b is a cost experiment, NOT the cost
of a production implementation. 165 tests pass.

### R219-R220 prospectus, 06:00 UTC

Screen first the G2 and H2 partitions and C2 intersection under
R218b, cap 300, in the strict R135-unassigned domain. Require one
partition to have an optimistic >=.002 mean F1 opportunity first.
If allowed, reconcile all three with identical member sets evaluated
once per dataset. Record single-copy bypass, FAMSA 2.5.2 + FastTree
and the R138 equivalent-root decision for duplicated families; reuse
the exact existing inferred species tree. Do not pool family-wall
sums as CPU seconds. Include only native pairs within one inferred
root. Test complete roots vs direct calls under high-confidence,
alignment/reconciliation-required, HMM leader (direction, reciprocal,
separation), cross-partition corroboration (2-of-3 vs 3-of-3;
correlated, not independent votes), and the previous R010/R036 trees
where available. Directly supported components only for filtered
membership. No removal of R138 pairs or splitting of its groups. All
five endpoints scored under original rules; R169 unchanged. Evaluate
cost before considering any expansion of this experiment.

### R218b, R219-220. Residual copies

R218b 107473-75 exact across shardings on all datasets (small two
also identical to unsharded). Max possible dMean .00857 for G2, .00687
for H2 ignoring errors. R219 107476-78: 739/5024/3769 distinct sets
in OB, Three, QfO. R219_counts names tree vs bypass counts and timing;
the same member set in more than one arm is one tree. 3,4,10 workers,
FAMSA 2.5.2, FastTree, MAFFT reference retained in R138. No checkpoint
hits. Family sums are not end-to-end. R220 107479-81: all 70 policies
scored. Five pass individual P/F1 gates, best +.0000041 mean (one TF
pair); none advance. Union +113/53 on VGNC and +1059/514 on TF, +1/0
Three, 0 OB/Swiss. Mean .827664, rank 4.8, lost .01890 TF precision.
Commands (d=ob,three,qfo): flow_parts.py d R218-d and flow_shards.py
d R218b-d (MCL_BIN=.../mcl 22-282); flow_capacity.py d R218u-d;
flow_trees.py d R219-d; flow_score.py d R220-d; other_reports.py
R218b upper / R218u capacity / R219 counts; followup.py R220.

### R223-225 preregistration, 06:15 UTC

R218b indicated 520 VGNC, 3465 TF and 25 Three possible in H2
when all members of an existing root can stay in one block instead
of discarding them. G2 has 4018 possible TF pairs. Test whether the
previously assigned copies provide the missing context. Apply prior
eligibility unchanged except retain every intact source; cap 300,
at least two sources, at least one already-joined input and two taxa.
Do not recompute identical R219 blocks. R223 deduplicate over G2, H2,
C2 before building trees with R219. R224 verify intact sources and
their native calls before accepting any additional pair. Veto a split
or contradictory proposal locally and compare a global family veto.
Measure whether reciprocal corroboration, confidence, multiple separate
partitions or support to independent anchor genes improves specificity;
keep all previous pairs and groups. No pair inferred by transitivity.
R225 measure concentration of new errors and contributions (esp. VGNC,
TreeFam-A). No new tuning on held-out data. Same gates as R169.
Reserve <2 GiB. 783 GiB available. R179A01..12 queued 107487..498,
afterok 107284, audit 107499. Keep labels and freeze unchanged.

### R221-R222: singleton accounting and replay verification, 06:20 UTC

Partition-based audits found 3341 YGOB Phy, 2566 YGOB Seq and 36213
OrthoBench Seq singleton groups though the R138 CLI reported zero. Its
get_singletons reported only genes missing from the partition that were
added back at the end. Benchmarks use the actual partition and native
pairs, never that scalar. R221 red test missing g5, then report01 build
differs in helpers.py, not any compiled inference kernel. Pilot verification
107485 failed on a duplicated output field, superseded by R221b
(singleton_check.py R221b-fixture). All scientific hashes identical and
1 singleton measured and now reported instead of 0 in each mode. Test
receipts in report_test.py; R221c repeated unit coverage including a
deterministic RSS peak between stages rather than relying on the timing
of the background observer. 2616 pass/2 optional skips; 24 integration and
45 NOJIT pass, 6632/7490 (88.54%) lines and 6904/7490 (92.18%) with
NOJIT. App b7f4307372c7ddbee86c8e6adce0b2924a94f74c pushed and
remote-verified. Reporting only. Do NOT change the frozen R138 checkout
(967f2b39) used for production and independent validation.

R222 confirmation_ledger.py will explicitly preserve both reported and
observed counts. R140,141,145 audited so far; wait for all R159 and R160
receipts before assembling joint records. R223 submitted 107501-03:
427, 967 and 2844 unique intact-source contexts respectively.

### R218c/d and R222-R225. Verification log, 06:32 UTC

R218 OB and Three complete. QfO job 107469 timed out at 2105 s
during the repeat H2 after all six first passes. Partial job not an
eligible time. R218c 107510 used flow_shards.py qfo R218c-qfo
--inflation 1.4 3, 6 physical cores. R218d 107511 flow_parity.py qfo
R218d-qfo: checks completed MCL logs, node sets, parent boundaries,
min-member labels, and compares all six independent sharded results
including R218b at 2. Zero assignments changed at all inflations
(82226 G, 81993 H). Preserve timeout evidence separately; R218 files
cover ob,three only. For all 3 datasets at inflation 2 use R218b.

R146 Three Kingdoms Seq completed (107316), R159-three 107319 passed.
98111 singletons. Four independent projection receipts now verified.
R224 107504..506: flow_compatibility.py d R224-d; compare loss of
native calls, internal additions and root splits, apply vetoes and
independent block, tree, margin and anchor evidence. Merge only
endpoints of accepted evidence at group level; discard oversized whole
components. No new pair from transitivity. R225 107507..509:
flow_bounds.py d R225-d; sum numbers of blocks giving new positives
only, negatives only, mixed, and the union over zero-extra-FP blocks.
Upper sensitivities count additions only and omit overmergers. No
claims about absence of unannotated errors or co-realizability; not
inference.

### R226-231. Prospective profile comparisons and controls

R226 profile_capacity.py d R226-d, 107512..14: hierarchy of
opportunities for *intact* R135 groups representing >=2 species each,
<=200 genes and combined <=300. For disjoint taxa, an error-free
pair oracle would permit an additional 94 OB, 275 Three, 169 VGNC,
225 SwissTrees and 2012 TF true relations. Single-copy on both sides
restricts these to 45, 10, 124, 41 and 1330 respectively. These counts
are unchanged if all prior internal single-copy pairs must be present.
Clade separation at the species LCA restricts even the unrestricted
copy search to 0,54,10,174,437. Full-precision scoring includes
unavailable positives in the denominator, including Swiss priors.

R227: fit one HMM per eligible *root* rather than the Seq profiles of
R091b/R092b. Include complete groups as competitors. Use species and
Henikoff weighting so expansions of paralogs cannot alone dominate
the profile. Old scorer imports in stress_cli redirected spawned
workers to legacy software. Initial script SHA256
11754a9bee6253db3386fca82516658c57e4312a83986a3d142a39127018d9dc;
stopped only these invalid jobs 107515-16 and queued 107517. No
output accepted. R227b, 107518-20, preserve launch path and assert
builder and build identity in both parent and new child before
profile building; independent probe passed. Run profile_bank.py d
R227b-d with frozen01 and OMP_NUM_THREADS=1. Estimate <4 GiB,
776 GiB free.

R228: All-vs-all on R227b consensus with capped reduced alphabet
seeds. Nominate up to four strongest collinear partners each within
overlap and disjoint classes per word; retain competitors independent
of possible taxon-coverage gains. No reference annotations.
R229: compare aligned profile signals to the consensus-only control.
Use local DP with affine gaps on profile columns. Approximate emissions
reconstructed from the actual R138 half-bit integer column scores.
Column log-sum odds concept: Soeding (2005), Bioinformatics 21:951-960,
https://doi.org/10.1093/bioinformatics/bti125 . Not HHsearch or its
calibration. Evaluate length coverage, low composition support, raw
and within-library score contrasts, including reversed-target
controls as diagnostics. Do not call these E-values.
R230: quantify conditional ceiling and loss from nomination/pruning,
including restricted confirmations by a distinct signal; examine
costs. R231: join mutually supported intact groups only. Keep
cross-pair inference separate from co-membership; restrict any
new native calls to compatible species-supported events or explicitly
assessed single-copy joins. Screen with fixed R169 gates. Keep
overlapping groups as competitors, not disjoint joins. Branch for
deeper phylogenetic assessment only if recoverable opportunity
justifies work. No selection on confirmation. 5 GiB auxiliary budget.

### R223-R225 and next direction, 06:41 UTC

All R223 trees built; QfO 107503 cost 10727 CPU s for 2844
candidate sets, shared across partitions. R224 n=92, 9 point passes,
0 advance. Even local source compatibility left 396572/517179
G2 cross-source calls vs 74345 global. The union of local accepted
proposals improves mean .007715 but P falls .000881 VGNC and
.010306 TF. Strongest point pass global_ok_C2_mutual (+.001476)
gives VGNC 146/0, TF 137/4, Three 17/0 added TP/FP, no OB or
Swiss outcomes change. Not enough. R225 H2 local: 49/52 additional
VGNC errors from just five blocks, yet 288/341 extra TP were in
blocks with zero scored errors. Across R219 and compatible R223
arms 327 VGNC, 1658 TF and 25 Three true pairs can be found in
at least one zero-extra-error block (per endpoint, retrospective).
Not a universal bound for mergers, and a zero scored FP block is
NOT necessarily correct. Use followup.py R224; other_reports.py
R224 compatibility and R225 concentration pool.

R228 afterok R227b (107521-23) launched. Weighted R092b
profile creation was expensive. In parallel test R232 exact
batched weighted counts on the opt-in path. Stable bin order,
same NumPy reductions, no change to weighting. Seed 139307,
4 paired repeats, alternate order, 16 families. 107524 matched
all arrays, including cutoff control size 201. R233 107528-30
fresh library comparison, R234 107525-27 tests and coverage.
No inference changes anticipated, no change to R138 build.

R235-236: test third-taxon evidence with the R223 tree assignments.
In a true best-match graph, paths through duplicates in a third
species can indicate an incorrectly paired reciprocal link (see
https://arxiv.org/abs/1904.12021 and
https://doi.org/10.1007/s00285-021-01564-8).
HMM leaders need not follow a true best-match graph. Count strict
unique, directed, independent third-taxon triangles and conflicting
double reciprocals including the oriented good-quartet pattern,
not just R029's disagreement vote. Exclude ties. Test at the
individual and partner-source levels instead of the full family
veto. Preserve old assignments and require strict R169. Compare both
global and local compatible sets, use either all or mutual leaders
with conflict veto and/or cross-taxon corroboration. C2, H2,
consensus and union; no change to R138. No held-out feedback.
New evidence estimate <250 MiB.

### R232-237 development evidence and commands, 06:48 UTC

R232 weighted_differential.py R232-columns weight01 (frozen01
on path). 16 synthetic cases x4 paired comparisons x2 arms: all
weight, mask, half-bit score, consensus hashes identical. Within the
<=200 case range the 14-case median weighting+column time per batch
is 5.292 s vs .403 s. Not a speedup claim for the selected method.
R233 profile_trial.py d R233-d, weight01, built all 15830 OB, 23603
Three and 48759 QfO profile HMMs, using 329.16,422.63,1029.79 CPU s
for the profile stage alone. Wait on R227b original, then compare
full arrays before acceptance. R234 weighted_report.tests() checks JUnit
and merges only identical sources: 6645/7503 (88.56%) statements
after unit and integration, 6917 (92.19%) after NOJIT. Isolated
weight01 differs from report01 in msa_profile.py and optional CUDA
binary, not production CPU kernels. Test exactness vs scalar on
nonuniform row counts including near-ties and no-residue columns.

R235 flow_witness.py d R235-d, R236 screen_flow_witness.py d
R236-d. 670009 local compatible QfO calls, 61527 strict mutual,
16496 with a directed good-quartet-like conflict. 144 policies,
41 meet point thresholds, zero advance. global_ok_H_paired +156/0
VGNC, +148/4 TF, +23/0 Three. Does not rescue OB or Swiss cases,
dMean +.001659. Best regardless of precision loses both VGNC and
TreeFam-A precision. Keep leading point pass as possible complement
to distinct mechanisms only. See followup.py R236.

R228 profile_nominate.py d R228-d, 2 NUMBA_NUM_THREADS. R229
profile_columns.py d R229-d: 4 CPUs. Band +/-80 about the highest
ranked seed shift, 1/128-bit units. Local gap open including close
-13 half bits, extend -3. Profile log sum of odds -0.1 bits; compare
reversed profile at same coordinates and BLOSUM62 consensus, not
p-values. Build gcc -std=c11 -fopenmp -shared -fPIC -O3
-ffp-contract=off -Wall -Wextra -Werror profile_columns.c -lm
-o $REC/columns1.so . Independent full-matrix band test. R237
profile_pilot.py R237-ob, 3072 randomly sampled profiles (seed
1099272), no accuracy evaluation.

### R237-239 and profile status, 06:59 UTC

R237 verified 28,108 identical proposals and per-channel scores/spans
at one and three workers; 164.7 s vs 57.4 s for alignment on one
shared-host sample. Rank time includes compilation in first run; don't
interpret differences there. R227b OB 15,830 models with 8,385,108
columns, weighted_report.compare('ob') verified byte-exact R233 arrays
at 1318.47 vs 109.82 s (3944.57 vs 329.16 CPU s; peak process 1234712
vs 1237448 KiB) on three workers. Wait on R227b Three and QfO.
R230 profile_window.py d R230-d 107541-43 and R231 profile_link.py d
R231-d 107544-46 afterok. OB R230 nomination 83 TP upper disjoint,
4401 overlapping. >=20 profile bits and coverage >=.5: 40 and
2370 remaining respectively. Requiring reciprocal normalized score
within overlap class reduces latter to 652. R231 tests both simple
fully paired single-copy, separate child clades and their union.
Disjoint species only. No duplicate or transitive joins.

R238 intact_limits.py d R238-d 107547-49: evaluate independently
selecting a cross-group edge with all new co-memberships (all
cross-taxon pairs for native QfO). Count any scored extra errors
including RefOG exclusions and directionality. Summed cost ignores
additional errors from transitively merged groups; a bound, not a
prediction. For linear axes use fractional knapsack sorted by weighted
FP/TP permitting partial credit, subject to P >= R135 (slack
FP0*dTP - TP0*dFP). Maximize F1 over feasible prefixes; the
minimum cost at given TP lies on this lower convex envelope and
F1 is monotone on each segment. Not for prior-smoothed macro endpoints.
Clean counts ignore unjudged relationships and co-realizability.
Of 16842 OB FNs, 15516 have overlapping taxa (including cases first
attributed to reconciliation in R135); just 1889 of these cross
error-free group pairs. Recovering every FN via full closure would
force at least 35569 new scored FP. Only 1/23 pairs with both sources
spanning the species root incurred no FP. Three annotates only part
of the partition; the similar 991/991 clean result does not imply
every proposed join would be correct.

R239 atomic_groups.py d R239-d (107550..52). The finest possible
complete partition consistent with every native pair splits 5706 OB,
27715 Three and 38805 QfO groups. Under this relaxation opportunities
without added scored FP rise from 2658 to 4213 on OB (counterfactual
only, not simultaneous). But splitting all disconnected groups costs
3095 TP/1667 FP, reducing OB F1 .747251 to .717548. A native-pair
invariant cannot substitute for orthogroup accuracy. No Three changes.
R239_pressure.optimistic_added_f keeps all prior TP even when measuring
opportunity after splitting, not the actual split F1.

### R240-241 prospectus

Reassign non-anchor atomic components selectively. Require all R135
native pairs intact. Anchor each root on its largest component, break
ties by species count and then minimum gene index. Only allow moves
toward another anchor under repeated HMM leadership; quantify agreement
versus its current anchor and strongest rival, independent taxon
support and opposing evidence. Also test detaching but not relocating.
No new native calls. Report loss of prior co-memberships separately,
including changed genes and prior TP/FP. Disallow large merger growth.
Meet R169 prospectively; even point passes not suitable if supported
by one family, transfer doubtful, or internal consistency deteriorates.
Exclude new development on R150, R152, YGOB. <500 MiB; 768 GiB free.

### R240-241 atomic reassignment, 07:05 UTC

Run atomic_placement.py d R240-d then screen_placement.py d R241-d.
First unit attempt corrected Numba bool array type, before execution.
107553..55: 3221/12868/18301 non-anchor components prefer a valid
non-home anchor for OB/Three/QfO. R241 107556-58, 72 rules,
28 point passes, no advance. OB unrestricted base gains 215 TP,
1352 FP, loses 81 TP, 51 FP. Strongest passing rule gains 41 TP,
3 FP, loses 6 TP, 24 FP; only +.000122 five-endpoint F1. Keep out.
R233 Three verified: all 23603 exact, 1750.016 vs 144.282 s, 5244.56
vs 422.63 CPU s, 1259164 vs 1261444 KiB. QfO pending.

### R242-243 registration

R242 profile_context.py d R242-d. Six disjoint matching experiments:
separate overlap and non-overlap matching; raw, reverse-adjusted and
consensus control >=20 bit score units and reciprocal best in class.
Taxon-disjoint vs copy overlap is a property of each matching,
not a permission to merge. Reuse the FAMSA/FastTree R219 driver,
parameterized for these six labels. R219 and R223 historical code
hashes remain at 8c15704f. Reuse only identical expanded family
members within R242, infer de novo even if earlier jobs have results.
Use the original rooted species tree, evaluate compatibility with
all native pairs. 107562 OB (107541 dependency had expired, verified
receipt directly), 107560 Three, 107561 QfO. OB 4442 candidate sets,
109598 placements. Estimate <10 GiB temporary; 767 GiB free.
R243: No relationship is accepted from a profile score alone. Require
all prior pairs explicitly supported. Accept only new cross-source
calls; test intact roots, exact internal call equality, or allow a
source to split only if all prior native calls remain. Require a
cross-source attachment. Apply high-confidence, agreement across
channels, HMM leader and alignment span filters. Reject contradictions,
do not add implied transitive calls. Same R169 effect requirement.

R243 submitted afterok OB 107563, Three 107564, QfO 107565.
Frozen R138 selection and R139-160 checks unchanged.

### R244 precision-constrained trade-offs (07:16 UTC)

    python tradeoffs.py R244 241

Retrospective, on exposed data only. Pin 77 screens available at this
audit (including R241 but not the pending R231); drop superseded R195.
Recalculate score deltas, F1, ties and reported means; different scopes
do not compete. R244_sources digests the screens. R244_counts, envelopes
and examples give strict Pareto boundaries (all ties counted, first
witness by run and label), per endpoint and by mode. min_P_F1 is worst
dP vs R135 on x and mean F1 on y conditional on no negative endpoint
dF1 vs R135. Other axes P vs R. pass_all additionally checks against
R002 and manuscript. No pooling Seq with Phy; QfO-only holds membership
fixed by construction, not measured 5-endpoint performance. 'pre'
uses the later R135 gate retrospectively, NOT to reselect. Counts are
policies, not independent trials; same predictions and scores can recur.

Of 6786 policies, 721 full Phy follow-ups, 599 different P/R vectors,
171 pass P and F1 points, 14 also improve mean >=.002. Maximum .831819
(R224 local_any_all) costs .010306 worst endpoint P. .828464 under
the strict gate (four ties, R186 dual_0.75_any and derivatives), but
additional simulation and transfer checks failed (R187c, R188, R191,
R215-217). Of 258 full Seq, 178 distinct, 203 point-pass, 36 reach
the effect gate; best .757445, transfer problem R199b. Pre-freeze 4114
Phy tested, even unconstrained best .839224. R104 double_high passes
retrospective screen but R103 exposes divergence risk. 201 local tests.

### R245-247 prospective, without changing selection

R245 combine the best point-passing non-negative R231 disjoint rule and
R243 intact-root tree rule per domain, separately with the best safe
R236 policy global_ok_H_paired. Select R231 and R243 by whole five F1
mean vs R135 on exposed data alone; ties in alphabetical order. No
per-endpoint choices. Consider only additive variants and a control.
If no improving profile passes, record null outcome rather than mix
opposed changes. Avoid shared-root proposals by priority, reject an
entire losing connected block. Do not infer native pairs transitively.
Check R169, time investment and simulations before any promotion.

R246 asks whether the R223 compatible pairs that survive only on one
specific root of a gene tree are risky. Calculate all edge root scores
(duplications then losses under rooted species LCA, using R138 rule),
and speciation support under (i) optimal including ties; (ii) within
two losses given optimal duplications; (iii) every minimum-duplication
edge; (iv) minimum combined cost +/- one additional event. Use existing
R223 trees with repeated species, no dependence on benchmark labels.
Record strict LCA and disjoint-taxa support separately, withhold
unresolved nodes; do not confuse the fraction with a probability.
Cross-check exact optimum against retained rooting. R247 requires prior
compatibility plus explicit tree support and uses only non-transitive
new calls for R135 intact source merges. Contrast HMM leaders and/or
replication in distinct contexts, and strength of rooting requirement.
Apply R169. R246-7 expected <1 GiB new storage (766 GiB free).

### R227b-228 and R232-234 (07:18 UTC)

Job 107520 completed within limit, as did the two other controls
and R228. python weighted_report.py compared the independently
issued old and new weighted libraries in R233_checked: 88,192 roots,
41,871,233 columns. Same emissions byte for byte and all arrays
including coverage, transition, consensus and effective count identical.
OB 3 workers 1318.47 to 109.82 s, Three 3 workers 1750.02 to 144.28,
QfO 4 workers 2660.35 to 265.77; 10.01 to 12.13x overall profile stage
ratio on single paired inputs (jobs run concurrently under shared load,
not end-to-end or replicated timing); max-process RSS ratios <1.003.
App 777e13cbcdbef100aa91cbc42f03f69b67ee9f32 pushed and verified.
Not used by the unweighted R138. Complete package and unit tests
R234 previously recorded. R228 nomination done 107521-23; R229 ongoing.

### R246-247. Root robustness

R246 stopped in all 3 datasets (107566-68) before scoring. The
assumption that every saved root was the LCA optimizer is wrong by
design. An empty constraints sequence enables the R138 conditional
midpoint choice if the partition agrees. R246b reconstructs the
reference root from the SHA-verified raw tree and original token map,
compares saved non-midpoint results directly, and validates LCA
optimality independently. R246b (107569-71) 3545/3545 confirmed,
257,547 possible edge roots. 610 trees had tied optimum; 3267 saved
choices were midpoint, 1551 splits same as reference over all choices.
No defect in production. Directional states count each MRCA under
each eligible orientation, weighted by number of possible roots on
the far side; every unordered pair must have exactly one MRCA per
placement. Seven examples matched exhaustive independent enumeration,
including unresolved and repeated taxa; a wrong optimum was rejected.

R247 (107572-74), only tree-supported pairs. Of 176 policies, 12
preserve each P/F1 point, best .82540431 (+.00130042); unconstrained
.831665 (VGNC and TF lose P). Not enough. 213 local tests.
R245 priority is W (R236), O (overlap), D (disjoint tree), P (disjoint
profile); on each subset priority follows this order. Require exact
earlier group counts, native and cross-pair counts, precision, recall,
F1 and TP, FP, FN per single policy before interpreting combinations.

    python root_envelope.py d R246b-d
    python other_reports.py R246b counts
    python screen_envelope.py d R247-d
    python followup.py R247

### R248-249 registration

R246b showed 472/2316 QfO trees had multiple optimal root placements,
yet none of the R247 policies clears both thresholds. Is instability
instead caused by influential alignment columns changing tree topology?
Use R223 H2, the best R236 family channel. On all eligible tree blocks
with locally consistent cross-root calls, remove one of four balanced
pseudorandom quarters of alignment columns in turn. Use one fixed seed
(73262025) and an input-independent common scheme per alignment width.
Never use reference labels, filenames or protein names to choose sites.
Preserve original residue order and require every sequence retains at
least one non-gap residue for a replicate. Same FastTree -lg, same
species tree, reconciliation and guarded midpoint choice as R223.
Check ungapped sequences and actual earlier predictions; archive new
raw trees. R249: count surviving new calls with and without requiring
simultaneous consistency with old source membership, look for 3/4,
4/4 support or preservation of a complete proposed association. Check
whether independent support improves upon the R236 witness, including
direct leaders and agreement instead of a simple vote threshold.
Run all five endpoints under R169. Not independent replicates nor
confidence intervals. If successful require evidence of economic viability
before further testing. Expect <1 GiB, available 764 GiB.

### R229-231 profiles and next predeclared checks

    python profile_nominate.py d R228-d
    python profile_columns.py d R229-d
    python profile_window.py d R230-d
    python profile_link.py d R231-d
    python other_reports.py R228 seeds  # R229 signal, R230 ceiling
    python followup.py R231

R229 QfO 107539: 607.55 s wall and 2376.01 s CPU for all channels;
R230 QfO 107543. Nominated 159/168 VGNC, 0/14 Swiss, 1307/2968
TreeFam-A uncalled relations in disjoint/overlap classes respectively.
Only 90/63, 0/2, 293/624 respectively remain at excess_half_reciprocal.
No implied recovery, negatives not accounted for. R231 107544-46:
77/126 pass P and F, best either_seq_disjoint_margin consensus control
adds 22/3 OB, 24/0 Three, 47/0 VGNC, no Swiss, 61/2 TF, +.00107154.
Unrestricted best .826095338 (+.00199145) uses profile directly, costs
VGNC and TF precision. R245p is a subset of R245 (W and P arms), scoring
as soon as R231 available to test exact reproduction and avoid waiting
for R243. Does not change R245 rule or evaluation.
R248p pilot 107575-77 three families per dataset by size. R248 OB,
Three 107581-82 after successful pilots, QfO afterok 107583, R249
107584-86. No completed inference until receipts and prior parity verified.
All 217 research tests passed. R242 QfO 107561: 15458 sets, 417285
placements. Free space >760 GiB.

R250 test P on the exposed R034 and R102 simulations with verified
baseline counts (R133), using the exact R233 build speedup and the
profile comparison with identical controls. As R213 previously verified
no shattered families on these panels, no extrapolation of W; if new
candidate passes and can realistically meet cost criteria, require actual
stress of larger duplicating families before any further selection.
Check native pairs and ancestral memberships separately. Retain R169 gates,
nondecreasing overall P on each simulation panel, and investigate any
negative strata. No access to R137, R149-152 or novel confirmation seeds.

### R245p result and R251-254 prospective challenge (07:36 UTC)

    python joint_witness.py d R245p-d --paired-only
    python followup.py R245p
    python site_jackknife.py d R248p-d --max-trees 3
    python site_jackknife.py d R248-d
    python screen_jackknife.py d R249-d
    # weight01, one worker, not frozen01:
    python simulate_consensus.py R250-dev

R248p all nine control trees match the raw input, newick and original
predictions. Diagnostic only. Full site runs 107581-83, follow-up
107584-86. R250 queued 107587. R245p 107578-80 exactly reproduced
both components, WP improved the development mean .824104 -> .826677
(rank 5 to 4.8). Marginal TP/FP on matched estimands vs R135:
22/3 OrthoBench, 47/0 Three, 195/0 VGNC, 0/0 SwissTrees, 179/4
TreeFam-A. 88, 745, 4357 shared-component native proposals excluded
(OB, Three, QfO). Meets R169 screen, not a validated gain. Lock the WP
arm for challenge independently of R243 scores. Do not use R245/R243
to modify this comparison. No new default. 217 tests, including recheck
of paired-only selection.

R251: 10 new stress histories with 52 species, paired 0.2/0.8 scaling,
variable_length_v2, turnover duplication 20 loss 16 as in R172. Seeds
73262101-10, not for final confirmation. The choice of >50 taxa is to
exercise large-copy splitting, not an inference parameter. No guarantees
new cases contain eligible parents. Score WP and its two fixed components
vs fresh R138; require joint native and ancestral dP and dF1 nonnegative
per condition for further consideration. Mark inactive channels for
which tests cannot establish transfer. Show failures, activity, marginal
TP and FP, root contamination and variability. No new assignment
by transitive pair closure. R252 reproduce both proposals on real
inputs from independent program logic; R253 simulated inference, R254
report. Keep pilot failures. Estimate <35 GiB committed storage before
inference, 763 GiB free. No retuning on reserved or previously examined
external panels. If exposed, mark stress outcomes as development only.

### 2026-12-26 07:48 UTC | R251..255 transfer checks

R251 107588 generation queued. R252 107589..91 OB and Three verified,
QfO queued. R253p 107592 reproduced previous, sequence, candidate,
original recovery assignment and native pair vectors exactly on the
first R215 turnover condition; no eligible shattered parent. Reused
inputs are links for reading only. R252 compares scores and matched
residues with the compiled screens via separate packed integer dynamic
programming. R253 computes W independently by replaying Leiden and
refinement from CLI edges, checking native secondary search counts and
recomputing context, and P from scratch. Preserve native pairs between
roots even when they cannot be represented by a partition. Exclude
entire new components touching such roots, and report these separately.
No extra calls for grouping alone. Assess TP/FP and P/R/F1 changes
per history and condition with paired 20,000 resamples (seed 61125),
native calls separate from ancestral co-memberships. R255 planned
transfer as in R217 on read-only R140, W, P, WP vs R158, requiring
nonnegative changes to both precision and F1 in complete WP; pillar
bootstrap with seed 61125. YGOB has prior exposure and cannot be a
new independent validation set. No tuning on these outcomes.

    python copy_panel.py   # Zombi env
    python copy_replay.py d R252-d
    python copy_challenge.py --preflight R253p
    python other_reports.py R253p scores --datasets prior
    python copy_challenge.py --index i --sha target_sha256   # 0..3

R250 107587 aborted in profile_capacity.attributes on development
turnover seed 20261105 (inconsistent native pair evidence). R250b
107593 keeps the entire 105-case panel, requires the 98 previously
scored controls to reproduce R133 exactly, excludes affected groups
from new joins as in R253 and retains all old calls. Same P rule.
225 campaign tests passed (frozen01), two additional tests for R250b
passed (weight01). Public 777e13cb CI success 51914467135.

    python transfer_consensus.py R250b-dev   # weight01
    python other_reports.py R250b scores --datasets dev

### R250b, R256-258 | 07:55 UTC

107593 finished; 105 inputs matched to 98 previously successful R133
controls. No shattered parents. 344 pre-existing cross-boundary calls,
73 protected roots, 14 potential additions blocked. 122 reciprocal
profile matches join 1,385 true ancestral co-memberships at no extra
family error. NOT 1,385 orthologs. Dev 895/12 native TP/FP, mean
dP -.000029, dR +.004696, dF1 +.003103; exposed validation 462/16,
-.000174, +.005444, +.003161. All 28 incorrect pairs were in two
divergent turnover cases (20261107, 73261101). Reject P alone for
explicit calls. R254 preflight and R255 basic checks passed. This does
not alter the WP arms or rules in the 52-taxon transfer.

R256: retain exactly the WP memberships, issue W's existing explicit
tree-backed additions. For P joins, classify co-memberships separately
from orthology: W0 no extra native calls; WR strictly reciprocal
unique leaders only; WT strict reciprocal + one common reciprocal
third taxon and no conflicting reciprocal neighbors; WH same rule as
W (one or both direct nominations, reciprocal witnesses, no competing
paired evidence for nonmutual); WP all, as positive reproduction control.
Use R245p on real inputs, R250b on exposed small simulations (R257).
Do not call any co-membership a pair in the QfO scores. Compare R135
and apply R169, require nonnegative per-condition dP and dF1 also on
exposed simulations that have scorable responses. R258 transfer W0
and any such passing native subset to R253 outputs with no reselection
on R253-255. No duplication of calls or promotion based on tests without
activation. Estimate <1 GiB (762 GiB available). Not fresh timing.
No intervention in R138 validation or changes to R255 (same groups).

### R142 R146 R252 R256 R257 | 08:03 UTC

107315 and 107321 fresh 8p OrthoBench Phy exactly match 8681 trees,
56,916 groups, 37,257 singletons and 981,463 pairs, 22,400/5909/16842
TP/FP/FN, F1 .747251. R146 Three Seq 107316 + 107319 also verified.
Five out of eight fresh controls verified, not matched runtime evidence.
Use actual partition singleton counts (not CLI 0 on these R138 runs).
R252 reproduced 437,977/437,977 alignment scores and matched lengths
and all new calls. R255 107595 afterok. R251 generating, manifest
5504c700619a0f3337569a07cb40dd22abf1cdf99c17cb771f4ec84d2fbaa7b5.

    python copy_report.py --preflight
    python copy_yeast.py R255-ygob  # frozen01, MCL_BIN
    python separate_calls.py d R256-d
    python followup.py R256
    python separate_small.py R257-dev  # weight01
    python separate_summary.py

R256 107596..98. W0 to WP means .826375 to .826677; all pass.
R257 107594 reproduced R250b and selected only WT and W0 for R258.
WT 170/0 in eleven of 98 scorable cases; W0 inactive as expected.
WR 192/2, WH 203/2, WP 1357/28. Do not claim perfect precision from
11 small, exposed cases. R257_intervals: paired seed resamples per
condition, no compensation for negative cells. 233 campaign tests.

### R259-261 prospective species-tree influence

No change to R138. R033 tested species midpoint but not marker
resampling. R259 uses each original ordered marker supermatrix
(200 OB, 28 Three, 25 QfO), verify hash, per-alignment spans,
full-marker FastTree LG and min-variance rooted result. Delete
quarters of whole markers in two deterministic balanced rounds (61125).
If a taxon would be uncovered, put back its highest-occupancy removed
marker (break ties by maximum residues for that taxon, then earlier
input index); report every such exception. Keep input order. Record
branch and root split retention, costs and file digests. Not eight
independent species panels and not support probabilities.
R260 recompute R138 phylogenetic choices, incl satellite guards and
alignment-free bypasses, with each backbone and identical raw gene
trees and HMM evidence. Require exact full-marker reproduction of
memberships and native pairs on each dataset. Report every contrast
but never pick a particular tree by score. R261 vote only on whole
outcomes per original family: require at least 5, 6, or 8 of 8 agreeing
on identical partition and explicit pairs; otherwise keep original.
Also test keeping the original partition and only adding explicit
supported pairs contained in it. R169 unchanged. Development only;
~4 GiB budget in 761 GiB available.

### R251-R261 | 08:18 UTC

R251 107588 verified, 472 MiB input and provenance. R253 107606..609
launched (one running). R254 and R258 follow after the audits. 760 GiB
free. Never replace failed inputs or issue claims based on inactive
contrasts. R253 first case (turnover_73262101) no eligible core markers.

    sha=6da55f4b810619f20faded4b23be1385c0f74726b5c790b2d747b068377c55d8
    # R253: --index 0..3 --sha $sha, frozen01, 4 phy cores with MCL_BIN
    python copy_report.py --sha $sha
    python separate_large.py R258-stress $sha
    python other_reports.py R258 scores clusters --datasets stress

R259 107599..601 full raw and rooted species trees reproduced. Three
of eight altered root splits in Three, no split changes in OrthoBench.
R260p 107602 all 18,458 Three reconciliations recomputed, 1,371,003
pairs and final membership identical. R260 (107603,107610..611) replay
control and all alternatives, including satellite constraints, guarded
midpoints, then recompute recovery with the same HMM evidence. Count
identical full candidate outcomes ahead of recovery. R261 jobs 107604,
107612..13: apply a whole alternative and recompute recovery, or count
votes per explicit within-source pair (raw reconciliations before
recovery; only new calls inside the selected final partition). Votes
from the 8 deletions only, no full control vote. Costs include replay,
not the prior estimated trees.

    python marker_resample.py d R259-d
    python marker_reconcile.py three R260p-three --control
    python marker_reconcile.py d R260-d
    python marker_vote.py d R261-d

### R262-R265 | signed sequence matching, prospective

R135 Seq still has 14,201 VGNC false positives despite R090, with
recall .95705. R022 and R201-3 used edges or components. Instead ask
whether a single weak link hides two strong but inconsistent lineages.
Center reciprocal HMM matches of a pair of taxa by subtracting uniform
cross-copy support. Use one signed contrast per group, checking
sensitivity to leaving out disjoint sets of taxon-pair observations and
recurrence across taxa. Never require a guide tree for Seq. R262 form
contrasts without labels; R263 quantify the split alone and in a
factorial with the R186 winner_0.75_any bridge. Do not split a source
used for a new bridge. Reject split-only proposals as sole improvements
if mean recall is reduced. Require R169 for Seq and positive mean recall
vs R135, dP and dF1 >=0 per endpoint. Apply the same strict simulation
gates as R257 before considering a new locked challenge. If active in
R264 and strictly passing, reserve 73262201..10 at 24 taxa paired,
R172 settings without changing the R169 reserve. No tuning on YGOB.
Existing transfer limitations stand. Expect <1 GiB for R262-264.

### R266-268 | failure-only conditional test, prospective

Triggered by first no_eligible_markers failure. Do not alter R253 or
feed a known tree to recovery. The ordinary marker selector drops
a family entirely if even one taxon has duplicates. R266 test omitting
*all* representatives of duplicated taxa per family, retaining unique
taxa with no attempt to guess the correct copy. Include a strict-only
diagnostic. Rank by occupancy, then median length and family order.
At most 200 markers with >=2 retained taxa. Each candidate counts as one
source, as in R181; check minimum distinct-source cut of the connected
taxon hypergraph, requiring >=3 even on any taxon bipartition. R267:
on failed frozen inputs only, use the masked roster if it passes the
gate, otherwise abstain. Same CLI as R253 except marker selection,
MAFFT and FastTree LG, unchanged search and family assignment, inferred
rooting. No reclassification. R268: require >=80% true unrooted splits
per run to justify further consideration as in R181, report rooted
clades, missingness, WP and WT under this conditional analysis only.
No release without separate tests on new inputs. Budget <35 GiB.

### R255, R259, R262-268 | 08:33 UTC

R255 (107595): reject WP and membership-equivalent W0, WT on transfer.
Relative to frozen recovery YGOB WP adds 2351/315 correct/incorrect pillar
co-memberships. F1 .9254993 to .9274019, recall +.0039374 but precision
-.00028465 (paired 20,000 pillar draws [-.00051573,-.00009168]). W alone
0/22, P 2351/293. This is an exposed falsification dataset, not a place
to search for tolerances or new thresholds. Preserve the locked R253 and
R258 challenges to evaluate the mechanism. R255 execution uses the frozen
weighted profile code path, not R233; this is not a production timing.

R259 (107599-601) exact control species trees all datasets. No clade
changes in 8 OB deletions; Three changed the root in 3/8, lost 0-3/10
clades. QfO lost 29-34/76 internal clades despite no root change. Leaving
out markers without the guard initially uncovered 1-20 taxa in 6/8 QfO
trials; restored 1-2 markers in these cases. Compare actual downstream
sensitivity, not an inference of species tree correctness. R260 Three
passed including exact control, R261 Three ran afterok. Others queued.

R266p (107616): the first two ordinary R253 failures have 9 and 0 feasible
small strict markers vs 90 and 91 masked; min cut 26,29, respectively.
R266 (107617-20) follows R253 blocks. R267p0 (107622) R268p0 (107623)
afterok for the first block, validate before extending. No tree supplied.

    python partial_markers.py SHA --pilot
    python partial_markers.py SHA --index i
    python partial_challenge.py i SHA
    python partial_review.py SHA --index i

R262 (107625-7) submitted, R263 before examining labels: one matched
contrast, n<=300, both margins >=.05, consensus after dropping each third
of taxon-pair blocks. Low sharing = pairwise strict intra-family reciprocal
HMM density at or below global median, proxy for breadth not a tree.
For each of no-bridge and R186 winner_0.75_any, evaluate unsplit plus
3x3x4 splits. Require >=3/6/10 shared taxa, >=0/.8/1 minimum agreement,
and either shared anchors alone, balanced (>=3 jointly supporting pairs
and <=10% lost strict weight), broad (balanced and >=3 low-sharing
supporters), strict (balanced and no ambiguous assignment, eigenvalue gap
>=.02, lost weight <=5%). A joint bridge must improve F1 above bridge
alone, with positive mean recall vs R135 and pass the earlier gates. No
label-derived cutpoints. Available disk 737 GiB. No raw evidence removed.

    python signed_copies.py d R262-d
    python screen_signed.py d R263-d

### R269-271 proposed | 08:39 UTC

A new pair-level test, orthogonal to the membership approaches. At a
binary split of the inferred species tree, under a duplication/loss model
and a correct tree with no lineage sorting, the descendants of each gene
present at that split induce a complete bipartite graph of orthology
across the two daughter species clades. This follows by conditioning on
the ancestral gene copy: all cross edges within a class and none between
classes. A path of three cross edges with the fourth missing suggests
either a missing call OR a spurious edge, not unconditional transitivity.
This tests restricted cross graphs, not induced P4s of the full relation
and not a claim of best-match-graph correctness. See Schaller et al.,
J Math Biol (2021) doi:10.1007/s00285-021-01564-8 for related graph
consistency ideas and the distinction from exact best-match assumptions.

R269 (1 physical CPU, <18 GiB RAM, <1 GiB output, QfO first): group the
R135 native edges by species split. Exclude crossings of final groups
from evidence, preserve them in scoring. Within a group assess missing
corners with and without the addition of strong or unique reciprocal HMM
leaders (bidirectional margin >=.05 or >0) as suggestions. Cap at 600
vertices per connected block and report skipped blocks. Quantify the
optimistic P4-only and seed+P4 ceilings (all reachable TP, no extra FP)
and actual precision cost separately. Keep all previous calls. Only test
R270 policies for supports if the combined optimistic five-endpoint gain
is >=.002. Use independent internal paths, species-distinct witnesses,
density, HMM support and R259 split stability; no extra trees required
for the non-stability policies. Do not treat shared evidence as independent
experiments. No membership effects; pass R169 before R271 simulations. No
new port pending validation and cost.

### R248-9, R262-4, R269, R272 | 08:45 UTC

R248 (107581-3) QfO 278064/445337 proposed pairs repeated for all four
deletions, 92806 passed the full protection check four times. Alignment
sites are perturbed, not the family membership. R249 (107584..6)
32/144 preserve P,F1. local_4_block_wider +.001741764, short of .002;
best unguarded .831062 (+.006958) loses P on VGNC and TF. Retain as
a source, not as a selection. 12511 CPU seconds in the R248 QfO job
alone in addition to the original H2 phylogenies. Report differential
cost where new calls are supported.

R262-3: 2937/179/3339 signed contrasts OB/Three/QfO. Checks both
full controls (R135,R186) with all endpoints. 26/74 pass point P,F,
13 also improve mean recall vs R135 and mean F1 over bridge. Top on
the latter gate bridge_strict_6_0.0 .751223 -> .765509, rank 7.2 to
6.6, dR +.004889 mean; OB R -.021639 (877 prior TP lost, 145 added),
VGNC R -.000376. Specifically not a uniform recall win. R264 107636
only 13 fixed qualifiers, exposed 105-case panel. Require reproduction
of both R133 and R187c in all cases, no dP or dF1 losses within any
of 14 stage/condition means plus actual activation of signed splits,
not just the R186 bridge. If multiple pass use highest R263 mean F1,
ties by ordinal name. Eight-taxon simulations cannot activate shared>=10.
R269 107638 submitted.

    python other_reports.py R248 counts
    python followup.py R249
    python other_reports.py R262 counts
    python screen_signed.py report
    python signed_small.py R264-dev
    python corner_capacity.py qfo R269-qfo

R272 prospectus: test whether the intermediate accuracy gains from
tree site deletion (S,R249 local_4_block_wider), its precursor W,
C (R224 global_ok_C2_mutual), and tied root consensus T (R247
block_ties_strict_dual) are redundant. Check the R247 best H2 rule
is a subset of S. Each choice vs original table, also W/S crossed
with C and T. Compare priority schedules (entire components withheld
upon contention), unrestricted union and joint union excluding any
proposal contradicted by an alternate tree of the same leaves' parent
when present. Never infer the uncalled pairs of a new group. R169
gates unchanged; if point passes, audit incremental cost and test on
large development stress before any new selection. No YGOB tuning;
combining solely for exposed panel scores has no release value.

### R273 comparator readback and weighting sensitivity

The pre-existing matched table, not a different literature panel, defines
the fixed competitors. R273 verify all 50 archived P/R/F1 triples and
Pareto indicators against the snapshot and six portable score receipts.
Broccoli OrthoBench job 24580 native inference exited 0; outer exit 3
from the partition-only gate was followed by direct overlap scoring.
Require that distinction and validated overlap, never convert overlapping
memberships into a partition. Compare three separate ten-configuration
panels: archival, canonical R002, and R135 (projected, not yet final).
Change both OrthoHMM arms together. Show arithmetic mean, primary and
dataset-balanced means and omission sensitivity. For a difference in
mean F1, report the least redistribution of weights from uniform to
tie OrthoFinder-Phy. This is descriptive, not a probability, preferred
weighting or assessment of uncertainty. No changes to manuscript.

### R253-4, R264-5, R266, R272-5 | 08:55 UTC

R253 107606..9 all 20 no_eligible_markers. R254 107642 enumerated
all cases, no scorable comparisons, no paired estimates and no R258
because no frozen controls. Neither zero precision nor successful WP
transfer is implied. R266: after masking all duplicate-taxon members,
all ten ordinary cases have redundant coverage (minimum cut 22-36).
The divergent top-200 mask fails on all ten; abstain in R267. Preserve
R253 unchanged. R267p0 first score completed (checked control). R267
107647-9 sibling runs, R268 107651-3 sibling reviews. Disk 733 GiB.

R272: All 33 variants preserve real precision and F1 point estimates;
max union_SCT .826016961 (+.001913072, below .002). Control H included
in S in all cases, e.g. 21659/21659 additional QfO pairs; S and C
share 19400, S and T 11798. Distinct rules partially redundant and
demand more trees. Reject rather than round up. R273 initial 107644
failed equality check for diagnostic decimals stored as strings in old
snapshot, not eligible. R273b type parsing only, retain exact comparisons.

R264: 13 qualifying Seq policies meet condition-mean P/F1 checks vs
R135 replay in 105 exposed simulations (70 development/35 exposed
validation). Five inactive at eight taxa, excluded. R263 best among
active passers locked: bridge_strict_6_0.0, active 32/105; 101 splits,
32 TP vs 6058 FP removed relative to just the bridge. No claim of
improved precision on unexamined data.

R265a generate 20 paired Zombi cases, 24 taxa as R262-5 protocol,
turnover, divergent_turnover, new 73262201..10. Bind SHA256 values of
inputs, choice, panel, code. R265 fresh Seq recovery CLI, replay of
primary edges, overlay bridge alone and the fixed signed rule. R274
re-read predictions and assess both mechanistic steps independently.
Use paired history resampling as R198, require strictly positive mean
R,F1 and nonnegative mean P within each condition, no seed F1 loss
>.005, nonzero split support, vs R138. R275 independently check the
fixed rule vs R141/R158 and matched R199b bridge output on exposed
YGOB: require no loss of pillar precision and positive F1 and recall
vs R138, no retuning. This transfer check is mandatory, not a claim
of novel generalization. If gates fail, preserve negative evidence,
not an application mode. No change to R138. Budget <12 GiB.

    python cross_stability.py d R272-d
    python comparator_panel.py R273b-panel
    python signed_small.py R264-dev
    python signed_panel.py  # Zombi interpreter
R273b (107650) passed exact equality of all 50 triples, pinned S4,
snapshot and extended corroboration receipts. The three primary means
of R135 Phy and OF-Phy differ by .006893; including TF and BUSCO
widens the deficit to .044861. Only OB favorable vs OF-Phy, by .01989.
At minimum .352698 of weight would have to move from the least
favorable benchmarks toward OB for a tie. This is not a reason to
reweight the comparison. R265a submitted 107654. 259 tests passed.

R269 (107638): 6852974 native calls on 426636 cross-graph components;
6091 incomplete. 333123/333145 possible missing edges have a length
three witness; adding all yields 318/45 TP/FP across the three
distinct pair scorers, NOT a pooled performance measure. Requiring
two internally taxon-disjoint witnesses excluding endpoints +164/0
TF only. Native-only best optimistic effect +.001464; with unique
reciprocal evidence +.009515 optimistic vs +.000450 actual for all
reachable hypotheses (P declines). Proceed with R270 as planned.

### R270-1 and R276 | 09:02 UTC prospective

R270 within-root study, unchanged membership and no dropped calls.
For each R269 augmented block (unique, strong), distinguish reciprocal
seeds from open corners and from seeds with native-path support.
Use direct, common and contradictory HMM leaders (R235), density of
the other potential bipartite edges, fraction of available internal
paths and endpoint-taxon-disjoint paths. Compare support from >=0/6/8
of the R259 alternate species trees (retention of the entire binary
species split, not just the same LCA taxa). Retain selected cases alone
or with the native disjoint paths as a separate addition. Require exact
controls for native-only, seed-only and all additions. Bound inference
to species splits of <=600 incident vertices per component. R270
scores on QfO only, unchanged OB/Three by construction, do not claim a
five-endpoint inference rerun or a group-level difference.

R271: test every R169 passing unperturbed policy on the two existing
exposed small panels R034/R102 if any. Do not extrapolate protection
from eight marker omissions to untested transfer panels. R276: in a
separate factorial, the native two-disjoint-witness rule (one locked
pure tree rule, no additional hits), and best passing R270 choice by
mean not requiring marker repeats, plus the S, W, C and union_SCT
approaches, on all three datasets. Internal and cross-group evidence
remain distinct; recompute all endpoint counts. R169 required. Test
on exposed simulation panels if guards met. Cost and yeast limitations
stand; do not reopen WP. Upper scratch <2 GiB. R265p 107657 verifies
fixed code on R196c data, R275 107658 afterok.

    python signed_transfer.py pilot R265p-pilot
    python signed_yeast.py R275-ygob
    python signed_transfer.py i target-sha
    python signed_review.py target-sha
    python corner_policies.py qfo R270-qfo

### R265a and R277 | 09:05 UTC

R265a 107654: generated 20 cases, 10 paired histories, 24 species,
target sha256 b40e5eccd1ffedc1c6bda217bd42150660f17a6e1223b885b54ba5994514c787.
R270 submitted 107660; R265p awaits resources. R267 first 3 ordinary
projections completed and both divergent blocks abstained.

R277 prospective attribution for R266 failures. Quantify signal for
connecting taxa in the entire marker pool without the 200-marker cap.
Measure connected components using all significant search hits, all
families and each marker class. Test explicit coverage selection:
greedily choose hyperedges connecting the greatest number of distinct
taxon components, then prefer occupancy, median length, family order.
Try to build 3 source-disjoint spanning sets. Fill remaining capacity
from the full ranked list. Each source is a disjoint candidate family,
not necessarily independent in biological history. Compare to top-200
and full minimum cuts and check the three spanning sets imply min cut
>=3 if found. R278: only if a masked selection newly passes, repeat
the R267 conditional protocol for those new cases. No substitution of a
known tree or use of truth to form markers. Cost <100 MiB for evidence.

    python marker_budget.py R277-assess 6da55f4b810619f20faded4b23be1385c0f74726b5c790b2d747b068377c55d8

### R265p / R270 / R275 / R277 | 09:13 UTC

R265p 107657 verified the matched control and bridge. Signed split
active: -150 TP, -274 FP in this case, F1 +.00265 but recall -.01167.
R275 107658 reproduced the R199b yeast loss and ran the fixed R264
choice vs R138. Pillar precision .801773 -> .831408, F1 .875984 ->
.893243, recall .965335 -> .965014 (-.000322, bootstrap interval
[-.001454,+.000684]); insufficient for the preregistered positive
recall requirement. Not evidence of a significant loss. R265 is a
distinct prespecified test, not a way around this rejection. Jobs
107666..9 on target b40e5ecc; report via signed_review.py.

R270 107660: 202 QfO-only within-group interventions (other endpoints
invariant by construction). 50 retain P and F, none achieve R169.
Best protected, strong_0_plus_seed_dense +.001196 on the five-endpoint
mean. R276 (107670..2) combines this and native_control_separate
separately with the R272 external arms; R271 107673 measures the two
local effects and checks absence of large-copy intervention on the 105
previously examined simulations. Label clearly: no candidate has passed
R270 alone. Do not promote based on absence of action.

R277 107661: on the ordinary ten, even the full masked marker set is
only 83-148 families and has minimum cuts 22-36. All have 3 source
disjoint spanning sets. On the divergent ten, 739-951 masked markers,
but 2-8 components even uncapped, no admissible selection at any cap.
All ten have disconnected candidate-family incidence, nine disconnected
significant-hit graphs. R278 has no activations by design. Never supply
true relationships to fill these gaps.

    python corner_simulation.py R271-dev
    python combined_corners.py d R276-d

272 campaign tests pass, frozen01. CI 48 successful, 12 active/queued
for the two branches in latest API read (including bbc839c8 queued).

### R279-281 | prospective, 09:17 UTC

Of 16,842 OB residual FN, 14,078 cross species-overlapping groups.
R121 separated some nested groups but excluded candidates from split
sources and R084 used duplication location alone without outgroup
evidence. R279 estimates the ceiling conditioned on a whole-group
graft. Require actual taxon overlap; daughter B has LCA strictly below
A, has available matches to the local members of A *inside* that clade
and together at most 300 genes. A still has an external outgroup.
The LCA test is on all of B, not only the hit pair. For membership
endpoints, allow joining A/B. For pair endpoints, permit new pairs
only between B and A genes outside the B subtree. Compare all, any
local significant HMM match, both directions, and mutually preferred
outside-group competitors, using R135. This is per-relationship
optimism (zero FP, even conflicting grafts allowed), not attainable
performance. Also count equal-LCA and different-LCA misses separately.

R280 conditional: if summed ideal gains reach .010 (R169) test
whether a within-clade homolog scores higher with its local sister
than either with a native outgroup partner; retain explicit calls
only when supported by a prior pair. Distinguish isolated grafts vs
intact source exclusions, score margins, species and length support.
No change to protected pairs; no joining multiple times. R281 verify
by joint tree inference on eligible branches only if supported or
substantial unresolved potential within budget. Do not reopen R211
or condition on a named benchmark family. Primary R169 rules, prior
stress and transfer guards apply. Scratch budget 2 GiB before trees.

    python branch_ceiling.py d R279-d

### R242/243, R282-284 | 09:21 UTC

All R242 tree contexts verified. Summed per-block seconds (not wall,
CPU, or end-to-end time): QfO 35,248-35,711 per overlapping arm;
10,273-10,928 per disjoint arm, common blocks reused. 0 of 144
R243 conditions retain all P/F points. Among 6,919 overlapping-raw
QfO proposals, 4,524 lose one or more old calls; only 1,097 include
at least one new call and retain every old one. Disjoint-raw: 2,987
of 4,198. Disjoint_seq_intact_all +.004142 mean but OB P -.000858,
VGNC P -.000132 and TreeFam-A P -.001348. R245 107679..681 now
testing replication of WP, no O or D qualified; not a new challenger.
R279 107676..8 running.

R282 prospective: restricting competitors to disjoint sources can
exclude the best homolog; conversely globally selecting a winner
excludes even groups that do not share a single represented species.
Evaluate competition among all previously nominated profile partners
that contain the proposed *target taxon*. Measure the smaller relative
margin for each direction for each new direct tree pair. Include
unselected profiles and non-disjoint competitors, not only ranks
meeting the R242 threshold. Condition R243 intact disjoint calls
on the two directional gaps being positive, >=.10 or >=.20.
Require this of each call or the entire block. Apply uniform
eligibility and compare all proposals, at least half alignment
coverage, or repeated HMM leader support. Include corresponding
unfiltered R243 controls, require exact readback. No transitive
extensions. Record costs before considering advancing: a single active
branch must be plausible under R000 within a bounded fraction of the
R242 exploratory expense. No tuning on transfer results. R283 only
if R169 and active in exposed development simulations vs R133, then
R284 transfer and registered fresh histories only if supported.
Existing profiles only; additional disk budget 1 GiB.

    python joint_witness.py d R245-d
    python profile_rivals.py d R282-d

### R245/260/261/265/271/274/276/279/282 | 09:25 UTC

R245 screen byte-identical to R245p. R260 protected control exact.
Single species tree perturbations changed 0 OB, 0-2,003 Three and
511-1,166 QfO family outcomes at fixed unrooted gene trees; dF range
including control: Three [-.001723,0], SwissTrees [-.002122,0],
TreeFam-A [-.000966,+.001134], no VGNC or OB F1 change. R261
whole-family votes fail to improve; within-root consensus +.000041.
R282: QfO taxon competition flags 29,174 of 133,155 eligible raw,
27,846 of 124,973 excess and 26,134 of 137,376 consensus cross calls.
None of 57 policies incl. three controls protects P/F. Skip R283/284.

R265/274 107666..9,107684 passed: in 10 paired 24-taxon histories,
candidate vs R138 mean P/R/F +.021224/+.036043/+.039538, F1
+.018667 ordinary and +.060409 divergent. Active splits in 13/20.
However 4 ordinary cases lose recall and R275 fails its transfer
requirement. No promotion. R276 8/15 clear R169, strongest union_SCT+I
+.003103 vs R135 with no P/F loss. R271 107673: I added 12/9 TP/FP in
7/98 successful exposed trials, failed 3 strata; N not active; no
external rule could activate here. R276 with I rejected; N needs
positive intervention evidence, not interpretation of 0 changes as
proof of safety. Assess N independently in R267 conditionally.

R279 107676..8: among eligible misses 12,153 OB nested (includes
some sharing a candidate; not exclusive R135 scope), 7,131 have
an observed local HMM hit, 2,940 mutually preferred. Out-of-clade
targets +994 TreeFam-A (+339 preferred). R280 restrict to preferred
group pairs (3,142 OB, 7,153 Three, 14,414 QfO). Compare x (inside
anchor) to y (child) in both HMM directions, same position z outside
the child, native x-z pair; require evidence x->z and optionally y->z.
Compare only within-query score ratios. Ask for mutual preferred
directly, at least one preferred, or merely reciprocal local evidence
inside these group pairs. Compare lengths, .0/.1/.25 fractional
margins vs observed z, same species witnesses, two independent child
genes, exclusion of earlier split sources. Greedy disjoint whole
grafts in decreasing score support, stable ties; only explicit y-z
calls. R281 only if potential remains, compute on a bounded subset
chosen without access to reference labels.

    python branch_screen.py d R280-d

### R280 / R281a / R285 | 09:29 UTC

R280 107692-4: no beneficial result protecting precision. With all
indirect local pivots, 671 TP and 2,881 FP added on OB; 6/0 VGNC,
21/0 TF. Local score ordering alone cannot date a duplication.
R281a derives a pre-tree upper bound after the disjoint-pair
assignment. Arms: G as in R280 indirect and A on R279 preferred
contacts (sum of strongest outward score per gene in each direction,
geometric mean after normalization by source size; stable tie order).
The second does not require detectable hits to the native outgroup;
this hypothesis now rests on its placement in the joint tree.
Compute optimistic gain including all pairs of A/B in membership,
only outside-child direct calls in pair endpoints. R281 only for
arms with >=.010 summed gain across endpoint F1 (even if *all*
potential true positives, zero errors). Require actual inferred
gene trees, unchanged anchor and child groups, no loss of prior calls
and at least one cross-group tree call to the outside lineage. Check
also exact preservation of existing in-group pair sets, no contradictory
in-clade calls, and high direct support. Estimate <12 GiB scratch;
do not commit intermediate families. Standard R169 rules.

R285: determine whether N (R276) ever activates in the R267 conditional
panel, retaining all R267 controls. Score N alone and with the
previously assessed W output, reconstruct prior and target explicitly,
check incremental effects. No reevaluation of I, no optimizing on
R267. Require activation, no mean precision loss, positive mean recall
and F1 on every evaluable condition for N alone; retain the no
seed decrease >.005 and topology guards. If inactive or detrimental,
no deployment. W is a control, already fails its yeast guard.

    python branch_plan.py d R281a-d
    python large_corners.py R285-partial 6da55f4b810619f20faded4b23be1385c0f74726b5c790b2d747b068377c55d8

### R281a / R281 / R285 / R286 | 09:33 UTC

R281a 107698..700 ideal A +.003957 vs G +.001921 (summed endpoint
differences / five), only A advances. A: 1,718 OB, 3,871 Three and
7,001 QfO joint family proposals. R281 jobs 107701..703 running on
9/3/4 physical cores QfO/OB/Three, FAMSA, FastTree LG, R135 species
tree. Keep only biologically eligible explicit cross-source calls.
R286 implements R281a criteria with whole input blocks or none, every
affected group and all previous native relationships preserved. Cross
only from child to an outside lineage, require high confidence for at
least one or every retained call as separate controls; compare no
extra within-source calls and absence of any in-clade cross calls.
R285 107707 after both pending R268 audits.

    python branch_trees.py d R281-d
    python branch_audit.py d R286-d

R286 submitted after R281, jobs 107710/11/12 QfO/OB/Three. All 287
campaign tests passed frozen01. Free space 724 GiB, no deletion.
Latest CI: 49 successful, 13 queued/running, no failures.

### R287 / R288-291 | 09:40 UTC, prospective scope

R287: direct reconstruction from archived generating event TSVs and
recGeneTree XML, SHA verified against the complete parent truth.
Development and previously exposed validation histories only (105).
Cross-check the exact pair sets, original controls and R133 projections.
For true cross-species pairs report whether duplication occurred before
or after the pair's speciation on either path, distinguish terminal
and ancestral branches, identify surviving sister copies and losses in
the full native parent (distinguish from sampling masks). For negative
within-family pairs count representability of each copy in the other
end species after the ancestral duplication. Cross-family predicted
errors separate. Report stratified direct HMM sensitivity, membership,
native precision burden and recall, without changing scores or
optimizing on confirmation. Not treating all relationships as
independent observations. No new inference, <0.5 GiB.

R288: quantify a strictly opt-in fallback for otherwise failing initial
marker selection. Revisit previous exposed 8- and 16-tip marker failures
and controls and the R253 panel, not R137/R149/R151. R266 mask rule
unchanged (up to 200 initial ranked families with >=2 singleton taxa;
exclude all copies of every repeated species, require min hyperedge
cut >=3). R289: test the accuracy of masked markers against complete
history in old failures and counterfactual subsamples of previously
successful runs. Abstain if support insufficient. No true trees as
input; minimum .80 unrooted split recall per supported estimate,
report rooting discordance separately. R290: decide based on R268,
R288, R289 whether to test other sizes on independent histories; lock
hypothesis, selection, seeds before generation. R291: evaluate on
cases where the strict strategy actually failed, conditional accuracy
and coverage separately. Avoid extra labels or automatic deployment:
the R138 confirmation must remain valid for its intended scope.
Previously successful inference may not change. Do not claim a benefit
from an unactionable fallback. Preserve the species-tree input route.

    python history_strata.py R287-exposed
    python marker_reach.py R288-exposed

### R267/268/285/287/288 and R292-295 | 09:50 UTC

R267/268 independent readbacks verified. Original strict route: 20
failures. Masked route: 10 ordinary estimates, all pass (48-49 of 49
unrooted splits each); no tree in 10 divergent cases. Conditional
mean native F1 .942847. P +5673/504 TP/FP dP -.000154; W +4393/19,
dP +.000084. WP remains excluded. N 107707 alone: 84/0, active 4/10;
mean change +.000046 recall, +.000001 precision, +.000025 F1. This
does not satisfy R169 by itself. R287 107716 verified all 105 small
exposed histories (event logs, recGeneTree XML, full and sampled
reference pairs, e5c and R133). In divergent turnover Phy 33 of 35
added false pairs are across copies both retained in both endpoint
species before masking. R288 107719 includes R173b as well as R215
for all prior exposed 16-species exercises: 165 inputs, 34 strict
failures, 11 potentially rescued, one strict success lacking the masked
redundancy criterion. R289 submitted 107722/724-726 in 4 shards. Reuse
verified R267 views where already estimated; no outside species tree.

    python marker_topology.py R289-pi i

R292: lock C+N exactly (R276 +.002145), not W+N already disqualified
by the W component in YGOB. C is the lower-cost member at qualifying
gain: 4555 summed QfO family seconds for C2 versus H2 4965 plus
R248 12511 CPU seconds for S or multiple trees plus stability for
SCT. Not comparable to wall time. Verify the actual G edge table in
native files and reapply H/C intersection, intact-source selection,
mutual HMM leader calls from C2 trees, N two-disjoint native paths.
Require exact keys vs R272 and R276. R293: independently issue C + N
on exposed yeast without any reference during inference, bootstrap
pillar comparisons to R140 (20,000 draws by family, seed 61125);
require nondecreasing P/R/F1. C must activate. N is an internal call
rule not expected to alter pillars. R294: test the same locked C + N
on the larger exposed conditional cases, check N parity to R285;
require activation of both, no mean P loss and positive recall and F1
gains by condition and no individual F1 loss >.005. If both pass,
R295 lock additional histories before testing; if not retain negative
evidence. Do not reoptimize against yeast. No R138 change. Expected
<2 GiB additional. No extra large new inference on real panel.

    python consensus_corner.py d R292-d
    python consensus_transfer.py ygob R293-ygob
    python consensus_transfer.py partial R294-partial

### R292-296 | 10:00 UTC
107732-4 are the R292 checks: graph keys and weights read from actual
output; sharded MCL 22-282, 8 bins and 1/1/3 workers. R293/4 require
three exact R292 matches AND verify R255/R267 frozen inputs. Pass R294
the R253 manifest digest as final argument. Research suite 294 passed.

R296: R287 suggests an actionable issue with endpoint competitors.
Decompose all pair additions/removals on the same 105 exposed cases,
not R150/R152. Discriminate same-original-root calls (conditional
midpoint Phy), bridges and Seq core splits. Identify whether a true
alternative exists in each sampled taxon, whether within the source
or outside the recovered group, and whether HMM leaders support that
alternative, our issued pair, another paralog or neither. Include
bridge multiplicity and co-orthology structure. Reconcile all deltas
against R287. No labels for model fitting. Use R169/R000 before
trying any intervention; identify misclassification stage first.

    python copy_diagnosis.py R296-exposed

### R297-299 | 10:03 UTC, prospective
R296 job 107736. Suite 295 passed. Independently, R218b shows a gap
of 1,988 candidate TreeFam-A positives under H2 between the 300 cap
and the unrestricted intact-source upper. Test coverage in the expensive
tail separately, not just the known small fragments. R297: estimate
opportunity and input burden at >300..1,500 leaves, intact sources,
all caps on output merges kept at 300. No benchmark-family exclusions.
H2, C2, G2 and initial parent (only 1,001..1,500 in the latter,
smaller actual parents already in R010/036). Give separate upper
bounds for any relationship, and a restricted direct dual-HMM edge.
Require any-relationship mean F1 opportunity >=.002 across all five
before inference. This upper is *optimistic*, permitting all missing
positives between different sources without increasing FP; not a
claim of attainability. R298 for individually qualifying treatments:
same FAMSA v2.5.2 + FastTree and reconciliation as R223; collapse
identical ordered member sets before inference, reuse frozen guide,
never alter production trees. Retain compressed trees and per-family
resource reports. R299 evaluate strict within-source compatibility
vs local checks, controls on direct HMM support. Lock rule list before
R298 readback; only advance R169 passing add-ons, with independent
transfer and complete runtime required. No rollout by index or data
source. Additional disk estimate <2 GiB per dataset. No new dependencies.

    python tail_capacity.py d R297-d

### R298-300 | 10:06 UTC
R297 107737..739. Predeclare R299: candidate pair xy must be a
cross-source native call of a newly reconciled tree, preserving all
within-source calls and root identities at its endpoints (local), or
throughout the whole block (global). Retain all previous predictions
and reject whole >300-gene connected joins. Pool each enabled context
separately; additionally test their union and repeated (>=2 contexts)
evidence. Controls: all, high-confidence, direct top HMM match in at
least one direction, reciprocal, reciprocal margin >=10%. Alternatives
for duplicated families: if x prefers y' and y prefers x' then require
all four xy, x'y, xy', x'y' to be called by the same tree. Require a
closed preferred x'y' pair, then optionally require one direct vote,
decisive >=10% preferred-pair margins, high speciation confidence, or
within-species similarity of each nonpreferred copy to the preferred
copy at least as strong as its cross-species leader. The latter uses
the same HMM score units on the same query. Missing evidence is not
a vote. This closure is not R269 path completion: it suppresses
predictions, and cannot invent edges. R300 apply the identical filters
to R223 smaller intact families (all contexts independent of R298);
verify isolated controls vs R224. R169 thresholds unchanged. Record
all outcomes, also absent opportunities. R300 can run before R298
because the procedure and size domains are fixed before evaluation.

    python tail_trees.py d R298-d
    python tail_score.py d R299-d R298
    python tail_score.py d R300-d R223

### R289b / R292-4 / R296-300 / R301 prospectus | 10:14 UTC
Research suite 300 passed. R289b 107749 after R289, independent guide
readback, all attempted denominators retained. As specified for R289,
every supported mask including counterfactuals must reach .80 for
R290; no substitution on successes. R292 OB and Three exact; R293/4
107747/8 afterok. R296 107736 verified isolated changes in all R287
strata. In divergent turnover Phy, all 35 FP additions arose from joins
of two sources; 33 had true alternatives in BOTH endpoint species
outside the joined group, two in one. None had more than one copy
at the two endpoints within either source. In 25 instances neither
endpoint has a significant leader to the other species, 4 times only
a different valid ortholog is nominated, 2 unilateral direct and 4
mutual. Likewise 2,625 of 3,552 true join additions have no leader in
either direction. A blunt leader veto is biologically costly. Root
choice contributes +7 TP, -29 TP, -18 FP (here not +35 FP).

R297 107737..9 unrestricted optimistic mean gain for 301..1500:
G2 +.011731, H2 +.008652, C2 +.008638; dual leaders only +.001677,
+.000874, +.000870 respectively. Parent above 1000 +.000009. For
TreeFam-A, 1,988 missing positives (H/C) concentrated in five such
blocks (peak 786); 2,666 in G2 across 16. No positive OrthoBench
or Three opportunity here. R298 107750..2 (6/2/1 workers QfO/OB/Three)
then R299 107753..5. R300 107742..4. H2/C2/G2 only.

R301 diagnostic: can a competitor be *observed*, not merely known
from truth? In each R296 Phy join classify the existence of additional
candidate genes in each endpoint species from same-species best hits,
direct and family-pooled leaders, any primary significant HMM hit,
and neighboring groups found via those hits. Count how often the true
alternative would be included among observed candidates, and the rate
at which true joins also trigger. Do not infer orthology from the
known sister labels. Require identification of at least one true
alternative on half of the divergent-turnover FP before attempting
a novel score contrast. If too few are detectable, do not train a
classifier on such scarce data. No change to selection criteria.

    python marker_readback.py R289b-exposed
    python copy_availability.py R301-exposed

R292 verified 107732..4: both partitions, C2 and resulting tree roster,
all pair keys, assignments and endpoint scores match. C+N vs R135:
QfO +147,342 predictions (not all scoreable), VGNC +146 TP +0 FP,
Swiss unchanged, TreeFam-A +301 TP +4 FP. OB unchanged, Three +17/0.
Mean .826249 vs .824104. Development only. R293/4 queued.

### R293-5 / R300 / R301 / R302-304 | 10:19 UTC
R293 107747 C+N reproduces W's YGOB defect without W: five joins,
22 false pillar relationships, no TP. dP -.00003611 (paired 95%
-.00006246 to -.00001462), dF -.00001738. R294 107748 on the ten
eligible high-turnover R267 histories +3,669/2, dP +.0000748,
dR +.002064, dF +.001181, six active. Independent R295 contingent
on both: not triggered. No default, no tuning on yeast or confirmations.
R300 107742..4: all R224 control readbacks match, 5/110 point passes,
best +.001476 (previous C) and zero advance. R301 job 107758.

R302-304. Test a causal alternative to the protein length ratio proxy
in TRACE_strata. Predeclare every baseline and divergent history in
R034 development (10 paired seeds, no high-turnover cases here).
Censor only simulated sequence observations: within each taxon order
identifiers by a stable, seeded hash; censor one quarter (rounded to
nearest, halves upward), keeping half the residues (rounded up; left
vs right terminal segment by independent hash). Identical mask and
direction on the same genes between paired histories, no genes removed
or ground-truth change. This is a sensitivity test, not a realistic
prior over annotation errors or evidence about domain topology.
R302 lock parent, censored input manifests and gene membership. R303
full e5c censored and full R138 clean and censored CLI (Seq and Phy,
4 physical cores), reuse verified clean R034 e5c predictions. Require
hit equivalence among arms for same input and agreement of R138
clean counts with R133. Fresh output, failure accounting. Four shards
using split by seed, elapsed/CPU/max process RSS for diagnostics only.
R304 quantify R138 vs e5c, length censoring penalty and interaction
(also its change given divergence). Preserve every failure. Pairwise
changes by both, one, no truncated endpoints and hits, recall, precision,
false positives. Cluster differences by parent seed (20,000 bootstrap
draws, seed 61125, not independent pairs). Keep individual contrasts
and unconditional success counts; provide limits after abstentions.
Estimate <5 GiB new scratch, currently ~713 GiB free. Only trigger
a truncation-specific research proposal if recovery loses >=.005
F1 or >=.01 recall vs e5c in a censored condition, or if recall among
at least one affected endpoint decreases >=.05 vs uncensored R138.
Do not alter R138 or reuse the new confirmation reserve. Any ensuing
change must pass the same R169 gates, not fabricate accuracy on these
perturbations.

### R144/R159, R298-304, R305-7 prospective | 10:26 UTC
R144 QfO Seq completed. Job 107313 took 27,263.002 s wall, 154,729.272
CPU s, peak process-tree RSS 12,096,987,136 B. Accuracy only, 12 physical
cores, concurrent load; not matched. R159 107320 verified exact hit,
edge, group and pair projection (10,764,572 cross-species pairs, 310,151
groups with 223,389 observed singletons). All three endpoint scores
exact, six of eight ledger checks pass. Write full ledger only after
R143 and R139. R299 initial OB/Three launches 107754-5 omitted R298
as positional parent argument (IndexError, no scientific run); cancelled
only pending malformed 107753. Corrected 107761..3 Three, QfO afterok,
OB. Same inputs, no new trees or parameter changes.

R301 exposed job 107758. In divergent turnover, family-level leader
evidence alone could nominate at least one true alternative for 25/35
mistaken joins (direct significant hits only 2, same-species leaders 0).
External neighbors from primary hits in either direction and outward
leaders including the secondary search nominate both true alternatives
in 22. Of 22 pairs with external coverage of both endpoints only four
have a single neighboring group covering both. Conversely all 201/3,552
true additions with external coverage of both have a *shared* neighbor.
Thus 18 false additions vs zero true flagged by a split neighborhood;
this is hypothesis generation on four affected cases, not verification.

R302 107760 4,122 of 16,400 simulated observations censored in 20
matched inputs. R303 script imports e5c (cannot import stress_cli's
R138 layer, so isolated its known marker abstention class). All 40
archived control readbacks pass including one Phy abstention. R303
107765..8 (two simultaneous 4-core shards, last two afterok).
R302 SHA256 465ca2ffe5272cc531bdc9c8a36ed975f1b5e71c0adda245ae50c255b0593088

    python fragment_panel.py R302-dev
    python fragment_runs.py R303-pi i R302_SHA

R305-6: challenge a split-neighborhood veto as a correction to R138.
For each new cross-source pair in a recovered group, collect outside
neighbors of any of its genes via outgoing HMM leaders (H), incident
primary hits (D), or their union (U). Flag if two different outside
groups contain the endpoint taxa but no single neighbor contains both.
Evaluate the effect of vetoing an entire join when any, >=50%, or all
its new pairs are flagged; compare complementary-source joins only vs
all including shattered copies. Never undo prior relationships; keep
tree choice fixed. R305 on same 105 exposed cases, require exact R301
reproduction and track sensitivity to removing whole innovations.
R306 on the five real endpoints, require full R135 precision and F1
and no TP loss for a safety improvement; standalone release still needs
R169. R307 evaluate a positive extension, only if removing false joins
with no TP loss transfers beyond R301 or if the ceilings for exchanging
erroneous partners warrant the cost. Do not use yeast to tune the test.
Effort bound <1 GiB additional.

    python copy_mosaic.py R305-exposed
    python screen_mosaic.py d R306-d
### R289/b and R290/1 lock | 10:33 UTC
R289 107722/4/5/6 and R289b 107749 pass. Of 165 attempted cases, 131
strict estimates completed, masking eligible for 11 of the other 34.
All 11 recovered trees meet .80 (mean .976738; min .846154), as do
130 counterfactual trees (mean .987219, min .80, seven declines vs
strict). Do not replace any original success. Of 23 remaining failures
10 occur in the severe 52-taxon cases.

R290 predeclare two independent stress cohorts: 32 taxa 73262301..10;
64 taxa 73262401..10. Same R251 turnover rates 20,16, shared history
within seed, ordinary and divergent conditions. R291: run frozen Seq,
then frozen Phy as-is. ONLY for existing marker failure, use fixed
R266 masked-ranking rule (all repeated taxa excluded per family, up
to 200 markers, at least 2 taxa per marker, minimum cut >=3);
if insufficient support keep the failure. No rescue via known trees.
Keep all 40 attempts in successful-run proportions. Report native
tree splits, rooted clades and paired orthology against Seq for
strict and rescued cases separately. For rescue require every used
tree recovers >=.80 of true unrooted splits and no reduction of
mean precision or F1 vs Seq within each supported size and condition,
without pooling away failures. A supported stratum requires at least
one rescue; an empty stratum is unknown. Require coverage gains at
both sizes to advance beyond a stratum-specific proof of concept.
Report paired resampling over histories; do not interpret imprecise
strata as demonstrating noninferiority. This is a stress evaluation,
not new R138 confirmation or a proposed change to the frozen release.
No tuning of rules or replacements of difficult cases. Estimate
<8 GiB total relative to ~704 GiB free.

    python marker_panel.py {32,64}
### R290/R303-7 | 10:37 UTC
R290 107779/80 independent simulation. R303-p0 readback independently
verified; R304 107784 queued afterok all. R305 107773 same 105
attempted cases, 98 completed. H and D outside-opposition any-veto
rules detect different false merges: remove 9 or 16 FP and 0 TP.
Union flags 25/35 false additions with zero correct loss (2 joins).
R306 107774..6: fails transfer. U_complement_any undoes 4 false
TreeFam-A but 52 true TreeFam-A, 128 OB, 96 Three and 3 VGNC. Even
U_complement_half loses 22 Three and 3 TreeFam-A for 0 FP.
Of 18 rules 5 clear the point gate with ZERO improvement; no default.
R307 first bound exchanging partners with neighboring families. Permit
removing every erroneous call in an any-veto without losing a single
correct relationship. Also grant every previously missed eligible
relationship between the affected component and any of its observed
outside groups (no disjointness, direction, copy number, occupancy or
one-to-one constraints). Also compute the looser anywhere bound.
Either score is only an optimistic ceiling, not a proposal. If even
the observed-neighbor ceiling cannot clear R169, do not implement a
swap for these veto channels. <0.1 GiB, no new search.
307 tests pass under frozen01. R307 jobs 107785..7 after queue.
    python mosaic_capacity.py d R307-d
    python fragment_report.py R304-dev R302_SHA  # e5c environment
### R290-1 / R298-9 / R307 and R308 | 10:45 UTC

R290 x32 107779 complete, SHA256 target 0344145dcc76ad2cf54e634104cb78b873eefc7711a827bd2a41e1f16cb2e3a5.
All 20 verified. R291 first standalone preflight caught a legacy
marker_topology import shadow; corrected import order and tested
in a clean process. Exposed control 73262101 reproduced the 90
marker choice (min cut 26), all native outputs, 48/49 tree splits.
R291 x32p0..3: 107796,107797,107799,107800, last two afterok.
R291b: independently reread entire panel, verify native files and
hashes and rederive contrasts and attempted denominators per R290.

    python marker_confirm.py 32 index TARGET_SHA  # index=0..3
R298 107750..2 complete; 83 distinct larger QfO trees. R299 107761..3
61/110 point passes, none improved at unchanged precision. Largest
dMean +.002818 from local_G2_all gained 141/5 TP/FP VGNC and
635/190 TreeFam-A, dP -.000221 and -.006786. Caution: per-arm sums
reuse overlapping trees and are neither CPU nor wall times.

R307 107785..7 optimistic neighbor bounds H +.008805, D +.006589,
U +.006597. H grants every one of the 1867 available true TF pairs
and every one of the 34 possible removed errors. R308: require exact
two-source rescinding with distinct outside partners for the two
sides, both observed by the same channel as opposition and disjoint
from the recipient while carrying a species from the other source.
Test also the relaxation dropping species restrictions. Solve
assignment per benchmark stratum to maximize newly creditable
true relationships with no source or outside partner used twice.
Optimistic: grant *all* R307 false-positive removals, free choice
not to switch, no true losses, no false additions, permit a group
used as a target to also offer sources, different assignments in
each stratum, no obligation to take the other half of an exchange
when a partial matching scores better. Only if an admissible bound
reaches .002 mean consider scoring the actual proposals. Output
small summaries only. Never expose reference labels to inference.
### R139/R160/R175/R291/R304/R308 | 10:52 UTC

R139 107284 full matched production QfO-Phy completed (30282.201 s,
407989.803 CPU s, 16489807872 bytes peak task, 16795357184 peak
summed RSS); other busy logical CPU equivalents 165.9, no escapes
or OOM. Single shared-host run, not a speedup estimate. R160 107323
verified 24,295 trees and alignments, 6,852,974 pairs, 985,400
cross-family; all seven finished arms pass R222 including upstream,
scores, resources and launch. python functional_contrast.py link:
R175_identity exact normalized pair bytes against ALL three previous
functional scores per mode (10,764,572 Seq, 6,852,974 Phy). No need
to resample or repeat the external evaluation. R143/R160 pending.
R290 x64 107780 SHA256 91584c527191d8487fa62c135996f0ffd232db190649e5f786956710f7e33641;
all 20 input sets verified. R291 107816/817/819/820, R291b 107822.

    python marker_confirm.py 64 index TARGET_SHA
    python marker_contrast.py R291b-stress X32_SHA X64_SHA

R303 107765..8 all 160 attempts, 4 matched marker abstentions on
the same divergent history. R304 107784 all input, hit, prediction
and score readbacks pass. In divergence, recall of relationships
touching a shortened observation falls .140538 Seq and .209886 Phy
(9 completed Phy seed pairs, 95% paired bootstrap -.24904 to -.17083;
worst-case missingness bounds still exceed the .05 trigger). Primary
direct-hit recall falls .172832; Phy recall of intact endpoints
falls .045907 despite *unchanged* primary direct-hit recall. R138
improves over censored e5c in divergent histories by +.15231 Seq
and +.10769 Phy recall. Distinguish those two estimands. Compact
R304_scores and intervals retained, full seedwise linear contrasts
in paired.tsv under REC with checksum, regenerated from scores.
R308 107802..4: H/D/U disjoint best upper +.0003752, despite
granting every possible R307 FP correction. Unconstrained relaxation
+.002185 permits overlap and different assignments in each stratum;
does not license a swap. No deployment. 312 research tests pass.

### R309/R310/R311 preregistration

How much terminal truncation damage is consistent with the .75
Phy/.50 Seq length ratio filter rather than missing evidence?
For R303 clean and censored, reproduce exact initial search hits
and supplement via production missing-taxon search on unmodified
e5c sequence groups. Distinguish never-predicted from lost calls
and separate same-end vs opposite terminal pairs. Measure hit and
leader presence in either direction at both endpoint and whole-group
level for species-disjoint fragments. Check whether an otherwise
high-margin reciprocal or uncontested HMM leader between *final*
groups fails the length filter. This is a post-selection opportunity,
not a causal attribution to any one filter. R310 repeat the bounds
on R135 and original R201 leader records, original endpoints.
R311 only if exposure supports rescue: test terminal HMM alignment
coverage on support between disjoint groups, including backward
evidence against the shorter family. Do not increase sensitivity by
simply treating a single shared internal domain as orthology. Use
no synthetic masks or annotations in decisions. R169 for release;
within simulations require nonnegative mean precision and F1 in
every mode/context/condition considered for advancement, and
>=.02 recall on censored divergent affected pairs. Results only in
research until independent tests. Budget <1 GiB for diagnostics.
### R309 first audit | 10:57 UTC
R309 107829 stopped on an overstrict reader assertion. Of 38
completed Phy results, baseline_20261108 censored contains 9 native
cross-root calls among 2,854. This is the R176 case; the assertion
is valid only for Seq. All 38 native call sets already match R304.
No changes to the calls, scores or input. Preserve the driver at this
commit for real R310 (107830..2). R309b correct only this assertion
and record observed cross-root calls; rerun diagnostic all 20 pairs.
Use --family_recovery evidence, not membership closure, for Phy.

    python fragment_space.py dev R309-dev  # failed on cross-root assertion
    python fragment_space.py d R310-d
### R309b / R310 and R311-313 design | 11:00 UTC

R309b 107836 corrected diagnostic. In 9 matched divergent Phy cases
of 1,976 clean-correct relationships absent after shortening ONE
endpoint, 1,950 span disjoint groups, 178 retain direct support;
596 have a cross-group HMM leader; 591 have an uncontested or mutual
high-margin leader but none *passing* the length filter; 1,820 are
adjacent to a possible family profile. Of 281 losses after keeping
opposite segments none has a direct hit, but 56 have group-level
support. Intact loss also substantial, 115/768 length-only at link
level. In Seq 0/1,459 of the one-truncated losses fit the length-only
class. No assertion that relaxing the threshold recovers all of these.
R310 107830..2 after R135, with no protection of split sources yet:
564 Phy relationships with only the length filter unsatisfied (upper
+.004919 max mean if each individually free to join); 190 for mutual,
+.001216 only. Seq just 186 for +.002083; 19 for mutual. Nomination
beyond leaders needed. R309b_space and R310_space. Jobs verified.

    python fragment_space.py dev R309b-dev

R311: run in clean and censored dev under both modes (including all
matched successes) before expensive real testing. Rebuild weighted
HMMs of observed groups with at least two species per R227b. Anchor
families using up to two representative queries plus all singletons;
nominate nonself families by HMM leaders and spaced, reduced-alphabet
consensus words (collinear hits preferred). Select outside models
with shorter:longer ratio between 1/3 and .90. Keep overlapping
rivals for specificity. Test unlimited band vs 64 path scores;
measure known-residue support on the shorter observation and whether
a match is also near a terminus of the longer. Reciprocate with
a single-sequence profile HMM vs consensus (corroboration, not
independent significance). Verify path scores and deterministic
coordinates, no mask visible to proposals. E-values are heuristics.
R312: test one-hop disjoint family joins, preferably corroborated by
both directions and without close competitors, including simple
length-only control and no-terminal ablation. Preserve every native
prior call, including R176. Keep R309 and R169 criteria unchanged.
R313: for simulation-qualified rules only, real transfer and cost.
Store supporting compact criteria, avoid large full matrices. Budget
<2 GiB new storage in development, ~694 GiB free. No tuned references.
### R281 / R286 finish | 11:02 UTC
R281 107701..3, 7001/1718/3871 QfO/OB/Three trees. R286
107710..12 0/12 point passes, best exact_open_all dMean -.003357
precision losses OB and VGNC, min dP -.04773. No release. R309b
and R310 finalized; 314 tests under R138 pass. No changes to R138.
### R312 finite contrasts before call scoring | 11:05 UTC
R311 107844. One-hop disjoint joins between final roots. Compare
existing leaders before/after removal of the ratio filter (requiring
1/3..0.9 ratio for the rescue) with containment-based proposals.
Use 24-residue minimum for profile queries, up to four HMM leaders
in either direction and four collinear reduced-word matches; do not
allow training labels to nominate. Coverage = known match states /
shorter length; terminal = <=.10 of longer length unaligned at the
nearest end; corroboration requires reverse local evidence touching
the same end, not necessarily the same path. Calibrate with current
E-value parameters, not assumed actual tail probabilities.
Prespecify simple, general or leader-supported joins; baseline .50
coverage; two-way .50 or .70 coverage, with/without terminal veto;
contrast full vs banded threshold, database and per-species search
size, and .15 margin against alternative groups. Exclude ties. Pick
the strongest representative for a given root pair by local score
over sqrt(shorter length). Both roots must be each other's preferred
distinct partner. Consider rivals across all vs disjoint roots; do
not merge transitively. Score predictions as prior native calls
union all cross pairs for each accepted disjoint join. Keep all
case-level scores in scratch, compact summaries in Git. Require
nonnegative mean P/F1 in every cell within a mode including clean
controls and +.02 on affected recall in censored divergent histories.
No post-hoc dropping conditions/arms, no modification of the CLI.
### R311/2 runtime and R314-317 lock | 11:10 UTC
R311 107844; R312 107850 strict afterok. Native unbanded span
and reverse measured against a known terminal substring, test
rank ties, duplicates, no transitivity and every guard. The first
two exposed simulated histories yielded the expected complete 352
records each in preflight; no policy metrics inspected.

    python terminal_evidence.py R311-dev
    python terminal_screen.py R312-dev

R314: Seq. R263 signed relaxation explicitly admits placements of
ambiguous copies, and some exposed duplications lose true calls. A
distinct direct test uses complete assignments only (R202 parallel
components, 5% gap, 10 shared taxa, >=5 coherent leader votes and
>=60% majority on the rest, no unplaced genes) with the unmodified
R186 winner_0.75_any. Both chosen by the original R202 and R186
criteria on the principal benchmarks, not yeast. Automatic selection
is disallowed for all previously failed policies. No changes to
either constituent. Only allow splitting of sources not touched by
a bridge. R314 2x2 factorial including exact R135, R186, R202
controls and **one** combination. No new tuning. Require R169 Seq
(+.002 and point gates), improve mean vs R186 alone, no loss of
known TP on any endpoint vs R186 and positive mean recall vs R135.

R315 conditional on this: replay all exposed R265 histories, confirm
control and bridge exactly, check complete-component policy active.
R316 only after R315: fresh held-out larger simulation challenge,
lock size and seeds before generation, require transfer vs R138
with nonnegative P/R/F1 in each turnover condition and evidence
of both split and bridge action. R317 only after passing R316:
report YGOB with no retuning, require positive recall, nondecreasing
precision and F1, still exploratory. A failure on any of these
is a rejection. No use of YGOB for choosing settings or policies.
No release unless separate cost and untouched confirmation pass.
Budget <1 GiB through R315. Remaining 695 GiB approx.

### R314/5 measured; R316 lock | 11:18 UTC

R314 107853..55: exact controls, R135 .751222684, R186 .757445392,
combined .758214227 (rank 6.8 vs R135 7.2; primary .726973475).
All five P nonnegative vs control, historical and selected; min
dF1 vs selected +.001654. Zero additional TP lost to splits vs
R186. Mean dR +.011005, entirely from the bridge. R315 107863:
all exposed R265 controls and bridge scores reproduced; split in
5/10 turnover histories, none in divergent turnover. Removed
14087 FP **and 1240 TP**. dP/dR/dF1 vs R138 mean turnover
+.02518/+.00555/+.01904; divergent +.01618/+.06410/+.06034.
This is mean protection not a guarantee of no per-history harm.

    python complete_bridge.py d R314-d
    python complete_bridge.py report
    python complete_stress.py R315-stress
    python other_reports.py R315 summary scores --datasets stress

R316a/b: 40 taxa seeds 73262501..10, unused in existing manifests,
10 paired histories as R265 (dup 20 loss 16) turnover and divergent
turnover. Four 4-core shards, compare the single unchanged R314 to
fresh R138 Seq, plus R186 attribution only. All paired cases required.
No adjustment after opening the panel. Both mechanisms must activate
at least once, require nonnegative mean P/R/F1 per condition, document
any individual regressions with paired intervals and split-only cost
vs bridge. Substantial systematic precision loss or vanishing
generalization blocks promotion even if the point gate passes.
R317 conditional only. ~685 GiB free at lock, budget 5 GiB. No
scientific results reused from other histories or offsetting gates.

    python complete_panel.py  # Zombi environment

### R316 path issue, R316p replay and R318/319 design | 11:24 UTC

107867 failed in Zombi S: its internal path substitution also
changed the parent directory complete_stress to pruned_stress.
No hypothesis or seed change; failed work retained. 107869 new
path copy40 with same generation parameters and registered seeds.
Replay 107872 compares the actual serialized production partition
vs. component-order reconstruction and explicit sets of cross-taxon
pairs. All 40 comparisons across R265 match, including exact R315
partitions, added and removed pairs. No retuning. Conditional analysis
R316 must pass all replay checks. No averaging across incomplete cases.

    python complete_transfer.py pilot
    python other_reports.py R316p checks --datasets pilot

R318: Is there informative evidence of a duplication **older** than
the putative speciation? Unlike R014 (leader opposition), R029 (any
third species), R235 (new tree proposals only) and R269 (incomplete
species-split rectangles), restrict to taxa t outside LCA(a,b) on
the unchanged inferred tree and look for a second copy with its own
reciprocal cross-species match. For a,b identify reciprocal x in
outgroup taxon t for a, y in t for b. If x=y, it supports the track.
If distinct, test x<->b' and/or y<->a' reciprocals (at least three
mutual edges to declare a double track). Count distinct occupied
attachment nodes along the outgroup path; never equate repeated
taxa within a clade with independent roots. Ties, missing outgroups,
and unobserved alternatives are not opposition. Compare within-group
or within-parent free-copy reciprocal candidates, plus previously
inferred native pairs. Record TP, FP, unknowns, possible ceiling
separately for each family-weighted endpoint, and track all prior
calls. Do not hardcode any family, taxon, condition, or benchmark.

R319 conditional: paired adjustments with fixed commitments. Assess
gains and harms separately, require nonnegative point P, R and F1 on
each native endpoint, full R169 improvement for advance, no ambiguous
cross-family joins. Focus on the two hypotheses: two distinct tracks
(a,b) at one or more attachment nodes veto a prediction, and shared
outgroup corroboration permits recovering missing calls to reciprocal
copies. Compare mild (unique) vs strong (5% margin), one vs two distinct
attachment nodes. Require no supporting node for a veto and no opposing
track for a repair. Record paired loss risk even if compensated. Test
contribution first on QfO; runs here explicitly developmental; no rank
based on an incomplete substitution. Stronger evidence of performance
must clear independent validation. <2 GiB new storage, <24 GiB RAM.

### R311/312 measured; R313 transfer | 11:30 UTC

107844: 78 matched observations. 107850 88 policies per mode;
50 Seq pass the four development strata and +.02 affected recall
in censored divergent. all_general_base_best 602 TP added, 0 FP,
543 incident on censored proteins, +.04235 mean affected recall.
All 88 Phy fail. E.g. disjoint_general_base_best adds 1032 TP, 3 FP
in censored divergent and loses .000127 P. Only two controls protect
all strata, best affected dR +.00929. No Phy rerun, no loosening.
R312-dev/scores.tsv 6864 rows retained locally under file checksum.
R313 (107880..82) R233-verified weighted library on **Seq** R135
groups. Rebuild all cross-species pairs from group file by official
protocol (no native list saved in sequence-only archive). Test every
passing Seq rule. Do not choose on simulation effects after transfer.
Exact benchmark scoring, trace evidence, all timing stages and
resources separate from the production timing panel. ~654 GiB free.
328 tests with frozen01 plus new R316b test; R313 profile/closure
integration also tested using weight01. R318 107885 QfO.

    python other_reports.py R311 counts --datasets dev
    python other_reports.py R312 screen summary --datasets dev
    python terminal_real.py D R313-D  # weight01
    python track_evidence.py qfo R318-qfo
    python complete_transfer.py INDEX TARGET_SHA  # frozen01, 4 cores
    python complete_review.py R316b-stress TARGET_SHA
R318 107885, 11:31 UTC: reconstruct 6852974 native, 255079
within-root missing reciprocal and 39808 free-copy offers. At
unique reciprocal margin a single outgroup node without opposition
supports 248/0 VGNC, 1/5 SwissTrees, 293/54 TF TP/FP within and
105/0, 0/0, 43/6 free-copy. Native single-node opposition labels
71/2 VGNC, 84/0 SwissTrees, 463/34 TF. Complete parallelism cuts
this to 9/2, 12/0, 67/6: no direct safe veto. R319 assess locked
two and one node, each side paired (include repair-only and
veto-only), full and partial opposition. Tally an explicit perfect
screen ceiling retaining every TP. No production changes.
### R319 decision; R320 prospective | 11:34 UTC

107891: 44 fixed rules over QfO. Only strong_2_free_retain
preserves P/R/F1 on each, +.0000041 contribution holding nonpair
scores unchanged. Best unconstrained unique_1_both_retain would give
+.002553, min dP -.003887, min dF1 -.001411. Even the impossible
error-free membership-unconstrained union of eligible TP and FP
actions at a single setting would yield only +.0030444. No advance.

    python track_decisions.py qfo R319-qfo
    python other_reports.py R319 scores summary --datasets qfo

R320 opportunity: previous R080/081 used mutual greedy bottom-up
matches, R167/168 bounded entire orthogroup placement, R318 reciprocal
leaders only. Ask how much joint one-to-one allocation of individual
copies in a pair of species could achieve when retaining incumbent
orthologs. Do not presume there should be only one copy per taxon.
Restrict new calls to free gene / partner-taxon slots, not genes
with no assignments at all. Measure the loss due to this restriction.
Within the same R135 root, within the original pre-refinement parent
but isolated in R135, or elsewhere in that original parent, quantify
for each QfO endpoint an upper limit from oracle matches. Count missed
truth with evidence from one vs both directions vs mutually unique
leaders, retain exact denominators. Match independently per reference
family if needed; never use the oracle to construct actual predictions.
Measure block size and coverage before specifying an actual assignment
rule; no use of labels to identify or score candidate families.
Conditional R321..: if a combined upper bound exceeds .002, compare
a joint HMM score assignment with runner-up computed by forbidding
each selected edge and resolving the entire assignment vs a single
local winner. Require R169 plus no native recall regression, species-
split and membership coherence and separate real transfer. ~610 GiB
free, reserve <1 GiB evidence for this bound.
### R316ar target, R320 limits, R321..4 prospective | 11:38 UTC

107869 verified 20 cases. 40-taxon target SHA256
e170b496a85687566a8f02e0bb024159b298e8c14ce6dda0fd285ad0391f995b.
R316 107908/9 then 107914/15; R316b 107916 afterok all four
(scheduler dependency corrected while pending). No scoring until
a full shard. R143 nearing end; R179A05 in progress.

R320 107901: 949 VGNC slots both endpoints free out of 1239 within
root or parent, 855 direct offers, all 855 simultaneously possible,
only 555 unique reciprocal. TF 9954/12152 vacant, 5623 directed,
2297 possible vs 1250 via reciprocal. SwissTrees 20/163 vacant, 13
direct, 10 possible. Mean F1 ceiling contribution +.013158 with
error-free assignment, +.012464 requiring two directions, +.007680
requiring reciprocal winners. No breach of current native calls.
Other datasets held unchanged. Important: even perfect performance
here cannot reach .85.

    python allocation_bound.py qfo R320-qfo
    python other_reports.py R320 limits blocks --datasets qfo

R321: label-blind joint allocation by species-pair slots in the
entire feasible graph, not independent per input family. Keep
all incumbent calls. Compare geometric mean of positive bilateral
length-normalized HMM scores vs geometric mean of each direction's
fraction of the best eligible HMM hit (including occupied slots in
the denominators). Partition the assignment graph into connected
components of competing slots. Optional unmatched vertices (zero
weight); no extrapolation to uninformed genes. Abstain when a
connected side contains >128 genes. Compute alternative solutions
forbidding individual edges, require positive loss above numerical
noise. Verify small examples against enumeration. R324 evaluation:
compare all positive margins, >=.05, >=.15 and >=.30 relative
to edge weight. All, strong two-sided local leader coverage
(each direction >=.85), reciprocal, and reciprocal with >=5% gap;
each with and without thread of a shared R318 outgroup node (no
opposing track). Diagnostic within-root / free / all scopes. Do not
post-select edges from a different assignment or reassign prior
slots. Compare independently to Phy controls. Require no P/R/F1
loss per QfO endpoint before considering whole membership recovery;
do not report complete rank from this native-only comparison.
Storage <2 GiB new, RAM <28 GiB.

R322/3: efficiency investigation independent of R321. First pair of
4-species timings, prior / R138: 104.156 / 118.786 s Seq (+14.0%),
1231.149 / 1385.914 s Phy (+12.6%). CPU +2.93% and -1.81%.
Phy tree phase +163.4 s elapsed **despite** less CPU. Additional
missing-taxon search +13.046 Seq, +14.662 Phy, downstream family
recovery .432/.453 s. Distinguish cold JIT from repeated costs on
the same original Seq checkpoint. Profile representative gather,
target index, nominations and score (including calibration) by stage.
No additional concurrent 32-core timing panels; small-core developer
measurements not substitutes for the requested resource-matched panel.
Exact improvements only, do not disturb the frozen R138 test.
### Scientific confirmation complete, 11:50 UTC

R143 107317 8-core accuracy-only 19377.577304 s; R160 107322:
18,458 gene trees, 1,371,003 native pairs, 148,136 orthogroups,
101,469 singleton groups (counted directly). 6361 TP, 991 FN, no
scored FP. R222 read every CLI execution and verified all 8 outcomes
and cross-mode identities of proteomes, search and graph on all four
datasets. R159 and R160 now complete. R175 confirmed QfO submission
bytes and functional projections. These validate the candidate,
not the attribution of individual rules. Transfer is mixed; in
particular YGOB Phy precision did not meet strict non-decrease. No
change of default. R179 timing remains pending and limits claims.
R138 settings at 4b585005 (BEST_CONFIG.json before this status update).
Fresh scientific checks and the production build remain pinned to R138.
The reporting correction in b7f43073 is not in this freeze; use the
direct counts in R222 instead of cli_singletons in R138 telemetry.

    python confirmation_ledger.py

### R321 / R324 and R325 prospective

R321 107927: 7,947,536 directed-supported distinct pairs,
5,589,499 bilateral, 456246 components, 359 skipped large blocks
(1200891 edges). Of 837187 relative assignments with nonzero gap
410574 not mutually unique. R324 107929: 11/192 protect all three
P/R/F1, all within-group. Unfiltered relative +.007154 conditional
contribution, 535/26 VGNC, 7/6 Swiss, 1636/548 TreeFam-A added
TP/FP. dP -.001131/-.010329/-.018807. Best protected relative
.05 reciprocal outgroup inside adds 58006 pairs incl 113/0, 0/0,
195/8, +.001291 on the five-endpoint mean. No qualification alone.

    python slot_assignment.py qfo R321-qfo
    python slot_screen.py qfo R324-qfo

R325: A is that single locked protected within-group proposal. N
native_control_separate from R270 (taxon-disjoint native paths,
not the rejected I). T is R210 which had transfer harm; only a control
and source for a stricter H guard requiring one unopposed reciprocal
outgroup anchor above the focal speciation. Compare A x N x (off,T,H);
retain only A+N+H for mechanistic transfer if +.002 with no P/R/F1
loss. Original root groups invariant; no borrowing gains from W/M/C.
Validate all three singletons vs original tests. R138 remains frozen.

### R322/323 exact incremental cost and R326-7 tests

107923 4 CPUs 15.44 s including first Numba use; 6.17/4.91 thereafter.
Gather 6.986 s first vs .047/.048. R323 107928 fresh caches and
processes, primary JIT system initialization via one primary kernel,
one 3x3 Latin square. Each child runs cold plus 2 warm searches.
Identical R322 fingerprint across 27 repetitions (representative IDs,
masks, candidate arrays, significant hit IDs and normalized scores).
Cold median search 12.080 original, 6.837 memoryview, 7.123 JIT
element loop. Gather stage 5.504/.046/.724 s. Warm memoryview
.025-.059 s, original .020-.041 s. Tiny warm cost possible. Prefer
memoryview copying into one contiguous owned buffer, no compiles and
no list of slices. No claims about total runtime. R326 107933..5
unit/integration/NOJIT of native gather01. R327 107938..40 check
real secondary hit and score equality to R053. No changes to the
frozen candidate; standalone acceleration only, not in R179.
App base 777e13cb; gather01 isolated build differs in secondary.py
and the unexecuted optional CUDA binary. Follow R138 build instructions.

    python cold_recovery.py ob4 R322-ob4
    python gather_compare.py R323-ob4
    python check_missing.py d R327-d

### R325-8 | 11:58 UTC

R325 107949. ANH gains .001979642 with nonnegative dP,R,F1 on
three QfO tests. This is below .002. Unguarded ANT .002825180,
but T already failed transfer. Reject, no confirmation for either.
R326 107933..5: 2631 unit (2 skips), 24 integration and 147
JIT-disabled passes, combined unit+integration 6652/7503 statements,
6917 with JIT disabled. R327 OB, Three readback complete. Independently
verified raw R325 outcomes by union of native and candidate pairs.

R328 prospective. R320 inside current groups, TreeFam-A 667
bilateral, 486 independent one-to-one optimal. Test units of copies
within a species sharing identical, nonempty native partner sets
across the same resolved species split. Crucially, this is NOT
R269 path transitivity or R194 alignment agreement. Collapse only
same-root same-taxon copies at a given split, use a separate slot
for each partner taxon and require vacant slots. Recompute assignment
using the R321 margin test with maximum or copy-balanced directional
HMM evidence. Expand identified slot pairs; label direct hits,
support in third species and older pre-split tracks; retain the
original copy-level control. No change to root groups. Determine
whether extra exposure warrants R329. No use of annotations in
generation. Estimate <1 GiB new files (601 GiB free), 16 GiB RAM.
R328 107962, no benchmark outcomes accessed. 402344 bilateral
unique internal proposals, 329652 class pairs; 48223 multi-copy
class pairs with a preferred matching in one or both models.
337805 distinct potential calls including 86956 with less than
bilateral HMM support. R329 prospective: max/balanced x exclusion
0+, .05, .15 x require every voted class to have one/two witness
taxa (singleton members unaffected) x accept bilateral only/also
inheritance x all/one reciprocal anchor/outgroup/anchor and
outgroup (opposing pre-split evidence vetoes outgroup support
at block level). Score 96 total, plus direct/inherited diagnostic.
Cross-check explicit sets for controls and advances. R169 plus
nonnegative dR required separately for each endpoint. Unchanged
membership. Marginal contribution to 5-test macro mean; not using
a QfO-only rank. Verify tests for absent evidence, missing sibling
scores, unresolved cuts, relabeling and abstention.

    python internal_transfer.py qfo R325-qfo
    python copy_slots.py qfo R328-qfo
    python copy_screen.py qfo R329-qfo

### R316b, R326/327 and R329 | 12:05 UTC

R316b 107916 (10 seeds, 20 histories), registered results:
turnover dP +.016299/dR -.000202/dF1 +.011721. dR 95% paired
interval [-.001851,+.001513], point rule fails, not evidence that
the mean is strictly negative. Four recall losses and two wins, worst
-.005411. Split alone vs bridge mean dR -.001416, 4 declines,
no increases, 1353 TP lost in return for 36642 FP removed. Divergent
turnover dP +.014145/dR +.030717/dF1 +.040830; no declines; one
split removes 176 FP, zero TP. No selection against these data,
do not start R317. Conditional R317 script retained and gate tested.

R326 and R327 source checks passed, published application commit
c2672a68c50b7d07add0b1c81f9e129ab24c950d. Matched secondary
candidate totals across all three proteome sets; each emitted score
checked, novel hit arrays bit-identical, no inferred claim of
all intermediate candidate identities from totals. 18865927 tested,
748755 significant (609972 novel). Only isolated timing in R323,
not attributing that gain to frozen R138. R326_jobs GNU time parse
from logs; R326_tests JUnit elapsed excludes driver overhead.

    python gather_audit.py

R329 107966. The union of 250849 direct class calls yields
VGNC +185/3, SwissTrees +6/7, TreeFam-A +518/102 TP/FP. 86956
additional non-bilateral yield +0/0, +1/0, +56/16. 0/96 protect
all native points. Even the largest dMean +.002442 loses SwissTrees
precision .005677 and F1 .001330. No deployment. 349 research tests
passed in frozen01. Timing A05 running, marker transfer 6/8 shards.

### R330 | 12:08 UTC, comparator error decomposition

Hypothesis: the relative deficit is concentrated at different stages
than the largest raw FN counts. Before another inference change, use
the matched OrthoFinder3 v3.1.5 predictions solely as a paired
diagnostic. OF-Seq is the MCL checkpoint, OF-Phy the reported groups
for OB/Three and native ortholog pairs on QfO. Source checksum and
universe validation via R005/strata. Check the 14,215,382 retained
native calls against the admission receipt and existing score triples;
allow 1e-11 for decimal rounding only. Sum common and unique true/
false calls, use the R135 mutually exclusive cause order on each
unique miss, split native OF positives by stage, and compare paired
changes. Include direct HMM support and the earlier diagnostic
would-pass flag (does not imply that a call was scored in production).
Bootstrap the established families, omit TreeFam-A (pooled) and VGNC
(endpoint-specific dependence; show connected-label omissions);
exploratory, not an independent test. No comparator or reference
prediction will be an input to inference. No change to R169 gates.
Estimate <16 GiB RAM, <0.25 GiB outputs; 594 GiB free.

    python paired_competitor.py D R330-D

### R330 measured, R331 | 12:13 UTC

107983..5, all ten comparator score triples reproduced from
sets, including the 14,215,382 native QfO pairs; all R135 causes
reproduced. R330_scores uses retained=both, added=R135 only,
lost=OF only, counts on eligible relation universe. Phy common TP /
R135 only / OF only / both missed: OB 20378/2022/9615/7227,
Three 6302/59/884/107, VGNC 22032/85/1487/330, Swiss
3173/156/469/518 and TreeFam-A 20600/756/9557/12629.
Paired family F1 difference intervals vs full OF overlap zero for
OB and Swiss, not Three. No pooling raw TP counts across endpoints.
5384/9557 unique OF TreeFam-A and 670/1487 VGNC TP lie in
a shared pre-refinement parent; 8093/9615 OB pairs are between
different species-overlapping groups. 423/884 Three and 175/469
Swiss TP lack primary direct or positive profile evidence, lie in
disjoint groups, and counterfactually pass HMM significance.

R331: split these disjoint calls into direct/indirect and unsupported
at each nested search channel. First primary + actual representative
recovery, then add prior exploratory all remaining non-shattered query
search, R185 spaced words, and R230 scored profile proposals. Test
whether a different seed still has meaningful upside or whether
family evidence is already there. Include both sets of misses; do
not condition downstream inference on the comparator. <500 MiB
outputs, 16 GiB RAM budget. R135-Phy, comparator native only.

    python missed_channels.py D R331-D

R331 107994/95/97 failed on stale clock argument before comparison
(script SHA256 69115eef58276aabc9989986cbd77ff3b954e75487addbf79c8891074ab4abb1).
R331b remove final clock in inspected(...) call only, add dispatch
test. Same source inputs, no inference jobs. Preserve originals.

### R331b and R332-333 prospective | 12:19 UTC

108002..4 Three disjoint_uncalled OF-only 423: 133 some primary
family evidence, 147 including R053 (16 direct), 232 adding R061,
332 adding R185 (148 direct), unchanged by R230. Only 91 entirely
unsupported. Swiss 12/175 primary, R053 unchanged; 26 with R061,
117 with R185, unchanged by R230. R061 is an exploratory remainder
and R185 is NOT conditional on applying it. These are availability
counts over a union, not realized gain from a proposed algorithm.
R330 and R331b only use OF output for attribution.

Distinct from R188 and R190-192: do NOT grant or veto the entire
cross product. Reuse all significant hits from complete bilateral
HMM rescoring of the 3 R190 proposed matchings. Test whether R135
internal orthology can extend direct evidence between disjoint
families. Two direct matrices D: E<1e-4 both directions, or additionally
no better-scoring R135 leader for either partner taxon. Let L and R
be native adjacency of each side, diagonal excluded. On the boolean
semiring compare D alone; D union (LD intersection DR); D union LD
union DR; latter plus LDR. No iterative closure. Admit a membership
join only with supported cross calls, additionally require either
taxon coverage or all endpoints in two stricter branches. Report
only explicitly selected cross pairs. 72 variants plus 3 control
closures; preserve all existing calls. No comparator information.
Test empty, tied and ambiguous copies, orientation, missing coverage,
partial calls and explicit matrix identities before launch.

R332 replay exposed simulations 67 dev/31 validation successes of
105 (no automatic rescue). Verify R187c control counts
and explicit cross sets against full product closure. Require nonnegative
mean changes in P, R, F1 per condition in BOTH exposed sets, positive
TP gain in both sets. R333 only for survivors: require R169 plus
nonnegative dR per endpoint against R135; retain controls. Any
promotion requires further stress, transfer and prospective cost
review first. 588 GiB free, expected <1 GiB new files and per job
16 GiB RAM or less.
R332 job 108021. If any R333 pass the panel and simulation gates,
preselect a single rule with highest dMean then lowest total extra
native pairs then label. No searching alternative rules on transfer.
If none pass, localize the mismatches before another design.

    python path_challenge.py R332-dev
    python other_reports.py R332 strata summary --datasets dev
R332 completed 108021. Reproduced every R187c control count across
98 eligible simulated phylogenies (105 attempted, 7 prior failures).
Zero of 72 pass all strata. Every rule decreases average precision
in divergent and divergent_turnover development inputs. Least worst
dP -.000251 for signal:direct:genes. No R333. R334 use R287 event
classification and true alternatives as a diagnostic only, for the
three matched projections, unrestricted and bilateral-gene coverage
(with and without leader constraint). Measure whether a true
alternative exists on either side, belongs to the same source,
is supported by existing HMM hits, or is missing after loss.
Also measure which failures are mixed TP/FP versus entirely incorrect
joins, and how many already span a primary recovery operation.
Reproduce all TP/FP deltas before interpretation. 98 simulations,
<8 GiB RAM and <0.1 GiB of tabular data.

    python path_diagnosis.py R334-exposed
R334 108028 reproduced 882 changes. Winner_0.75_any dev Phy
51 FP: 29 from mixed joins and 22 from wholly erroneous joins.
32 with both ancestral copies retained and 19 one-sided losses.
None require invoking reciprocal loss; at least one direction has
a true alternative on all 51. Only six have any prior primary
undirected significant hit or secondary leader link to a true
alternative. Of 33 remaining wrong calls in the same
signal:direct:genes rule, 31 lack these links. Four validation FP
in the original variant, all with copies on both sides, three of
four lack prior links. Counts here refer to this specific probe,
not all errors made by R138. 359 research tests passed.

### R335 prospective, 12:28 UTC

For every proposed x--y in the three Phy R190 lists, enumerate
ALL x against y's taxon and y against x's taxon. No use of
reference data, check both orientations by simple enumeration
and band-64 HMM scores and E-values against R185 overlaps. Keep
even nonsignificant scores, no cutoff selected using histories.
Verify full R332 gross counts. Then examine whether an alternative
ever reaches significance, is stronger than the proposed copy or
is close (at least 85% of directed HMM score), and how often it
would suppress correct observations. R287 and R334 post hoc only.
Do not transfer a brute-force method to full sets without cost
evaluation. Simulation dev/validation only, 105 exposed attempts
(98 eligible), same bridge rules. Limit 12 GiB RAM and estimate
<2 GiB additional disk, 581 GiB free.
R335 108038 CPUS=3. R335b review both orientations, quantifying
any, close (>=.85) and stronger (>1) rival score fractions with
E<1e-4, and true alternatives among them. Split by whole group
vs other groups, repeat the nine R334 gross TP and FP contrasts.
A true alternative may be a co-ortholog when the original call
is correct. Use a separate observable channel for veto costs.

    python slot_exhaustive.py R335-exposed
    python slot_rivals.py R335b-exposed
### R335 and R313 readouts | 12:36 UTC

108038 R335: 6328 unique proposals across 98 eligible cases,
12,114 directional slots covering 1,272,550 required directed scores,
2,366,276 including reverse, 3465 HMM scores and calibrations audited,
12.57 CPU s scoring only. R335b 108044: 882 prior contrasts verified.
On dev winner_0.75_any:signal:direct:genes 33/33 FP have an external
true significant rival in at least one direction, 30 close, 23 stronger.
An external *observed* rival also vetoes 235/3574 correct calls (108
close; 56 stronger). Exhaustive search supplies a diagnostic, not a
feasible default. Counterfactual opportunity, not a fitted estimator.

R336: use no truth beyond evaluation. For each R334 policy compare
the predicted copy's oriented HMM score to each other significant
candidate *outside* the recipient root in that target taxon. Veto
if either end has an external significant copy (or close >=85% or
strictly stronger, as before). Whole-veto rejects the entire proposed
join on conflict on any predicted cross edge. Local veto removes
the individual edge, but requires all genes on both sides to retain
some eligible cross-edge for any join, protecting group decisions.
Reproduce all 882 controls. Require nonnegative P/R/F1 deltas
per condition in both partitions and positive recovery in each, for
each of 54 contrasts. R337: only for passing methods, test whether
cheap bounded nominees with the same HMM can retain protection.
Require same gates. R338 conditional real test: all such survivors
require R169 vs R135 and no negative delta on native recall. Real
compute projection required; no transfer or tuning on R149-52 or
YGOB. Exposed only. Resource estimate <1 GiB scratch.

R313 107880..82 50/50 transferred, 36/50 protected, 9/50 R169
point survivors. Highest mean .754449 disjoint_general_base_margin
loses .003422 precision on OrthoBench. Best eligible all_general_base_best
.753778 (+.002556 vs R135), tied with the additional reverse
requirement; preselect the simpler forward only for all follow-up.
Trace of the full discovery set 2844/9355/14563 CPU s, clearly too
costly as-is. R340 (distinct work stream): perform the same full
unbanded local HMM ranking with e<.05 retained incl overlapping
competitors; restrict direct path tracing to the disjoint best pairs
passing E<1e-4 and then verify >=50% coverage. Omit reverse entirely.
Check every nominee, score and accepted link against R313. Measure
wall, CPU and RSS. R341 generalization gate: on all exposed, already
generated R265 and R316b turnover histories, unchanged top strategy,
no mean loss vs R138 Seq within size and condition for precision, recall
or F1 and some true recovery; report individual losses. No additional
tuning. Only consider fresh holdouts after these and cost checks.

    python -c 'import followup; followup.report("R313",["ob","three","qfo"],"seq")'
    python other_reports.py R313 counts
    python slot_veto.py R336-exposed
### R336 readout and sparse challenger protocol | 12:40 UTC

R336 108060 54/54 clear all development and exposed-validation
conditions. winner_0.75_any:original:observed:local contributes
+4375 TP 0 FP dev and +1331 TP 0 FP validation, not independent.
R337: combine the three fixed (annotation-free) R186 proposal pools;
score every proposed cross-pair in both directions. No new prediction
may be made from the challenger list. Four alternatives: the union
of cross pairs alone, plus the four best distinct target sequences
from reduced 6-of-9 spaced words (as R185), contiguous reduced 5-mers
or both channels. 32/512 postings caps, length ratio 1/3..3,
X-drop 15 and local score >=40. Deterministic ties by checkpoint
index. Include both directions of each nomination. No adjusting
cutoffs post hoc. Check exact pair search agreement with exhaustive
scores on every selected edge; report slot, evidence and cost counts;
screen all 216 variants relative to R138. Confirm the R336
vetoes form supersets before applying the gene-coverage requirement.
R338 only for passing channels with matched R190 redo/verification
and the same real gates. For efficacy, choose by dMean then fewest
additional false positives in aggregate for an advanced policy.
No joins guided by annotations. R340 108065..67 3/3/5 cores.
R337 108080: 30,560 directed scores vs 2,366,276 exhaustive;
exact HMM and E-value checks. No additional rivals: 0/54 admit.
Each active channel: 54/54 pre-screen pass. For example,
winner_0.75_any original observed local: combined TP/FP dev+validation
6206/55 with no extra search, 5944/4 spaced, 5865/3 contiguous,
5827/2 union. Same prespecified gates for R338; retain both sets of
costs. Requested R341 108083 stopped in first library creation on a
worker path error (legacy package). R341b: explicitly restore launch
path and verify spawned profile workers under weight01 per R340.
No scientific changes.

    gcc -shared -O3 -fopenmp -fPIC -std=c11 -Wall -Wextra -Werror rival_kernel.c -o $REC/rival1.so
    python rival_search.py R337-exposed
    python defer_terminal.py D R340-D  # weight01, 3/3/5
    python defer_stress.py R341b-stress  # weight01
### R340 measured; R179 blocks and transfers | 12:48 UTC

108065..67. Exact R313 query, selected evidence, score vectors
above screening threshold, forward paths of all finalists and joins.
OB/Three/QfO 1263/2142/3637 of 113657/372649/553818 traced;
873/1607/2472 final joins. Full comparative work (profile building,
nominations, local and downstream scores, path verification; not I/O
or accuracy scoring) 3425.6/10296.9/16467.1 CPU seconds in R313
vs 587.84/889.77/1816.57 CPU s. Same thread counts as R313 within
each task. R340 skips diagnostics (band ablation and reverse) as well
as delaying spans. Not an end-to-end comparison. Added R340 core
work 7.47/7.21/1.49% of the archived Seq CPU denominators in R200,
*in addition to* R138 overhead, not yet a complete release gate.
108085 R341b. R338 jobs 108086..88, 3/4/6 cores, <=22 GiB. Hardware
pressure recorded in matched measurements. 368 research tests pass.

R179A first eight runs ended after about 119 min combined vs 63 min
archived medians (2x 4/8 CLI Seq/Phy pairs). Project at this host
load ~4.7h per block including 12. Remaining before 09:33 UTC cutoff
>20 hours, reserve >2 h after timing. Choose BOTH complete optional
control blocks per protocol based only on elapsed and remaining time.
No new decision based on observed direction of speed. 573 GiB free.
B 108090..101 after 107498, audit 108102; C 108103..114 after
108101, audit 108115. All runs sequential; small read-only validation
jobs and unrelated host activity concurrent. No filtering on load.

    python rival_real.py D R338-D  # frozen01, 3/4/6 cores
    python rival_real.py report
    python other_reports.py R338 search
    python other_reports.py R340 cost stages
    python other_reports.py R341b scores summary stages --datasets stress
### R291 independent marker study and R341b transfer | 12:52 UTC

R291 40 fresh attempts. R291b 107822 multi-shard verified readback
all 40. Strict Phy 5/40. Apply the development-locked mask ONLY on
marker failure: 22/40. 32 taxa turnover 3->10, divergent 2->2; 64
taxa turnover 0->10, divergent 0->0. Min unrooted split recall
on the rescues .966/.951. Average paired precision +.257/.275 and
F1 +.141/.145 vs R138 Seq among rescued ordinary histories, BUT
recall -.0202/-.0194 (all 17 losses). See R291b_intervals for the
bootstrap intervals and exact strata; the summary lower/upper fields
are unconditional bounds over all strict failures, not bootstrap
CIs. No inference to divergence (18 still failed); a conditional
proof, not a new production policy or effect on R138 success rates.
No parameter tuning on these histories.

R341b 108085: 40 out of 40 Seq closures reproduced. Zero actions;
127112 candidates, 68 retained after E<.05, none pass the remaining
mutual selection/disjoint/E steps. R341 transfer fails (no improvements),
despite R313. No release or new selection using these inputs.
R344 diagnostic: quantify structural opportunity per missed pair
before any scores: disjoint groups, eligible profile, query group
representation, then admissible query to actual profile length
ratio for *some* representative. Compare these bounds and group
sizes on 40 histories. Controls reconstruct R341b R135 identity,
same nominations and every final call. No tuning.

R342/R343 prospective, exposed 23 R288 remaining abstentions only:
how much of marker disconnection comes from the 200-family cap?
Compare the R266 list and all eligible sources to a list constructed
by building three edge-disjoint spanning hypertrees in greedy
occupancy/length order, then filling up to 200 in the old order.
The spanning procedure is not claimed optimal. A unit-capacity
directed cut checks every surviving list, not a connectivity proxy.
No reuse of genes or source families. Estimate a species tree using
the frozen aligner for every extra admissible input only if any
such cases, require every split recall >=.80. No strict successes
or previous rescues replaced. R291b excluded. <=1 GiB estimate.
### R342 negative coverage result and R345-346 | 12:56 UTC

R342 108130 all 23 exposed controls matched. Even every eligible
part gives cut=0 for 20, cut=1 for 3. No R343 by protocol. R344
108133 diagnosing observed Seq limits, not changing settings.

R345 from these 23 only (not R291): disjoint masked profiles may
supply independent cross-clade evidence. One source per existing
candidate superfamily; retain taxa appearing once and allow a sole
representative to meet a larger group or another sole representative.
Use R233 species-weighted center-star HMM versus the other profile's
consensus, BLOSUM62 single-sequence emissions where no alignment is
needed. Score both ways with 64 band, no prefilter. Include all
disjoint eligible profiles as competitors, not just disconnected taxa.
Reciprocal maximum normalized scores (divide by sqrt(length product)),
margin >=.15, lengths within factor two, both heuristic E<1e-4 using
the entire consensus library size. Combine each profile at most once;
no source reused, labels only in evaluation. Rank prior and joined
sets by occupancy, median length, source ID; use R342 taxon-spanning
order before the 200 cap. Require cut >=3; R346 infer guide with
original MAFFT/FastTree for all new eligible sets, verify only after
inference, minimum .80 split recall for each and report bridge purity
vs simulation; no relaxation for failed or unrescued sets.
Not a new membership or pair call, no use of true species trees in
inference. Est. <1 GiB local; 4 cores, 16 GiB. Preserve every absence.

    python marker_span.py R342-exposed
    python terminal_limits.py R344-stress   # weight01
    python marker_profiles.py R345-exposed  # weight01
### R344 and R345/346 | 13:00 UTC

R344 108133 all 40 output partitions and nomination counts reproduced.
1,015,378 missing true pairs; 966801 disjoint, 944124 with an eligible
model and representative on opposite sides; only 297 reached the
length contrast (all divergent 40 taxa), six nominations and zero
scored survivors. This is absence of opportunity for the mechanism,
not a failed experiment on controlled fragments or justification for
an automatic deployment.

R345 108138 24,365,076 directional alignments. 3027 profile links,
1179 kept as composite markers in hypothetical selections; same
critical cuts 0 x 20 and 1 x 3 (none admitted). R346 108147 no
tree inference, independent verification of origin and taxon masks,
22/1179 impure joins (11,830/140 true/false cross-marker pairs).
Even nearly pure matches fail to connect the last remote clades.
No deployment or change to the minimum-cut barrier.

R347-348 prospective, separate development diagnostic: test if
aggregate HMM affinity can infer taxon splits in 23 otherwise
uncallable cases. This does NOT waive the R266 gate or turn an
abstention into a result. Score the entire protein pairs matrix
(BLOSUM62, band 64 R138 compiled CPU) plus one target-only
permutation control preserving length/composition per protein;
check every known primary HMM score. Per direction take each query's
best normalized score by target species; symmetrize means, compare
plain similarity, log transform, geometric normalization by self vs
query alone. Include a mean-permutation correction and the primary
sparse-only and null controls. Neighbor joining with a deterministic
ordering independent of names/reference, fixed minimum-variance
rooting. R348 assess unrooted and rooted recovery only AFTER estimate.
Require >=.80 split recall on every exposed case and leave-one-locus
stability before considering an independent test; no treating an
inaccurate tree as successful. Report the distribution and worst
cases even on failure, and evidence of saturation. Not a replacement
of the normal alignment pipeline. Estimated <5 GiB extra, ~569 GiB
free; four 3-core shards, <=12 GiB RAM per shard.

    python profile_guide.py R346-exposed   # frozen01
    python guide_matrix.py R347-pI I      # frozen01, i=0..3
R347 108157..160 exited in receipt check after the first full
matrix per shard: the saved hit_scores are normalized by geometric
length, not raw Viterbi scores. Compare raw/sqrt(query length *
target length) in float64 exactly as engine.py, including zero
denominator guard. Preserve failures. R347b same protocol, only
the units in this assertion change. Add explicit regression for
long lengths and zero denominators. Four shards R347b-p0..3.
R347b 108164..167. R348 108169 afterok all four; 16 conditions,
including sparse and permuted controls. Use the mean of directional
per-query maxima (clipped to [0,1]) normalized by self or geometric
mean self, linear and negative-log distance floored at 1e-6, adjusted
by subtracting control and rescaling by remaining range. Clip negative
branch lengths before existing min-variance rooting. No change to R138.

### R349-351 delayed evidence from larger source trees | 13:06 UTC

QfO: 395 pre-refinement clusters each have >=2 subsequent singleton
candidate families but 343 also retain clustered copies. R010/R036
restored only the singleton subset. R223/R298 instead used MCL
partitions of those fragments. Ask if the intact pre-refinement
family gives a better tree by including the retained copies as
anchors and competing subfamilies. R349 choose by size and initial
partition only (no reference access in nomination). Require at least
two singleton candidate genes, at least one remaining non-singleton
candidate gene, 2+ taxa and family length <=1000 as in R010/R036.
Do not recompute unchanged trees. Use FAMSA + FastTree and the
same species tree and production reconciliation on every eligible
parent. Existing calls immutable; experiments are pure additions.

R350 contrast with the isolated reconstruction on the same parents,
separate contribution of new members, lost and gained true calls,
agreement and compatibility with native calls. Inspect opportunity
before testing filters. R351 candidate rules must pass full R169,
including no primary regression, demonstrable recall boost and
generalization gate. Include recruitment of unassigned genes, addition
of individual well-supported co-orthologs, confidence, reciprocal
support and full/partial source consistency. Do not use controls,
reference or case names as prediction features. If signal but
uncertain branches, consider independent ML gene-tree search on
identical alignments after a label-free size and cost pilot. Keep
G2/H2 subset status, larger families >1000, unchanged and refused
parents explicit. Estimate <5 GiB, 20 GiB per job, 569 GiB free.
Use e5c for R349 exactly like R010, prior R135 for comparisons.

    python guide_distance.py R348-exposed
    python intact_context.py d R349-d

### R338 selection lock and R339 prospective | 13:14 UTC

R338 108086..88. Of 162 policies, 78 preserve all five P/R/F
relative to R135, 26 also clear dMean>=.002. The best unconstrained
(.8295391) fails. Freeze the unique admissible dMean leader exactly:

    contiguous:dominant_0.5_any:original:observed:local

This uses all three R186 search pools for veto evidence, not other
channel results. Preserve all native predictions, exclude individual
new links with a significant external alternative and require complete
member coverage on both ends. R135 .824103889 / rank 5.0 becomes
.829187508 / 4.8; primary .850856585. OB unchanged; +211/0 scored
TP/FP on Three, +2/0 VGNC, +79/0 SwissTrees, +12/0 TreeFam-A.
All are development screens. Real cost in R338_search excludes
the earlier R185 expansion path and includes two competing searches;
R338_jobs is a multi-policy run, not an end-to-end runtime.

R339 next: no further tuning, independently reconstruct R138 Phy
on the two previously exposed 16-taxon stress cohorts R173b, R215.
Include the full denominator of attempts and preserve refusals; no
imputation for failed tree inference. Require exact parent P/R counts
before accepting overlays; compare per cohort and per condition,
no drop in mean P/R/F, additional TP and paired 20k uncertainty.
Compare with R337 for implementation identity. If all pass,
prospectively test fresh matched seeds (not R149..152 or the reserved
holdout), then evaluate transfer to yeast with no further selection.
No additional loss of P vs R138 permitted; R000 applies to release
vs e5c44d89. Do not promote without independent validation and timing.

### R348 and R352 guide stability | 13:14 UTC

108164..167,108169. 403,183,188 exhaustive HMM comparisons and as
many shuffled, 410,563 stored scores reproduced. R348 observed query
normalization linear NJ averages .98512 unrooted split recall and
.96294 clade recall (minimum unrooted .85714). Sparse query linear
achieves .95888 (.80 minimum); shuffled admits 0/23. See full 16
conditions incl. adjustment/log failures. Advance query linear
(observed, with sparse as cost control, no shuffled correction).
R352: for every case remove one entire source family at a time
from the query and target sides. Family IDs only for sensitivity
testing, never as estimator input. Require min .80 split recovery vs
full tree and report vs truth, root sensitivity and worst-case
stability separately. Use no external guide in R138 or rescue
unresolved cases as valid results until reconstruction and transfer
tested. No R339 data may affect R352 tree scoring or vice versa.

### R339 result; R353-356 design | 13:20 UTC

108208: exactly replayed the 16 + 17 successful R138 Phy outputs
and preserved all seven failures. R339_intervals: ordinary TP/FP
28/0 and 112/0, divergent 5127/35 and 5948/77. Divergent mean dR
+.064079 / +.057072 and dP +.001452 / +.000865. P loses on individual
histories 73261710 (-.001146, +1077/32) and 73261908 (-.000032,
+429/13); trace these as well as new losses, not grounds to retune.
No F1/recall loss. Use seed blocks for pair contrasts; "both"
includes only seeds with both successful. The separated strata include
all successes. Passing the predeclared arm-level limits is not evidence
of universal preservation. Need R337 identity on all 98 and R338
on three real datasets before production consideration.

R353: R338 exact same policy locked by 02a4b79c, fresh R354 transfer
to 12 taxa seeds 73262701..10 and 20 taxa seeds 73262801..10,
paired turnover and divergent_turnover, standard R172 premises.
These are NOT the final holdout. Two 4-CPU generator jobs and four
4-CPU shards per size with fresh production R138 controls and separate
incremental postprocessing; <8 GiB expected, ~560 GiB available.
R355: independent set readback, same mean P/R/F nondecrease per
condition and paired-complete aggregate per size; require >=4 complete
histories per size and additional TP at each size. Report individual
negatives, denominator and intervals. If eligible R356: fixed YGOB
application (native pairs; exclude missing references as in R158).
No loss P/R/F vs R138. Keep R000; even if R356 improves on R138,
must separately check vs e5c. Do not tune on R354-356.
R357: verify identity vs R337 and R338, assigned gene coverage,
audit false additions by source family on exposed and stress panels.

    python rival_stress.py R339-exposed   # frozen01
    python rival_panel.py N   # Zombi interpreter
    python rival_transfer.py N I TARGET_SHA R354  # N=12,20; I=0..3

R350 OB 108185 refused one missing R010 control. Only OB lacks
501..1000 (one family, 784 isolated members). R350ctl 108206
tree_experiment.py ob R350ctl-ob --minimum 501 --limit 1000
using e5c as R010. R350b 108207 accidentally requested e5c for
the analysis import; no recovery_evidence module. R350c 108210
frozen01, explicit R350ctl read; works. Three no 501..1000, QfO
all 22 already in R036. No new coverage of scored missing OrthoBench
pairs on this arm. Running Three and QfO remain R350.

### R352/R357/R358 evidence and R359-361 | 13:27 UTC

R352 108220..223: all 2,078 leave-one-extant-locus-out repetitions
per method reproduce >=.80 unrooted split recall vs both their own
full tree (min .91837 dense and .87755 sparse) and the reference
(min .83673/.80). Worst rooted clade recall vs truth .82/.66667.
A necessary stability check, not validation of orthology calls.
R357 108225..228 recreated the frozen challenger decisions via sets
and checked 98 simulation and 5 real scores. R358 108236 independently
verified the R339 controls and outcomes, including the original
partitions vs correct origin loci. All 112 added false calls are
paralogs within a common origin, concentrated in 12 new groups. Of
the two negative histories, 73261710 contains 2 affected groups
(maximum 28 of 32), 73261908 one (13/13); all three groups also
recover true pairs. Investigate copy resolution separately.
R353 108218/219. R354 108231..4 and 108237..40; afterok R355 108241.
R356 clarification before transfer: use R158 root-group co-membership
for YGOB as the actual endpoint, assessed on known genes, including
same-species duplicates. Distinguish native additions from the implied
group closures, no substitution of a native-only score for the
established YGOB metric.

R359 proposed secondary guide transfer: R291 32/64 taxa, 40 attempts,
35 with no strict marker tree. These cases were already used for
other interventions; NOT novel confirmation. No target-specific
choice. Apply the two query-linear NJ R352 guides independently,
identical min-variance root. Recheck every known normalized score
and self, use the sparse production hits with computed self as the
cheap control. Record every case, including the 5 strict successes.
Threshold >=.80 reference split recall on every failure retained.
No conditioning on the reference to pick cases. R360 proceed to
reconcile all failures if the dense guide passes (primary test);
if only sparse passes, use sparse instead. Compare to matching R291
Seq and separately to the 17 masked available. Require nonnegative
P/R/F per stratum vs Seq, mask reference, no deployment change.
Verify guide topology vs actual used tree, hits and inputs; no
simulated family identity used to infer any guide. No claim that
a quadratic dense fallback would scale to real data. R361 report
biological accuracy and uncertainty. R359 <=3 GiB estimated,
four 3-physical-core shards with 8 GiB. Free space ~560 GiB.

### R349/350 and R351 contrast | 13:31 UTC

108173..175: fresh 131/866/336 full parent trees. R350c-ob 108210,
R350-three 108186, R350-qfo 108187. R350_capacity plus R350c_capacity.
No OB label gains; 84 Three missed pairs in context vs 35 isolated.
QfO: all-member reconstruction changes VGNC +397/59 over R135;
SwissTrees +64/0 vs +0/0 from isolated alone; TreeFam-A +2848/214
vs +2912/272. Adding only calls where at least one gene was already
assigned yields +9/0, +64/0 and +250/1; the isolated-only additions
contain 59/59 and 213/214 of the new errors. These are discovery
diagnostics, not a coherent partition; many cross existing roots.

R351 require partition consistency. Compare linking previously
assigned copies, assigned-to-isolated recruitment, both and all,
plus rescue of concordant or reciprocally supported isolated pairs.
Check families with all prior calls preserved, source- or parent-wide,
gene-local, and unconstrained; use high tree confidence or agreement
of both trees, HMM leaders, unopposed slots or both as fixed alternatives.
Keep existing calls, exclude within-source new calls in this test.
Cap group unions at 1000 as for the source tree, no transitive
addition of native pairs. Apply identical membership changes to all
panels. Require R169 over R135, P/R/F nonnegative, opt-in production
only after checking uncertainty, fragmentation, simulation,
transfer, projection consistency and time. Do not promote a
detection made only on an isolated benchmark. R359 108245..248.
R356 conditional afterok 108255, skips before yeast if R355 fails.

    python context_contrast.py D R350-D  # R350c-ob for ob
    python guide_stability.py R352-pI I
    python guide_transfer.py R359-pI I
    python rival_identity.py D R357-D   # D includes exposed
    python rival_review.py R358-exposed exposed
    python rival_review.py R355-transfer transfer
    python rival_yeast.py R356-ygob

### R362-365 conditional design before R355 results | 13:34 UTC

Status-only R354 log check: 12 taxa four failures, 20 taxa 9/19
failed. Of the first 9 seeds at 20 taxa only 73262801 has both
conditions complete (at most 2/10 possible). This cannot satisfy
the predeclared minimum four. Retain R355 failure, R356 must skip.
No outcome inspection or change to method, cutoffs, estimates or
treatment of refusals. One fixed-size supplemental replication only
IF R355 has no mean P/R/F decreases in any stratum (including the
limited complete-case contrasts), TP gains at both sizes and a full
pass at 12 taxa. If other gate failures: reject, no replication.
R362..364 30 new paired 20-taxon histories split into 3 batches
73262901..10, 73263001..10, 73263101..10. Require >=4 paired seeds
and no P/R/F decreases per condition and among complete pairs on the
new replication alone AND combined across all 40. Report all
negative histories, availability and paired CIs even if still
insufficient. No new retries. Fresh CLI + R338 original policy only.
R365 YGOB only for a separately qualified replication; not recoding
R355 as a pass. No additional final holdout data used.

### R351 and R355 results, R366-368 lock | 13:36 UTC

R355 transfer 108241. At 12 taxa 16/20 complete, 6 paired histories,
+2881/45, passes. At 20 only 11/20, 2 pairs, +4833/93, ordinary
mean dP -.0001754, divergent -.0005171. Despite dR +.05311 on
divergent, reject R338. 138 added false calls all within true
families, 10 mixed or incorrect joins. 73262703 two fully incorrect
joins; 73262808 accounts for all 36 ordinary failures, one mixed
join. R356 108255 early refusal as required, no yeast access.
No R362..365: more than a sample-size shortfall. Do not salvage by
testing the next contender on this or other transfer data.

R351 108264..6. 24/168 no loss of P/F, one clears R169.
Lock loose:recruit:all (only one isolated endpoint, same new root,
neither endpoint loses native support within its own parent, all
such predictions, size cap 1000). Adds 0 OB, 108/0 Three, 2/0 VGNC,
33/0 Swiss, 36/0 TF; mean .82641715 rank 4.8. No release.
R366 diagnostic: verify reduced decision procedure exactly on real
projections. Check R173b,215,253,291 strict,354 for applicability
(140 attempts; 75 successes). All development-exposed for R366;
no selection on yeast, R149..152 or reserved seeds. Audit native and
ancestral membership. No loss of mean P/R/F by active cohort and
condition, require TP recovery on at least two independent histories
to generalize. R367 fixed fresh replication only if applicable; if
no activation investigate additional *development* challenge
targeting membership fragmentation instead. R368 yeast conditional
on a separate pre-registered test. 1..4 cores per job, ≤14 GiB RAM,
estimate <2 GiB disk. Reproduce R349 full-tree geometry and software
for transfer; existing upstream R138 and all calls immutable.

R366 108273..275 exact real partitions and keys. Before requesting
R366b, census corrects expected 75 to 65 successes out of 140:
the ten successful 52-taxon rescues were R267, NOT R253. Standard R253
0/20. R366b assert 130 rows (two endpoints) and compare prior floats
at 1e-14, no algorithm or roster changes. For R366 exact real replay,
same code except old assertion 150 and exact floats in unused
simulation-only functions. Retain all refusals, including masked cases
that are not production. R354 is exposed to the program as of R355.

### R359-361 and R369-372 | 13:45 UTC

R359 1,492,712,232 HMM directions, 7,556,174 identical primary hits.
Of 40 strict attempts across 32/64 taxa, 35 had no usable tree.
Dense guide min split recall on refusals .88525; sparse .80328.
Both pass; dense preselected. R360 108288..291,108293..296 (4p
each) unchanged R138 except replaying R359 in the guide step and
explicit research provenance. All new native inferences, graph and
candidate identity checks, no CLI timing claim. R361 108299
afterok for independent on-disk rechecks. Do not alter the lock.
R366b standard controls 65/140, no active parents. R369 108292:
one parent (170 genes, ordinary 52 taxa with no strict tree) could
be restored out of all 140. Most families were too small or entirely
shattered. This is not validation. No R367 or R368 yet.

R370 new DEVELOPMENT stress outside the usual turnover distribution.
No reference labels consumed by inference. Six seeds each at 16
(73263201..06) and 56 taxa (73263301..06), two evolutionary rates
per topology and identical duplication/loss patterns. DendroPy pure
birth trees, Pyvolve WAG synthetic sequences; 24 conserved markers,
36 families with lineage-specific expansions (8,16,32 initial copies
in 2..6 descendants, independent 10% terminal losses and rate
variation), 12 duplicated before the root with differential loss.
Store marker and challenge families, directions, true tree and
simulation code hash. Independently validate truth by labelled LCA
and copy ancestry before inference. Randomized gene IDs and FASTA
order to avoid family/size signals. 24 panels, no reference-based
case removal. Aim <12 GiB total; ~556 GiB free. No real genes.

R371 R138 Seq and Phy on every panel, R351 on successful Phy as
a frozen projection. R372 independent audit. Report per-regime
native and within-root-group recovery, including challenging subsets
and unchanged arms, paired CIs and every loss. Need active cases in
at least two histories per size AND no mean P/R/F losses vs R138
by size and rate, no worse group fragmentation or unexamined subset
precision losses; otherwise reject or document as unresolved.
No testing on yeast if no independently validated improvement.
Use the same synthetic histories only as development from here on.
New seed range will be needed for discovery-led confirmation.

    python context_transfer.py D R366-D
    python context_transfer.py exposed R366b-exposed
    python context_eligibility.py R369-exposed
    python guide_calls.py R360-pI I  # 4p, I=0..7
    python guide_review.py R361-stress

### 2026-12-26 13:54 UTC - R370 verified; prospective audits

R370 generation 108306..317 verified matching histories, taxa and
truth across the two rates per seed. Summed over both rates: 106,918
records and 2,767,920 pair instances (not independent observations).
R371 108320..331, R372 after all 108334, R360 108288..291/293..296,
R361 108299. Resources are shared; queued CPU slots are not failures.
Separate historical claims and optional candidates in all reports.

    python burst_panel.py R370-xNpI N I
    python burst_calls.py R371-xNpI N I
    python burst_audit.py R372-bursts R371

### 2026-12-26 13:57 UTC - R373 surviving sister diagnostic

Measure, before considering any new recovery action, for all 18,929
correct and 250 incorrect R338 additions in R358 and R355, whether
a true alternative survives in the matched species, across a third
taxon, inside either joined group, or outside. Separate both-track
cases from shared outgroups. Check if frozen primary HMM hits or
native calls expose the oracle relationships, at link and proposed
join level. A true pair can have co-orthologs in a matched species;
multiple witnesses are not necessarily contradictions. Do not use
truth as an inference feature. Simulation cohorts now development
only. No yeast screening. Estimate under 50 MiB, 551 GiB free.

    python copy_witnesses.py R373-exposed

### 2026-12-26 14:02 UTC - R374 incremental cost analysis

Check measured R349 reconstruction time, CPU vs R138 prior totals (resource
counts and contention differ), summation of individual family times and
share spent on inactive parents. Compare alternative worker counts by
descriptive longest-processing-time packing at fixed observed durations;
no substitution for measured timing. 4/5/10 R349 requested CPU counts
via sacct 108173/4/5. <50 MiB, 550 GiB free. Preserve original candidate.

Standalone R372 dry-run after the first R371 shard caught a collision
with a speed-campaign module name. Import the local estimator before
the legacy entry point alters sys.path, including in subprocess test.
Preflight verifies both rates for two R371 shards (no new inference);
R372 108334 still waiting for all R371, original queue, no rule changes.

    python context_cost.py R374-development

### 2026-12-26 14:06 UTC - R373/374 results and R375-6

R373 108339 halted before readback; import order exposed obsolete
package. R373b 108342 loads frozen application first and verifies
identity. R373b_opportunities: of 250 errors 241 have two distinct
ortholog tracks present in one third species; none of 18,929 true
additions do. Neither two primary HMM hits nor two prior native calls
expose any of these. For 247 errors and 10 correct, one prior native
partner inside the proposed union is a truth-exclusive counterpart
in a third taxon. Exclusivity is known only for diagnosis. R374
108341 extra assembly CPU / prior R138 total CPU: 1.81/4.03/2.84%
OB/Three/QfO on unmatched resource counts; slowest individual 67.7,
69.8 and 418.0 s. Not a measured release slowdown.

R375 hypothesis: use *one* same-group native partner z of x to
propose a search for a different partner w of y within the species of z.
Would disconfirming evidence exist in full HMM scores when z and
w are separate paralogs and x,y were erroneously joined? Compare
all scored targets with the same contiguous or spaced shortlists
and verify against primary HMM hits. R376 diagnose rank, significance
and copy discrimination, separate direct support from alternative
evidence and report retained true additions equally. Do not tune
against R137/R149-52, yeast or unexamined histories. Exposure of
R339/R354 is permanent. <6 GiB projected, 549 GiB free.

### 2026-12-26 14:10 UTC - R375-8 and conditional R367 lock

R375 108345/6 2p each: directed scores 6,027,808, 29,698 exact
checkpoint, 199,946 oriented triples in 27,555 slots. R376 108353:
E < 1e-4 unrestricted top hit better than z flags 154 errors (105
have an actual exclusive alternate among the flags) but 9,547 true
calls. Requiring a different source group changes this to 63,53,1097.
At .01 full top above z: 212,126,10833. Not an acceptable signal alone.

    python track_scores.py R375-pI I  # I=0,1
    python track_occupancy.py R376-exposed R375

R377 hypothesis: each nominal same-taxon alternate must also be
separated from its neighbor; ordinary duplications below the species
split need not be. Measure all six edges including within species,
using HMM scores normalized to source-self in both directions, fixed
four-point contrast xz+yw > xy+zw and > xw+yz or multiplicative
version. Check preferential matching of both anchors, significance,
internal/external alternatives, repeated conflict across species, and
the contrast conditional on native assignments. R378 reject whole
joins, or only refuted links while retaining coverage. No new links.
Keep R338 fixed as input; only veto supported alternatives. Need no
negative mean P/R/F1 per condition per exposed cohort relative to
R138, positive recovery at each size, no new error beyond R338;
inspect individual losses and independent transfer before any
promotion. Test prior 98 controls as well as R169 before any
new confirmatory histories. Exposed data cannot supply confirmation.
<1 GiB estimated, ~549 GiB free. Do not re-evaluate failed methods
on R137/YGOB or use R149-152 for development.

R367 blind replication contingent on R372 passing the 13:45 gate.
Prespecify here before any completed 56-taxon layer readback. Same
logic as R370-2, no change to R351. Fresh seeds 73263401..06 for
20 and 73263501..06 for 48 taxa, LG with four discrete gamma
categories, shape 1, same two rates, paired within histories. Use
all attempts. Require >=4 complete history pairs per size, >=2
distinct active histories per size, mean precision/recall/F1 changes
nonnegative by size and rate in native and ancestry endpoints; audit
subsets including any precision losses, no fragmentation increase.
If eligible only: R368 compare once against matched R138 yeast;
no loss P/R/F1 vs R138, with original R000 precision shortfall
still disqualifying for defaults. No eligibility by inactivity.

### 2026-12-26 14:17 UTC - R377/378 and R379-380 decision

R377 108358 129,910 (channel-specific) quartets, 234,043 scores
incl. self, 99,386/99,386 prior scores and E-values exact. R378 108360
19/96 dense and 31/192 sparse pass mean transfer by stage, condition
and fully paired histories, none has zero individual declines.
Freeze contiguous:separated:any:moderate:once:join. Among qualifying
sparse proposals, fewest declining runs, then best worst precision
change, largest exposed mean dF1, lexical tie. R378 16,857/58 new
TP/FP, originally 18,929/250; 1/60 individual dP -0.00003161.
Uniform design: R338 additions only; for x-y and its same-source
native x-a, query y in a's species, top unique contiguous reduced
nominee b strictly stronger than a. Require x-b and y-a not native,
xz and yw (i.e., x-a and y-b) E<.01 either direction each, each
stronger than all four other links by symmetric self-normalized HMM
similarity. A single supported quartet vetoes the whole disjoint join.
A full proteome scan is only a diagnostic. Use all 31 qualifying
sparse methods as sensitivity checks in R379 and R380, not fallback
choices for this lock. R379 check R169 vs R138, canonical and historic,
P/R/F nonnegative, mean dF>=.002. R380 require nonnegative mean
P/R/F per earlier dev/validation condition vs R138 and investigate
individual losses. Preserve full native and group semantics.
Only if eligible: independent transfer including new copy histories.
No yeast tuning. Do not reread reserved data or silently advance
another rule. Shared 2-6p Slurm, under 5 GiB, 546 GiB free.

    python copy_quartets.py R377-exposed
    python copy_decision.py R378-exposed
    python track_panel.py NAME R379-NAME
    python track_panel.py report
    python track_development.py R380-exposed

### 2026-12-26 14:25 UTC - R360/361 readback, R380 & prospective transfer

35/35 completed replays after strict failure. R361 108299 independently
verified 35 vs Seq and 17 vs masked. Mean recall change vs Seq in
32/64 divergent +.01463/+.00405 but in ordinary turnover -.02261
(CI -.03075 to -.01497) and -.01796 (-.02756 to -.00508). At 32
ordinary, vs masked, dP -.002725 dR -.002440, dF -.002581. Positive
F1 vs Seq in all four strata cannot compensate. No promotion.
R380 108374: 98 complete / 105 retained in inventory; 34/98
with TP gains. 5,796/0 newly correct/incorrect, 14/14 strata pass.
R379 108369..371 ongoing. R367 code tested on unrelated toy seeds
only. WAG R370 unaffected; for LG, separately seed Pyvolve rate
class allocation and restore NumPy RNG; verify class count and rates.

R381 eligible only after R379 and R380. Zombi variable-length stress
challenge with 12 taxa 73263601..30 and 20 taxa 73263701..30; 3 blocks
of 10 paired histories at each size, same turnover & divergent_turnover
design as R353. No targeting of outcomes or optional stopping. R383
independent fixed-policy reconstruction, verify real partitions and keys
+ R378 counts against all 60 exposed completions before R382.
R382 fresh R138 Phy plus locked challenger and co-copy conflict veto;
do not route failures to any other Phy workflow. R384 retain cases,
audit truth, native and membership. Require at least 4 complete seed
pairs per size, no mean P/R/F1 losses vs R138 separately by size
and condition (also matched pairs pooled), true additions at each
size, investigate smaller/individual and ancestral losses, no external
label access unless passed. R385 YGOB no-loss P/R/F1 vs R138 and
original precision shortfall still rules out a default. No re-selection
using these cases. Cost tests still necessary on any promoted arm.
Space estimate 6 GiB plus 8 GiB R367; 541 GiB free.

### 2026-12-26 14:26 UTC - R379 transfer decision

108369/70/71 all 31 point protections and 28 substantive. Frozen
contiguous separated moderate whole-join veto passes unchanged:
mean .82896428255 (+.00486039360) rank 4.8; primary .85085658476,
balanced .83616274819. TP/FP OrthoBench 0/0; Three 199/0;
VGNC 2/0; SwissTrees 79/0; TreeFam-A 2/0. Only scored labels are
assessed, not the remaining additions (QfO 38,646 total).
R381 preconditions pass; no substitution of the larger observed
point F1 of a different rule. R371 24/24 paired input arms complete,
R372 independent audit running. R179 A11 passed scheduler exit,
A12 running; judge status by dependent audit and three full blocks.
Research suite 416 passed, 4 warnings.

### 2026-12-26 14:30 UTC - R372 review, R381 and R383

R381 transactions 108390..395 3p, six separate ten-seed blocks.
R383 exposed+ob+three+qfo 108397..400. R372 independent readback
108334 all 24. Active in 6 and 2 distinct histories (16/56) and no
overall mean P/R/F declines (native or ancestral); 56 moderate all
inactive. 16 accelerated burst-only dP -0.00000744 (CI -.00011473,
+.00007241) vs native aggregate +.00024656. Single negative of
six histories in this contrast. Three individual burst precision
declines overall. R367 enforces review before replication; no data
generated yet. R386 check exact event type and leave-one-history
sensitivity for all cases before review; do not tune any parameters.

    python burst_errors.py R386-bursts
    python track_replication.py N B   # Zombi, B=0,1,2
    python track_identity.py D R383-D  # plus D=exposed

### 2026-12-26 14:31 UTC - R386 review, release testing only

R386 108401 all 10,538 additions confirmed true by identity of
ortholog tracks (9,856 outgroup links; 522 ordinary; 160 on the
same duplicated track). All 40 errors contrast separate duplicate
tracks within the same locus, eight affected locus x rate instances.
Sixteen taxa accelerated one negative burst precision delta of six;
that history has nine FP from a single locus. Leave-one-history-out
means -0.00003157 to +0.00004359 (only exclusion of that history
reverses the sign); do not exclude. Real risk for copy-rich families.
No increases in fragmentation or mean overall losses. General
eligibility per 13:45 and subsequent 14:10 criteria, review complete.
R367 is a test, not adoption; code requires R386 receipt. No tied
parameters reselected. Now before new data, require NO mean subgroup
precision decline in R367 in addition to existing gates for any R368
assessment. 56 moderate no activity must remain in R372 results.

    python context_replication.py generate R367a-xNpI N I
    python context_replication.py infer R367b-xNpI N I   # 4p
    python context_replication.py check R367-replica

### 2026-12-26 14:39 UTC - R383 exact; R367 and R382 activated

R383 108397..400 matched the final partition and exact native
additions for every R379 real panel and 60 R378 histories, by
reconstructing nominations with only the frozen contiguous channel.
QfO: 536,778 directional HMM evaluations, 38,646 of 99,530 calls
retained, 2,450 joins. Incremental sparse replay 196 s, 856 CPU s,
2.48 GiB max process, NOT an end-to-end result. R381 six target
manifests, hashes and costs are read back in R384. R382 108429..440
uses these immutable stamps, not new decisions. Audit 108442. R367a
108404..415 receipt-verified 24 LG+G4 panels, R367b 108416..427,
check 108428. Preserve inactive cases and count unavailable controls.
Do not infer from early completions. Independent testing is against
the frozen R138, not its original non-recovery comparator.

    python track_identity.py COHORT R383-COHORT
    python track_transfer.py R382 N B I TARGET_SHA256
    python track_review.py R384-transfer R382

Campaign regression suite against frozen01: 424 passed (four warnings).

### 2026-12-26 14:42 UTC - R387 to R390 prospective gene-tree contrast

R035, R037, R177, R330: dominant residual phylogenetic opportunity
is fragmented multi-copy families. R035 identified 3,543 TreeFam-A
positives on opposite sides of an inferred duplication among
isolated sets <=500. Prior perturbations changed alignment, topology
support, rooting or clustering. Separate the contribution of the
tree builder + rate model on exactly the same FAMSA alignments.
R387 initial label-free timing/provenance sample of the R010/R036
QfO parents (isolated only, <=1000). Stratify by n*sites, one
median per equal-count band; keep bypasses. IQ-TREE 3.0.1 --fast,
LG+G4, one thread/tree, fixed seed 61125 vs FastTree -lg. These
are not expected to be the same search or rate model. Cost first,
no external replacement for HMMs and no new production dependency.
R388 if feasible reconstruct remaining trees at fixed settings;
record failures, never label-map input selection. R389 verify
same raw control histories, identical root and pair convention
and match correspondence against full R010/R036. Distinguish
inference cost from production CLI overhead. R390 evaluate calls
absent in R135: new, shared, old-only, novel-only, conflicts with
R135, support by existing calls, and positive capacity per endpoint.
Only consider later confirmatory work if no P/R/F losses and >=.002
mean F1 across all 5 real points and cost credible. No extrapolation
from QfO alone. Before launch 537 GiB free, estimate <2 GiB.
R368/R385 use common transfer_yeast.py LABEL LABEL-ygob REVIEWED_SHA
after positive verification only. Same R158 group co-membership,
20,000 paired pillar resamples, contrasts to e5c and R138.

### 2026-12-26 14:53 UTC - R391-397 simulation-derived copy confidence

R387 108469 running. R389 reconstructs both views at fixed
positive_paralogy/species_overlap incl bypass, comparing against
the original cached pair confidences and partitions; raw RF is
unrooted. R390 does not require an artificial support score on the
alternative trees. Receipt verifier for e5c deliberately independent
of post-freeze recovery modules. 431 campaign tests, four warnings.

R207 learned HMM-anchored links from other inferred links and
R208/R209 maximum passing gains were only .000504/.000762.
Hypothesis: classifier error changes if the labels come from known
simulated duplications rather than another imperfect reconstruction.
Use only the development-exposed R370 WAG panels, never R367,
R382, YGOB, final confirmation or real labels for fit/calibration.
R391: fixed one family per generative locus (including different
ancient copies), actual FAMSA + FastTree LG and R371 inferred species
tree. This is ORACLE family scope only for constructing synthetic
training examples, not an end-to-end inference score. Include the
single-copy bypass in the records, exclude it from learning. R392:
pair features from rooted trees, lineage representation, relative
branch geometry and competition for same-species assignments; never
IDs, panel, species names, reference truth, generative parameters or
absolute species panel size. Use only originally admitted tree calls.
R393: learn on seed indices 0..3 per size, calibration/diagnostic
on 4,5, always blocking both conditions. Shallow histogram boosting,
fixed seed 61125, compare pair and family-balanced weights. Evaluate
precision-weighted cutoffs .97, .99, .995, .999, .9995. Select only
by highest retained validation TP given precision >=.995 in all
size x rate strata of non-bypass calls with at least 50 calls per
stratum. If none, reject as promotion candidate. Never substitute
a better real threshold. R394: recreate features at fixed R010 and
R036 or R350ctl, retain family and species provenance. R395:
measure empirical transfer on QfO; label-free controls including
unfiltered tree, within-target matching and source taxon cap; all
diagnostic unless simulation eligibility, retain R135 predictions.
If any substantive plausible result R396 full panel and R397 assess
external histories under new prespecified locks. All R169 real,
transfer and cost gates still necessary. R391 estimate <2 GiB
including alignments; 526 GiB free. No public model weights.

### 2026-12-26 14:55 UTC - operational checkpoint

108481..492 R391 (3p, 8 GiB each, ladder of three at a time).
R391 roster/truth tests and initial input receipt passed separately
from preceding 431-test run. R387 running; no decision yet. R367b and
R382 are in the last wave, including all previous abstentions.
These new studies do not change the R138 label, CLI or frozen comparisons.

    python likelihood.py R387-qfo qfo                       # e5c, 6p
    python calibration_trees.py R391-xNpI N I               # frozen01, 3p

### 2026-12-26 14:58 UTC - R384 gate review, prior to R385

108429..440; independent R384 108442, receipt be22ac133c3cf2069d5ff47bce8bcb45f4a904e37843163001a4b64ea812e95e.
120 shuffled input challenges, 92/120 complete at R138 (52 and
40 of 60; 22 and 12 complete pairs). 21 marker connectivity and
7 eligibility failures. Counts for 12,20 ordinary 30,28; divergent
22,12. R382 attempts includes every one. R384 validated upstream
and each sparse placement. Native +24,212 TP/75 FP; all 75 were
different-copy calls, not joins of distinct ancestors, in 13 error
groups over 11 histories. No false ancestral memberships among
24,532 new. A single negative precision delta (divergent 73263608)
-.00124117: one erroneous join contributes all 18 FP, 405 other new
links correct across 19 total joins; dR+.05058, dF+.03008 and no
erroneous ancestral co-memberships. Retain this case at full weight.
Four gates pass. Native divergent-turnover dR +.059612 / +.049433,
dP +.001074 / +.001277; ordinary dR+.000294 / +.001078, dP
+.00000826 / +.00005285. This is conditional coverage, not 120
successful inferences. No alternatives or thresholds substituted.
R385 eligible for one YGOB replication, group co-membership. No
default if below original P, no advance if below R138 P/R/F.
Estimated scratch 0.6 GiB; 523 GiB free.

    python transfer_yeast.py R385 R385-ygob R384_VERIFIED_SHA256  # 4p

### 2026-12-26 15:01 UTC - R385 rejects R379 despite conditional simulation gains

R385 108506, 16 taxa, 83,404 input genes, shared 10,250
pillar evaluation as R158. 104 joins, +1,081 explicit native
calls (not scored as curated yeast pairs). In projection +915/168
TP/FP, marginal PPV .844875. Versus R138 recovery: P .943496
to .943311, dP -.000185485 (-.000313324,-.000080824); dR
+.00153243, dF +.00070567. Versus original P -.00086994.
20,000 paired pillar resamples. Fewer fragmented pillars
1267 to 1240 but not sufficient for transfer. Reject. No
tuning on these pillar labels, no app or manuscript changes.

R391 108481..492. R392 108493/108495..505 initial reader assumed
binary branches. Some alignments produce internal multifurcations,
observed k=3..13. Successful R392 results are retained for identity
checking, not as a substitute subset. Preregister R392b re-read of
all 12 seed pairs. Use all incident children in each event, same
MRCA logic as production reconciliation. Any overlap still excludes
the event. Require feature, key, parent and truth array equality
for every initially completed case; no arbitrary binary resolution.

### 2026-12-26 15:05 UTC - R392b verification and pre-transfer rule

R392b 108507..518 succeeds on all 24, 2,191,824 non-bypass
cross-taxon synthetic calls. Confirmed elementwise identity of keys,
parent, features and truth for all 14 prior successful rosters.
Handle each multifurcation as a single event over all children,
not invented binary branches. R393 calibration 108519, 3p. R394
will replay evidence independent of reference labels. Prior to
empirical scoring: use the training-selected model and cut, reject
ties and stronger contrary assignments to either target species
(including calls previously admitted by R135), then join in
descending confidence then ascending packed ID, preserving at most
one copy per species. R135 native and groups retained; no new call
without supporting tree. Compare no mutuality, cap 2 and cap 4 and
unfiltered tree as diagnostics only; do not reselect. R395 and
R396 use same fixed rule on all real data if the R393 gate passes;
if not, R395 QfO diagnostic only. Transfer threshold for >=.002
mean gain is 0.010 total F1 gain across five panels, no adverse
P/R/F1 on any. No retuning on final-test or YGOB panels.

### 2026-12-26 15:08 UTC - R367 fails, R393 choice and next audits

R367b 48/48 CLI inputs (Seq+Phy), R367 all 24 paired comparisons.
20 taxa: active in 3/6 histories. Accelerated +395/16 TP/FP,
dP -.00003382 [-.00010240,+.00001973]. Moderate +470/12,
dP -.00001432 [-.00004515,+.00000220]. Negative at the point,
not established beyond sampling error. Also both burst-only
subgroups negative. Affected 73263402 accelerated and 73263405
both. 48 taxa dR+.043816 / +.041395 and dP +.001168 / +.001099.
R367 not eligible, R368 not run. R398 event readback to assign
origins and R399 descriptive decomposition of R385 vs R138
co-memberships (and R138 vs its control). Keep all points.
No further optimization based on any transfer set.

R393 pairs .97 retained 717,932 TP and 476 FP in synthetic
non-bypass calls, four planned strata precision .997588..999662.
This is retention of calls within known simulated loci, NOT overall
recall. Reference-free R394 108526..528. Test empirical precision
R395 108529 and R396 108530..532, primary calibrated_mutual_1.
All alternatives diagnostic only.

### 2026-12-26 15:13 UTC - R396 failure and rejection attributions

R396 calibrated_mutual_1 added VGNC 175/0 TP/FP, Three 35/0,
TreeFam-A 306/19. No OB or Swiss gain. Mean .826649728 (+.002546),
rank 4.9, but TF-A P -.00025943. All 12 fail at least one criterion.
Do not use observed TF-A to reselect model score or cutoff. At
synthetic scope, true family assignment is known and positives
dominate: even with strong ranking the probabilities can be poorly
calibrated (raw model Brier .00937 and .01562 at 56 taxa vs
prevalence .99926/.99910); ancestral-copy assignment on divergent
families is not guaranteed. R397 ineligible.

R398 and R399 first attempts imported a same-named legacy marker
module, before reading any data. Preserve 108539/40 failure logs;
load the campaign marker helper first, add fresh-process import test.
R398b 108541 LG+G4: 78,958 TP of which 71,027 outgroup, 7,406
ordinary, 525 same track. All 51 FP contrast divergent duplicate
tracks, 10 affected locus x rate instances. The negative mean at
20 taxa accelerated is stable to omitting each of the six histories;
moderate range -.00001806 to +.00000088. Keep all.
R399b 108542: direct calls explain all 653 incremental cross-pillar
errors in R138. At R385, 167 of 168 are direct; only one of two
additional induced co-memberships is wrong. 22/104 affected groups
have some error. Three account for half of incremental FP. For
attribution only; not new scores or labels for training.

    python calibration_pairs.py R392b-xNpI N I
    python calibration_fit.py R393-calibration                 # 3p
    python calibration_real.py R394-D D
    python calibration_score.py qfo R395-qfo 1
    python calibration_score.py D R396-D 0
    python challenge_errors.py R398b-replica replica
    python challenge_errors.py R399b-ygob ygob

15:13 UTC: 442 campaign tests passed, four warnings. GitHub
CI application green, research queue still working through prior
commits. Revisions for R392b..396 source are the initial code commit
after 9fdd96dc unless superseded. R387 pilot 19 finished + final in
progress. Even a coarse stratified estimate based on this partial
sample is >40k CPU s; additional likelihood searches are diagnostic
only. Need complete data because a few large families dominate the
deficit. R388 defer until status/exit checks. No reuse of outputs as
end-to-end timing.

### 2026-12-26 15:16 UTC - R400-402 prospective hierarchical HMM evidence

R330: 9,039 missed TreeFam-A relationships touch shattered sources,
5,384 of these unique to OF over R135. R038/39 are clustering of
the similarity matrix, R058 single sister-copy guards, R207/396
fixed-scope classification. Instead test aggregation UP an inferred
species guide, then agreement or disagreement with actual calls.
Motivation: Hieranoid 2 builds on recursive group comparison
(https://pubmed.ncbi.nlm.nih.gov/28096085/) and OMA 2.0 describes
bottom-up inter-group orthology graph evidence
(https://academic.oup.com/bioinformatics/article/33/14/i75/3953943).
This is neither implementation. Use the existing OrthoHMM2
length-normalized significant HMM scores, not a database or
alternative search engine. No labels during hierarchy inference.

R400: all previously assayed isolated sets R010 + R036/R350ctl,
same guide, original and within-component opportunities measured
relative to R135. Distinguish a direct significant hit, both
directions, local two-way nearest HMM leader, connected components
and gene tree support. Apply no changes. If structural capacity
(connected) across the five endpoints >=.010 F1 in sum, test R401.
At each speciation combine exact reciprocal unique highest scoring
sister clades under symmetric nearest-per-member coverage; start
from individual genes, no merging within a species. Compare
max-weight and balanced coverage, trace weak margins along paths
and independent supplemental FastTree concordance. R402 evaluate
new group and native pairs only with full original retention.
No tuning on the yeast/confirmation panels or R367/R382; R169
preconditions apply. Use <3 GiB scratch, >500 GiB remaining.

### 2026-12-26 15:20 UTC - R400 permits hierarchical experiment

108543..545; 382 QfO parents, 74,211 genes. Of 8,603 missed
TreeFam-A relationships in scope, 5,075 with a direct hit (4,617
additional FP if all admitted). Local reciprocal maxima 873/217;
reconciled parents 3,678/487. All 8,603 connected through the
previously scored graph, not necessarily orthologous by graph
membership. VGNC reachable 565; local reciprocal 286/3. Three
reachable 35, OB and Swiss zero. Sum optimistic dF1 .17151569.
R401 eligible, R402 screen lock before seeing results. Use max
direction significant length-normalized scores on each gene pair.
At each node with two represented children (skip unresolved
multifurcations otherwise), compare strongest cross anchor vs
min of two averages of per-member best matches (zero for none).
Strict two-way unique maximum. No within-species copy joins.
R402 for each, require (no gap; local >=10%; minimum from
both accumulated child histories >=10%); corroboration none /
observed / both directions / FastTree / FastTree OR reciprocal
local maximum. Compatibility unrestricted vs contained within
lineage vs intact source. Decreasing minimum gap, local gap and
score, packed ID last. Never exceed one copy per species for
new unions; no native pair loss. 90 variants. R169 protections,
seek largest dMean, ties no added FastTree then fewer restrictions
then lexical. Any winner still needs transfer; variants not
interchanged based on transfer outcomes.

    python hierarchy_input.py D R400-D

### 2026-12-26 15:23 UTC - R387 and R401 costs

R387 108469 all 20 sampled active families passed. Sum engine
CPU 4,998.23 s, median 125.87 s, maximum 1,777.05 s; previously
stored whole-family FastTree workflow times sum 1,069.65 s on
these sampled families (different scheduling, not timing pairs).
Simple expansion of one measured median index per n x sites band
times its band count suggests 85,026.74 CPU s across 346 active
families alone, more than 10% of the R139 CLI CPU. Since a few
large families dominate opportunities and variance, still run the
326 remaining engines to assess the builder hypothesis across
all eligible parents. Diagnostic, not a wholesale replacement.
Four disjoint shards of two physical cores; 518 GiB free,
estimate <2 GiB additional. R401 108546..8 QfO 248,270 peak
vs 188,781 balanced before controlling for known assignments.
R402 108552..554.

    python likelihood.py R388-pI pI I 4                  # e5c 2p
    python likelihood_reconcile.py R389-qfo 4            # e5c 3p
    python likelihood_score.py R390-qfo R389-qfo SHA    # frozen01
    python hierarchy.py D R401-D
    python hierarchy_policy.py D R402-D

### 2026-12-26 15:28 UTC. Single-copy limit and prespecified extension

R402: 32/90 preserve all accuracy points vs R135 and both controls,
none gains .002 mean. Best protected balanced:local:either:all
adds 24/0 Three, 38/0 VGNC and 71/2 TF-A, +.0008333 mean, rank 5.0.
Peak:open:any:all adds 24/0, 271/2 and 448/36; +.003338 at the
cost of VGNC and TF-A precision. No promotion. R388 submitted as
108555..558. R389 108559 depends on all four. R390 not submitted.

R403 development diagnosis, not an input to inference: count the
misses within R400 for which another same-taxon partner is recorded
in the positive reference (lower bound on one-to-many), versus
already called in R135, or in the unconstrained R401 partitions.
Separate tree and direct HMM evidence; compute oracle bounds.
If actionable, R404 tests co-orthology at the sister-clade match
itself. Orphan C must choose the same cross-species winner B
as the reciprocal winner A, have direct support to A on its own
side of the split at least as strong as the cross score(s), and
cannot recruit other orphans. Emit only cross-split pairs. Compare
best-child and balanced affinities, requiring optional taxon overlap
with A as evidence of duplication. R405 then tests copy caps and
corroboration, same R169+ criteria including frozen controls and
.002 vs R135. No evaluation of holdouts unless qualified.
R403 108562 (python copy_capacity.py R403-qfo): of 8,603 missed
TF-A calls in R400, 5,878 both endpoints have other positive
partners in the opposite species, 1,957 one endpoint, 768 neither.
Only 571 have another R135 prediction to one or both opposite
taxa. For VGNC 7/565 meet this positive multiplicity definition,
35/565 native. 7,749 TF-A calls lie outside BOTH unfiltered R401
answers, 2,182 of those have a competing partner assigned to the
same taxon by at least one and 962 of those have a FastTree call.
Ceiling +.14232 TF-A F1 outside R401 alone (assuming no error;
not a prediction). Labels strictly for audit. R404 warranted.
### R404..407 | 2026-12-26 15:35 UTC

R404 (108565..567) QfO: 636,395 to 1,242,937 proposals, including
369,279 to 901,697 pairs on steps involving an additional copy.
R405 (108569..571) uses caps 1,2,4, no/local/floor .10 gap and
any/direct/tree/tree-or-mutual. 0/144 preserve either VGNC or
TF-A precision vs R135. Peak_open:all:any:4 adds 34/0 Three,
314/17 VGNC, 2173/364 TF-A. +.009766 mean but -.01054312 TF-A
P. Smallest worst deficit -.00010806 (59/5, VGNC 55/1).
No changing margins. R403,404 and 405 reproducible via
copy_capacity.py R403-qfo, co_lineage.py D R404-D,
co_policy.py D R405-D, followup.py R405.

R406 prospective: change the inferred event itself, not just
the subsequent assignment. A weak internal edge can separate the
wrong copies and force overlap. Inspired by Notung's binary
resolution of uncertain gene trees under duplication-loss parsimony
(https://www.cs.cmu.edu/~durand/Notung/Manual-2.8.pdf ch.4) and
related work on non-apparent duplications
https://pubmed.ncbi.nlm.nih.gov/25161242/ (different objective).
Not running either tool. Re-map measured FastTree support by raw
bipartition onto saved rooted gene trees, never by node ID. Keep
the frozen root split and species guide. Collapse internal splits
with known support below .7 or .9, preserving stronger and unmeasured
branches. For 3..7 boundary subtrees solve all rooted binary local
refinements by subset DP. Use duplication costs 1 or 2 and unit loss
cost, uniform within each variant; keep original topology for
larger ambiguous components. Respect every equal optimum through
pairwise intersections and unions, never colon or leaf order.
Report inability to resolve. Strict mode requires no LCA mapping
conflict; less strict uses overlap as R400. Retain root-duplication
barrier over descendant events. First reproduce every original call
with no contraction incl. bypass. R407 accuracy: inspect overall,
unchanged and novel pair support. Only test equivalent full R169+
criteria, do not relax precision, no holdouts.
R406 after zero contraction: 1,533/1,533 same assignments incl.
bypasses. Four-tip solver verified by all 15 binary resolutions x
81 taxon assignments x two cost functions. QfO 11,444 weak70 local
regions solved / 125 oversized retained, 11,838 weak90 solved /
1,063 retained. Weak90 d1: 3,676 have multiple optima, 190,460
novel unanimous calls compared to R400, 1,257,136 unanimous retained.
R407 108576..578 6/120 protect P and F; none clears .002.
weak90_d1:strict:novel:4 +214/3 TF-A and 8/0 VGNC; +.00090594
five-score mean. In contrast, weak90_d1:unanimous:all:4 adds
2250/234 TF-A, 426/65 VGNC and two OB false positives, +.0106154
mean. No deployment. R407_strata.tsv additionally evaluates the
unconstrained direct predictions, not a deployable change. Run
local_reconcile.py D R406-D then local_score.py D R407-D,
followup.py R407, verify R407-qfo/strata.tsv from receipt and
export its TSV unchanged.

### R179 A | 15:43 UTC

First 12 commands 107487..498, audit 107499 passed. Offline
summarizer originally rejected duplicate 'dataset' in generic
collector; timing_statistics.audited_blocks now separates block
from biological dataset, checks hashes, plan and audit program;
covered by test. No timing, scoring or inclusion change.
timing_statistics.py A: both candidate 12-taxon outputs exact
against prior 8-core production confirmations. A-only descriptive
recovery/baseline wall ratios 4 Seq 1.140 Phy 1.126; 8 .977 .949;
12 1.060 1.002, with CPU ratios .948..1.029, peak anonymous
.861..1.021. Uplifts >10% at 4 taxa require examining B/C and
the stage-level times, not assumed intrinsic because of host load.
Ratio files R179_* will be extended only after complete B and C
audits. B01 started 15:38:55 UTC. 460 tests passing before push.
### R408 prospective | 15:43 UTC

Compare additive complementarity in the same 1,533 source parents.
H = R402 balanced:local:either:all. C = R396 calibrated_mutual_1
only (no change to validation selection), with optional veto by
R406 weak90_d1, either unanimous or strict agreement; unguarded C
negative control, not eligible. D = R407 weak90_d1:strict:novel:4.
Join H then C evaluated against the original R135 calls, one copy
per taxon. D last under cap four, either unrestricted or restricted
to groups not touched by the first step. All new calls explicit.
Replay H, C and D in isolation, require exact prior score agreement,
preserve baseline groups. Among combinations (at least two arms)
meeting R169+ nominate the largest five-score mean and prefer fewer
components then stricter prior protection in ties; require successful
transfer before any consideration. No cut selection from holdouts.
### R408 nomination and R409..411 gates | 15:47 UTC

R408 108580..582, replayed all three previous solo baselines,
22 screens, 13 protect, nine exceed .002 incl two ineligible
open controls. The fixed nomination **0:unanimous:all** excludes H.
+176/0 VGNC, +510/19 TF-A, +35/0 Three; zero score change OB
and Swiss. Mean .827481, mean rank 4.7; relative changes vs R135
+.00337747, -.3. Not an unbiased estimate or a release. Freeze
one C plus D rule. Admit only R396 probability >= .97 and unique
reciprocal per taxon (including prior calls as occupied) with
R406 weak90_d1 unanimous support; combine with strict novel
R406 calls as already specified for R408, cap four. No refitting
or adapting the C decision to the screen. C retains the *legacy*
FastTree support features as in simulation calibration, whereas D
and the unanimous veto use raw unrooted split supports. Reproduce
via complement.py D R408-D, followup.py R408.

R409 before transfer: rebuild the two rankings from R010, R036,
R350ctl original files, R400-equivalent HMM data and R393 fixed
model. Require exact extra calls and merged groups vs screen replay.
R410 conditional: R371 all 24 WAG, R367b all 24 LG+G4, using
actual R138 groups and the inferred guide on every successful case,
only inferred isolated parents (never oracle loci); identical paired
histories within model and size. Development only: WAG contains
R393 training and validation histories; LG was already exposed to
other rules. Inactivity and unscored cases must be logged. R411
independent labels, ancestral and native endpoints; same 20k
seed intervals and point gates for every size x rate with at least
4 complete paired histories and >=2 activated seeds per size.
If this fails, do not select another R408 alternative on these
data, or call this a transfer success. Otherwise new unexposed
histories and YGOB required to reopen production. Unseen final
R169+ confirmation seeds remain reserved.
R409 matched every ordering and predicted assignment. 3,540/7,348/
102,231 additional calls on OB, Three and QfO. 117/994/346 active
trees. R410 108589 + 108591..595. R412 assess unit-level
uncertainty (20k per eligible endpoint, no IID pair resampling),
weighting, leave-one-taxon influence and connected VGNC labels at the
fixed R408 nominee even if transfer fails. Diagnostic only.
R410 all 48 completed. R411 108599 verifying every projected case.
R412 108596..598 confirmed all R408 nominee scores via a full
union. Recall positive in all VGNC (4), TF-A (15), Three (12)
taxon omissions. Two TF-A omissions have negative dP (minimum
-.000263); 122 of 16,836 VGNC connected units changed, no one-unit
deletion reverses P or R. Only 6 of 255 BUSCO groups changed:
F1 +.002730, family interval [.000385,.005796]. No changed
families for OB/SwissTrees. R413 fixed attribution only.
R413 108600 direct readback: C 12,078 TP / 403 FP, D 190 TP /
395 FP. Different post-duplication tracks explain all 798 FP.
LG+G4 C 2649/191 vs D 49/146; see exposed calibration fit vs
threshold subsets in R413_attribution.tsv. This is conditional
precision of *added* pairs, not the whole predictions. No
R408 arm reselection. R412_connected from R412-qfo/connected.tsv
verified against R412_jobs and source files.

### R414..416 prospective | 15:57 UTC

R388 diagnostics include saturated distances and alignments where
most sequences have >50% gaps. Test whether alignment columns,
rather than changing the tree builder, are an actionable cause.
Use installed ClipKIT 2.11.4 smart-gap, amino acid mode with its
standard gaps (Steenwyk et al. 2020,
https://pubmed.ncbi.nlm.nih.gov/33264284/); do not assume trimming
is beneficial (Tan et al. 2015,
https://pubmed.ncbi.nlm.nih.gov/26031838/). Smoke test on first
alignment confirmed API returns 267/398 columns; no inference.
R414 compare gap load and projected reach of changed parents in
R387 design, with no outcome-based masks or MSA changes within
families. At least 20 retained columns and 10 informative residues
per sequence for action; otherwise retain the original tree.
R415 conditional if >=1% cells removed and >=.010 opportunity
in summed endpoint F1. Retain original input order and identifiers,
FastTree LG, and same guide/root procedure. Validate original calls
and confidence. R416: explicit paired additions, intersections,
unions and vetoes analogous to R390. Not a whole endpoint method
or a release. <2 GiB new scratch. 512 GiB free.
R411 108599: all 48 eligible, 6/6 pairs per size, activated
6/2/6/5 seeds at n=16/20/48/56. 12,268 added true / 798 false
native calls; 17,034/0 ancestral memberships. Mean dR and dF
positive in all eight native strata (.000538..004923 recall).
Native precision down in seven of eight, paired descriptive upper
bound strictly negative in five of eight. Every size fails,
even though the overall empirical development rule was promising.
R408 rejected. Do not run any new YGOB or reserve check on it.

    python complement_replay.py D R409-D
    python complement_transfer.py R410-pI I              # I=0..5, 2p
    python complement_audit.py R411-transfer R410
    python complement_effect.py D R412-D
    python complement_errors.py R413-transfer

R414 108601 submitted. Collect mask, bounds. Check proceed before R415.
R414: all 346 aligned families pass, another 36 have no trees and
stay bypasses. 70,533/74,077 aligned sequences have >50% gap or
ambiguous characters. Relative to the FAMSA inputs 30,555,381 of
133,748,726 cells removed (22.845%); 565 VGNC and 8,603 TF-A
positive opportunities. Proceed. Run gap_trial.py R414-qfo
(e5c 1p). Stored untrimmed family process wall sum 18,550.43 s
including alignment; not a matched FastTree timing.
### R417..419 | 16:04 UTC prospective, distinct product

R415 gap_forest.py R415-qfo job 108603, eight cores, e5c44d89.
R416 gap_effect.py R416-qfo R415 on frozen01 after collecting
families and jobs.

Seq uses complete cross-species co-membership in QfO because the
application does not currently produce native Seq pairs. Retain this
convention for all group-only comparisons. A pair of genes inside the
same ancestral family need not be orthologs at a shallower species
split. R417: diagnose the role of duplications *within the two
represented taxa*, not all copies elsewhere in the family. R418
conditional: assess a separate, actual sequence-only prediction
object, consisting of explicit pair calls and retained memberships.
Assign within each species pair independently at fixed R135 groups
from the primary HMM scores; avoid cutting outgroup relationships
when a post-speciation copy has multiple descendants. This differs
from R090 and R262 (partitioning the entire group) and R014 (vetoes
in a phylogeny with different scores). Never score a reference-guided
subset or treat this as a score improvement of the old predictions.
No change to membership metrics; compare closure and explicit
orthology side by side, full eligible denominators and negative
identities, retain the complete pair set and test on all panels.
Native research screens MUST NOT enter the established group-only
trade-off table or manuscript comparison. Consider an actual software
extension only if both R000 and R169+ (>=.002 mean over R135-Seq)
hold including no P/F1 loss on any endpoint, average recall no
worse than R135 and improved on R002, no per-benchmark loss in
recall vs R002, with proof of transfer and acceptable cost. Disclose
any decline relative to R135 including for a complementary pair
output. If needed use the findings to inform full group inference.

### R417 audit and R418-419 prospective, 16:10 UTC

    python seq_ambiguity.py R417-qfo
    python other_reports.py R417 ambiguity --datasets qfo

108610: full closure equals grouped positive and negative calls and
reproduces R135 exactly. Multi-copy on both sides accounts for
14,142/14,201 VGNC FP, but also 9419/22906 TP. Only 8 of these FP
are strictly reciprocal, versus 8795 of the true pairs. Requiring
a stronger alternative on both sides as a veto removes 13,789 FP,
but loses 100 TP (SwissTrees 996/175, TreeFam-A 2980/976). Upper
bound, not an acceptable rule. No scored pair exceeds 256 genes
in the three QfO panels. No threshold selection from individual
families, taxa or named genes.

R418: for every represented taxon pair in every eligible R135
Seq group, require two distinct *strict* reciprocal HMM anchors
on opposite corners of a four-gene rectangle. No match or tie
for an anchor means abstain. Use a second level protecting pairs
where either within-species affinity is >= the weaker anchor,
and a third requiring positive evidence for both within-species
comparisons. Require separation of the two anchors from their
respective runners-up (also the inside-copy links if guarded) on
all four ends (fraction >0, .05, .15, .30 or .50 of anchor).
Comparator is the above two-stronger veto without reciprocity.
No need to retain duplicate pair files: identical memberships +
the sorted packed veto with immutable masks reconstruct all calls.
R419: measure *all* of these policies including the ungated bound.
Deletion-only can satisfy the additional recall gate only in the
absence of TP losses. Future gains in recall must be real additions
with evaluation of group predictions, transfer and cost. Do not use
R199 or other failed validations for selection. 508 GiB available;
estimated <=1 GiB new output. R415, R388 and R179 remain active.

### R418-419. Pair resolution and net recall, 16:15 UTC

    python seq_partners.py DATASET R418-DATASET
    python other_reports.py R418 counts
    python seq_pair_score.py R419-qfo R418
    python other_reports.py R419 scores comparison --datasets qfo

R418 108611..13 (ordered OB, Three, QfO). On QfO 4,700,467 pairs
eligible, 1,982,297 with alternatives, 777,146 with two reciprocal
anchors, 682,184 after protection for recent copies. R419 108614
enumerated 17 explicit pair sets: all controls exact. Zero movers:
even the strongest criteria erase at least one TP. guard:0.00 loses
6/11/211 TP vs removing 13002/761/1876 FP on VGNC/SwissTrees/
TreeFam-A. VGNC precision .617296 to .950247. Conditional five mean
.751223 to .805234 but dR -.001338; not a gain for the published
method. 474 tests passed. Additional effort in R418 includes
JIT and I/O; no matched timing claim.

### R420..422 prospective: disjoint positive and negative evidence

Use the previously tested independent two-source spaced-HMM join
(dual_0.75_any, not the R199 failed winner), never alter this join.
Positive evidence requires leading comparisons from two different
source taxa, length ratio >=.75, no competing leader, disjoint
taxa, one step. Hypothesis: recovery of missed homologs between
groups and resolution of conflicting *within*-group copies can be
combined. Do NOT change grouping to suit the pair assay. Require
R186 exact group scores on all endpoints, R418 identical decisions
for unchanged comparisons, recalculate the 16 predefined rules on
the new memberships. Compare no veto, guard:0.00 (both anchors
stronger than within-copy evidence; principal contrast) and full
fixed set. No selection from YGOB, R137, R149-152, R196..199,
R265, R316 or other transfer challenges. Existing R187c 105 exposed
cases (development and exposed validation) for model development.
Require the R419 rules plus no negative mean P/R/F per stage and
condition vs R135 and no dF < -.005 in any case before a new,
locked challenge. Distinguish group contributions. No software
change for failure. Next seek a mechanistic explanation for
any recurrences. Estimated storage <1 GiB.

### R420-422 results and R423 transfer lock, 16:19 UTC

    python seq_dual.py DATASET R420-DATASET
    python other_reports.py R420 counts
    python seq_dual.py audit R421-qfo
    python other_reports.py R421 groups scores comparison --datasets qfo
    python seq_transfer.py R422-dev     # frozen01, spaced1.so, 3 cores
    python other_reports.py R422 scores summary --datasets dev

108617..19 R420. 108622 R421; 229,253 cross-pairs added, 164 new
guard:0.00 vetoes in QfO none affecting scoreable relationships.
No changes to existing vetoes. Dual group counts and scores equal
R186. R421 guard:0.00 (explicit) mean .810591 dMean +.059368, dR
+.007808; rank 6.4, but vs R135 VGNC dR -.000251 and TreeFam-A
-.002664. Group-only score .756420, not .810591. 108623 R422:
105 histories/conditions on exposed controls: TP added/lost
7508/7, FP added/removed 107/15165. No net P, R or F1 losses in
any of these cases. All 14 condition means pass for 15/16 veto
strategies plus no veto, not for alternative. 478 tests passed.

Lock **only** dual_0.75_any + guard:0.00 as predeclared. R423:
on YGOB use the exact R275 input and R141 CLI receipt to compute
the join, emit the veto set without reading any pillar reference.
Independent group scorers and R158 checked. Require dP >=0 and dR,
dF positive for YGOB group co-membership; use 20,000 paired pillar
resamples. Do not use explicit calls instead, even if that would
be favorable. If this fails no deployment and no alternate choice
here. Otherwise ten never-seen histories at 16 taxa, D20 L16 paired
rates, seeds 73263801..10; require nonnegative P, R and F1 per
condition for both products, per-case dF >=-.005 with no systematic
precision regression and positive mean recall and F1 overall.
Require independent validation vs frozen configuration and measured
cost before any release.

### R415-416 and R423 no-go, 16:22 UTC

    python gap_forest.py R415-qfo          # original e5c, 8 cores
    python other_reports.py R415 families --datasets qfo
    python gap_effect.py R416-qfo R415    # frozen01
    python other_reports.py R416 scores --datasets qfo
    python seq_yeast.py R423-ygob         # frozen01 + spaced1.so, 4 cores
    python other_reports.py R423 scores contrast --datasets ygob

R415 108603 1102.39 s, 8502.36 CPU s (8165.32 s invoked FastTree),
all controls matched. 192/346 changed unrooted topology, 18 differ
in root_change. Across 382 sets including 36 unchanged, 1,285,800
common pairs, 51,550 only untrimmed and 70,123 only trimmed.
R416 108624: after excluding current calls, novel opportunities
50,971 and 69,240, respectively. New TP/FP in TreeFam-A 33/7
untrimmed-only, 196/76 trimmed-only, 3645/480 in both. VGNC 3/0,
0/0, 439/59. No gain SwissTrees. 0/10 meet precision; alignment
consensus alone is insufficient with duplications. Preserve both
inference sets to assess orthogonal uncertainty alongside R390.

R423 108625. Both R158 and the 2nd implementation reproduce
controls. YGOB group transfer 576392/142505 TP/FP to 576983/142774.
dR +.000990 and dF +.000326 but dP -.000136886 paired 95% interval
[-.000234115,-.000043637]. New calls 591/269, marginal P .6872
vs target .801773; 269 more errors outweigh the precision budget
even though 14 more pillars are exact. No deployment, new histories
not generated. No tuning or ranking on this evaluation. Native
calls NOT compared to an ancestral co-membership reference. Nor
does transfer failure imply no utility of the within-group signal
for genuinely distinct, independently assessed hypotheses.
Single explicit policy confirmed no release. 479 tests passed.

### R424..426: local event rates, 16:26 UTC prospective

R177 used sequence identity, leaf-wise normalization and a pooled
taxon background, not tree branch geometry. R392 used raw branch
geometry but not expected species paths. Inspired by the separation
of gene and lineage effects in Rasmussen & Kellis (2011)
https://academic.oup.com/mbe/article/28/1/273/980067 . This is NOT
SPIMAP, a dated molecular clock, or a probabilistic reconciliation.

R424: on isolated R400 blocks, use actual inferred species tree
patristic lengths (not times), and unchanged FastTree paths. At
each relevant internal gene node estimate a relative rate on
crossing paths from nearby species-consistent splits *excluding
the event itself*. Give one vote per candidate speciation; median
over each such node's cross-child paths. Use 5 nearest resolved
nodes by undirected topology, include all fifth-neighbor ties,
no support imputed on bypasses. Also compare against the family
median excluding the event. Quantify path excess, within-species
competitors and branch continuity: earlier duplications with
losses can leave a longer path than the local taxon background
would suggest. Distinguish deep events incompatible with the guide
from strict ones. Tree replay must be exact for all eligible calls.
Hold out all reference relationships during feature construction.

R425: compare <=0.5, (0.5,1], (1,1.5], (1.5,2], >2-fold bins,
missing information separately, by source and MRCA compatibility.
Count adjudicated true and false relationships and concentration,
without treating unlabelled cases as errors. Test whether disagreement
changes error concentration before building any rule; this is an
exploratory analysis. R426 conditional: if helpful, re-examine
copy-resolved recruitment and test new robust local evidence
on full panels at R000/R169 gates; no alternative from YGOB.
Re-use gene trees and R400 labels. 506 GiB free, <=2 GiB estimated.

### R424/R425 measured and R426 contrasts, 16:30 UTC

    python event_rates.py DATASET R424-DATASET
    python other_reports.py R424 families
    python event_diagnostic.py R425-qfo
    python other_reports.py R425 scores --datasets qfo

108628..30 R424, 1533 parent control replays. QfO 1,337,095
on-tree assignments, 642,911 strict, 1,335,040 usable relative
estimates. Initial test fixture had a 7 x 4 tip-only LCA table;
fixed to the 7 x 7 node table, all 3 checks pass. R425 108631:
same strict flags and ordered keys as R394. Among novel strict
TreeFam-A pairs in the 5 local bins, 17/2, 366/60, 478/48, 85/13,
9/29 TP/FP; for strict calls closer than any within-species copy,
15/2, 68/3, 108/7, 6/1, 1/0. On VGNC strict 253/22 vs 156/1
closer than within-species copies. Very short paths are not
infallible. Longer than 2x not uniformly bad across endpoints.
These are correlated effects of divergence, not absolute times.

R426: assess no rate criterion, a local 2x ceiling, a two-sided
factor of two or 1.5 and a joint 2x band on local, global and
whole event rates. Require >=3 neighbors for all rate policies.
At fixed inferred strict and overlapping-free (including uncertain)
speciations, compare strict mutual HMM evidence, closer-than-own
patristic evidence or both, plus either. Prioritize agreement and
the closest-to-expected path. Evaluate one copy or up to four in
the resulting ancestral group; no removal of existing pairs.
R169+ no change. Primary controls = no rate, same ranking without
runtime claim. Conditional exploration not a deployment.

### R426 and R427-429 prospective, 16:34 UTC

    python event_score.py DATASET R426-DATASET
    python followup.py R426

108632..34. 14/80 pass point gates vs all 3 controls, 0 advance.
Unconstrained best base:all:either:4 gains .005412 but decreases
precision in VGNC and TreeFam-A; narrow:strict:rbh:4 +39/0 VGNC,
213/8 TreeFam-A and 34/0 Three gains .00156217, below .002.
485 tests passed, three local-rate checks including scale.

R427: fix A=narrow:strict:rbh:4 from R426 and
D=weak90_d1:strict:novel:4 from R407. Distinct proposed pairs,
not necessarily compatible groups. Apply local paths to strict
novel D across gene-tree nodes originally inferred as duplications.
Do not set times from a binary resolution of a weak edge. Use
original FastTree paths in all cases. Reproduce A ordering
exactly, compare overlapping rate calculations, strict bits and
original/bypass memberships. Use the exact D prioritization.
R428: controls A and D; sequential union A then D. Contrast D
unrestricted as a sensitivity check against requiring D local
agreement within factor 1.5 or 2, or joint local and family rate
within 2, or local 2 and HMM support, local 2 and mutual HMM,
local 2 and inside-copy agreement. 4-copy ancestral limit, never
overwrite existing native calls. Require both single arms match
per endpoint exactly and incremental rate requirement on D for
challenge qualification, plus R169+. No assuming independent
errors across branches. If >=1 qualifies, R429: select highest
mean eligible prior to transfer, lexical ties, verify exposed
WAG R370 histories without fitting parameters to that transfer.
Require by-size and rate nondecreasing native P/R/F, positive
average R/F, nondecreasing ancestral scores, each dF >=-.005
and meaningful activation. Do not select from LG or transfer
results. If none, quantify available tradeoff. 504 GiB available,
<2 GiB estimated.

### R427-R429b fixed pipelines, 16:42 UTC

    python event_augmented.py DATASET R427-DATASET
    python other_reports.py R427 layers
    python event_joint.py DATASET R428-DATASET
    python followup.py R428
    python event_rate_transfer.py R429b-transfer      # 1 CPU, frozen01

R427 108638..40 full exact on every R424 value recomputed;
5,412/14,149/135,453 additional strict candidate pairs on OB,
Three, QfO. R428 108641..43 independently reproduces both solo
arms. Three of six rate-guarded combinations advance. Lock **band**
(.82643524 mean, +.00233135). +40/0 VGNC, +401/8 TreeFam-A,
+34/0 Three. Unfiltered is diagnostic only, not an option.
R429 108644 stopped before scoring the empty family panel at
moderate_73263203 (source 2170b858b82a849c8bf1b8a52403de13f87151a7bb4d42b5110da28102956dcc).
The immutable R410 generated an empty records.json and no calls.npz,
not an absent records.json. 488 tests passed prior to the assertion.
R429b 108645 on a fresh directory checks list/count/optional artifact
consistency, no changed exposures, decision, or gate. Added test.
R410 supplies only its existing label-free tree inputs and frozen
controls; no alternative selected using validation cases.

### 16:44 UTC R430-432: distinguish retained from shattered parents

R406..429 concern entirely isolated copies from earlier groups.
An independent hypothesis: even without any membership intervention,
weak internal splits of **already retained** trees may be assignable
as speciations in all local parsimony optima. The R204 single shared
taxon heuristic did not resolve weak blocks, and did not address
stronger multilateral overlap. Apply the R406 weak-edge solver on
all originally reconciled candidate gene families, not just missed
pairs. Use identical R139 QfO raw and rooted input on the exposed
QfO benchmark as stored (never regenerate a more favorable root).
Verify every family against preserved checksums and R122 calls,
including the zero-contraction control and unmodified groups.
Do not change a relationship spanning two current root groups.
The two support thresholds (.70, .90), 1/2 duplication cost, ties,
unmeasured edges, >7 boundary, and root policy unchanged from
R406. Also quantify unrooted-split support versus legacy labels.
No extra trees or reference labels in inference. R431 quantify new
opportunities unfiltered and with direct evidence, strict vs
uncertain resolutions, by stage and complementary controls. R432
only if measurable opportunity for a safe improvement. Require
R169+ without relaxing endpoint guards. Estimated scratch <1 GiB
with 504 GiB available. Use up to 6 physical cores.
### 16:50 UTC R429b/c negative transfer; R430 verified

R429b 108645 finished, 242.71 wall, 242.15 CPU s, 691780 KiB.
All 24 WAG cases passed the independent count audit. Neither rate
lost native recall on average, no F1 loss per case. But the 16-taxon
precision changes moderate -.000201791 (+579 TP/46 FP), accelerated
-.000197896 (+300/41) both exclude zero in seed-paired intervals;
recall +.002827/+.001479. At 56 taxa respective dP +.00004789 and
+.00005515, recall +.002886/+.003153, +3522/49 and +3825/51. Both
sizes have subset precision losses. Small exposed challenge, not
independent validation of a new default. Reject and do not retune.

R429c 108651 30.92 s reproduces 8226/187 from distinct evidence.
At 16 taxa original-tree calls A +870 TP/7 FP, weak resolutions D
+9/80; 56 taxa A +7261/1 vs D +86/99. All false additions cross
tracks; no mistaken unrelated family. Even with a corroborating
path, assigning speciation after weak contraction does not identify
the correct descendant in general. Do not infer that A would meet
selection criteria by itself (R426).

R430 108650 rechecked 24295 raw/rooted family identities, guide and
10291184 coordinates (5578102 original positives) exactly with
zero contractions. 74900/421199 non-root internal branches have
different metadata when mapped by split vs stored node; inspect
representations before interpreting. Alternatives propose 188477
to 238591 new pairs while excluding 96824 to 121225. R431 next.
491 campaign tests pass. No changed default or publication claims.
### 16:53 UTC R431 -> R432

R431 108653: at most 327240 new coordinate pairs. Even a hypothetical
perfect classifier of that union adds 190 VGNC, 39 SwissTrees and
408 TreeFam-A TP, +.004996 five-way mean F1. The raw union includes
10/16/45 endpoint FP; original calls potentially lost (intersection
of allowed sets) 105/3/247 TP, not justified by 3/0/20 FP removed.
Use only additive changes. No label-dependent pruning in inference.
Keep fixed membership, old and alternative confidence separate.
R432 cross thresholds, both duplication costs and their intersections,
possible/certain/strict uncertainty classes. Seek support (a)
independent reciprocal or not-contradicted HMM, (b) quartet older vs
younger copies, (c) nonshared species vs shadow of duplicate, (d)
R170 family-species relative divergence in the existing range. Distinct
test of original root constraints, no new tuning on transfer. Require
R169+. Prefer one simple rule across families, robust to cost weights;
before any reconsideration require exposed simulation controls and
independent confirmation as usual. Do not use old node support to
infer weak splits; positive_paralogy / species_overlap is independent
of duplicate event confidence. Report metadata effect separately.
### 16:56 UTC R432 results, R433..435 design

R432 108654, 42/408 protect all P/F1, 0/408 advance. Taking
the union increases mean F1 .00435906 but hurts all QfO P,
worst -.00347670. Even the best passing +.00100281 doesn't
justify implementation alone. Weak70 BOTH costs, strict consensus
in every optimum plus an aligned margin >0, no quartet conflict
and no strong opposing HMM nomination ("B") adds 17997 within
original roots; 60/0 VGNC, 6/0 Swiss, 63/1 TF-A. Use the strict
both-cost consensus for robustness, not post-hoc support/node labels.

R433: fix B and the original R426 winner A (on shattered parents,
no contracted edges there) in disjoint strata, no search across
combinations. A and B had individual effects before any combination;
WAG now exposed for other methods and informed the motivation,
not a confirmation. Keep A membership, add B within **pre-join**
root groups only. Recheck disjointness and exact component counts.
R434: if R169+ passes, reconstruct B from the inferred species tree,
raw/rooted trees, actual alignment and reproduced CLI HMM nominees
for each WAG case (R371). Rebuild A using R410 raw tree artifacts,
with count check vs R429b if available. Use R429b gates (no negative
mean P/R/F1 per rate/size, investigate any declines; include both
ancestral and native, independent set verification and seed intervals).
Inactive and failed cases not imputed. R435 attribution by channel
and known duplication track. No alternative chosen on this challenge.
If the locked AB survives test LG independently then unseen histories
before reconsideration. Applications must pay at most the allowed
budget or give strong justification; in particular new trees may
prove unaffordable. Never weaken the precision gates.
### 17:02 UTC R433 and preliminary R434

R433 108655..657 frozen AB preserves P/R/F1 on all five. Membership
effects of B are zero by design; OB and Three scored on groups, no
imputed native-pair count for either. QfO fully materialized. New
VGNC 99/0, Swiss 6/0, TF-A 276/9, Three 34/0, OB 0/0. Five-way F1
.82630080 (+.00219691); rank stays 5.0. R434 108659..664: CLI
graph re-clustered and nominee counts verified, inferred groups and
HMM evidence only. WAG group and pair means nonnegative on all four
strata; five 16-taxon cases dP<0, so R435 108665 independent audit
pending. If R435 passes, repeat exactly the rule on R367b (LG+G4,
20 and 48 taxa, six pairs each). These are also exposed. Require
same metrics and gates for both sizes/conditions. No challenge if
the WAG audit fails. Do not reselect AB or any component on LG.
### 17:04 UTC R435 WAG verified; R436 LG smoke

R435 108665 reconciled all 24 native/ancestral paired scores.
16 taxa native mean dP +.00003266/+.00000233 (moderate/fast,
both paired CIs overlap zero). 56 taxa +.00008874/+.00010066
(CIs positive). No ancestral FP, but 20 native FP among 8459
additional pairs, all different tracks. A exactly reproduces
870/7 + 7261/1 in R429c, B 194/6 + 114/6. At 16 taxa burst
precision alone falls by .0000199/.0000282; 56 moderate -.00000382.
The additive rule can pass overall while still making local errors.
No claim of improved precision everywhere. R436 108667..672 complete
24/24, first pass negative P on 20 taxa moderate. R437 108673 set
audit. R438: paired bootstrap where multiple units identified, VGNC
linked-unit checks and omitted taxa for AB, against R135. A diagnostic
regardless of promotion, do not select alternatives on this evidence.
### 17:09 UTC R436-438

R436/437 tested the exact R433 projection on 20 and 48 taxa
(R367b). Independent set check all 24, ancestral precision and
native F1 nondecreasing; moderate 20-taxon native P -.000018296
(95% paired [-.00005284,+.00000678]), recall +.0010463, +267
TP/10 FP. Despite a CI including zero the point guard fails.
Accelerated +.00001131 P, +.0013408 R. 48 taxa both positive
P/F1/R. Every added native error still arises from different
copy tracks. 20 taxa A 271/0; B 334/15. 48 taxa A 2501/4;
B 175/17. R434..437 all 48 actual family sets contain no
repeated-tip single-species raw-tree case (a tree would be
required by disjoint_transfer.retained). New replays must use
the complete CLI eligibility predicate, including the
distinct-species requirement. No change for these inputs.

R438 omissions scored on fixed predictions, not rerunning.
All 49 SwissTrees, 12 Three Kingdoms, 15 TreeFam-A and 4 VGNC
leave-taxon-out dR positive. One TF-A deletion (index 52) dP
-.00003162. Swiss delta F1 .000550 [0,.001328], 3/18 units
different. Three +.002652 [.000309,.005733], 5/255 units.
OrthoBench 0/70 changed. VGNC 77/16836 linked units changed;
no one-unit omission reverses dP. AB remains a negative
experiment, no test on final reserves or change to defaults.

Reproduction (R138 frozen environment, all projections 1 CPU):
    python retained_effect.py R431-qfo
    python retained_score.py R432-qfo
    python followup.py R432 --pairs-only
    python disjoint_events.py D R433-D
    python followup.py R433
    python disjoint_transfer.py R434-pI I
    python disjoint_errors.py R435-transfer
    python disjoint_lg.py R436-pI I
    python disjoint_lg.py R437-transfer
    python disjoint_influence.py D R438-D

D in ob/three/qfo, I in 0..5. Use other_reports.collect on
scores and attempts between prediction and independent audit,
then gates/intervals/strata/origins/audit on transfer; preserve
job receipts. No estimate of the original CLI timing from these.
### 17:10 UTC R439..442 paired site contrasts (new screen)

R248 jackknifed whole trees in a different pool. R114b/R119
used the difference of two identity scores, not the variability
of the same sites under an alternative assignment. Hypothesis:
a pair with a stronger competing copy is suspect, but a tiny
difference supported by one segment is not convincing. Conversely
two young copies may both match an outgroup. In already inferred
shattered parent alignments and retained ambiguous trees compare
XY, XZ, YZ using only columns unambiguous in all three, Z each
other copy in Y's taxon; repeat the other direction. Symmetric
self-adjusted BLOSUM62, 2*Mxy-Mxx-Myy; no new alignment, tree
or search. Group sites by 32 consecutive alignment columns,
sandwich-style scale of paired differences (residual block sums,
finite-block correction, denominator floor one score unit). A
descriptive stability index, not a p-value. At least four covered
blocks and 48 common sites to judge a competitor. Missing and
absent competitors are distinct. Young-copy explanation requires
YZ to beat both XY and XZ on the same columns. Require agreement
against each alternative; also record strongest contradiction.

R439 label-blind observation over R424 tree calls and all R430
possible new internal pairs. R440 adjudicate by copy evidence,
compute opportunities. R441 compare simple reciprocal and young
copy protections with independent HMM leaders and local rate or
parsimony, zero/1/2/3 block-scale units; no label-dependent branch.
R442 only across disjoint components that clear every point
requirement separately; R169+ still binds, rank by five-score F1.
No choices on previously exposed transfer, new independent
confirmation required. No editing completed experiments. Scratch
estimate <1 GiB, 497 GiB available.
### 17:14 UTC R441e/i choices, before R440

Treat extant opportunity classes separately to avoid any compensation.
Strict speciation for external A-like joins, budget four copies as
before, with local 1.5x (narrow), 2x (band), no rate control and
reciprocal, any direct HMM or no direct requirement. For internal
use inferred speciation with .7/.9 contraction in both optimal-cost
solutions (strict vs universal mixtures), without contradictory HMM
or crossed quartet, with/without the original identity-lead condition.
Prospective site guards: all competing copies tested, only direct
wins or allowing young duplicates, >0/1/2/3 block units, with and
without abstention for unopposed pairs with >=48 common residues.
A veto-only variant rejects measured negative alternative beyond these
margins. Include no-filter controls, including exact AB. Separate
R441 (external) and R441i (internal, QfO). R442 combination only when
both components individually point-pass, all R135 P/R/F nonnegative,
and site rule has at least one unit margin with positive evidence
(no pure veto). Rank each component on its five-endpoint mean,
tie by stricter required margin, fewer extra pair calls then label.
Preserve both strongest rules. No re-selection after transfer; WAG/LG
and previous 7 conditions now exposed; any advance still needs fresh
challenges. B means an assignment exclusively inside a preexisting
orthogroup. Actual family memberships unchanged by every B.
### 17:19 UTC R439..442 results and R443..445

R439 108681-3 79,863,550/80,349,831 usable competitor contrasts.
1,337,095 QfO external and 327,240 internal candidate scores.
561.59 CPU s on QfO for both, plus prior alignment/tree cost.
R440 108689. Shattered strict TreeFam-A 955/152 TP/FP opportunities,
241/12 direct positive (>1), 545/52 with young conservative
support at >1, 252/9 at >3, before HMM ranking, conflict or cap.
For internal same tests 126/20, 27/0, 66/2, 40/0. The finding
predates no locked threshold; R441 policies registered above.
R441 108690..2 50/225 point-compatible, 14 advance; best
narrow_tree:young.1.all +.00275071. R441i 108693 88/200 point,
none advance; weak70_certain:young.1.all +.00133143. Both
require a measured advantage over all copies OR a clearly
younger sister pair; no-competitor case requires 48 shared
residues. R442 108694..6 .82817707 rank 4.7, dMean .00407318.
Additional 134/0 VGNC, 6/0 Swiss, 608/20 TF-A, 35/0 Three, OB
unchanged, all marginal dP>=0. Preserve full rank and resource
limitations. The result is not independent. No altered scorer.

R443: lock the R442 winner as specified, exercise under 4 sizes
(16,56 WAG; 20,48 LG+G4) and two rates each on 48 exposed histories;
recompute A and B from inferred trees. Use isolated and retained
layers, distinct membership vs native. R444 read back all sets and
strata independently; R435 gates per each size, any negative overall
mean dP/dR/dF1 per condition+product rejects; investigate subset
and individual differences. Same requirements as R434-437. No
falling back to an alternative on these cases. R445 (diagnostic):
reproduce every external and within-group choice using independent
direct logic from input features and summarize site scoring costs.
Resume the same guards on any other cases, genuinely unseen
validation required before release.
### 17:24 UTC R443-445 complete; R446-451 design lock

R443 108697..702 and R444 108705 verify all 48 exposed simulations,
both products and all denominators. 45241/11 additional native TP/FP,
zero extra ancestral FP. No stratum has a mean precision loss; no
case had a drop in F1. Individual dP -.00000627 (73263203) and
-.00003410 (73263205), both accelerated, 1 and 3 errors; all 11
errors across all four sizes from different tracks, not unrelated
families. dP intervals positive in all 8 overall native strata.
Limited to these six paired seeds in each setting. R445 108706..8
reproduced every R442 group and additional call directly. Retain the
10,038-row R439 per-alignment file as scratch (regenerate via
other_reports.collect). R445_costs contains source digests and totals
instead. QfO shortlist reduces need for triplets from >60 million
to 27,343,850. R443 uses the reduced search, not all contrast cells.

R446 prospective before generation: R442 fixed policy only, 18
and 52 taxa. Previously unused 73264101..106 and 73264201..206,
six paired trees per size, same 72-locus heterogeneous chronology
and paired .35/.85 rates but JTT+gamma, alpha .75, four categories.
After sequence evolution 10% probability per gene of losing one
terminal segment (10-30% of length), next 10% of losing a contiguous
internal 5-15% by label-blind independent RNG, same coordinates across
paired rates. These are synthetic challenges, not experimentally
validated protein properties. No other settings chosen using these
data. R447 four-core fresh pinned R138 CLI Phy per case. Independently
project A+B on actual induced families (FAMSA/FastTree for shattered
parents), no inherited alignments/trees on these cases. R448: audit
every native and ancestral set. Same R435 point gates, >=4 complete
pairs at each size and >=2 active seeds, require paired controls for
both rates for interpretation, no negative mean dP/R/F throughout
sizes/rates/products, investigate every adverse case and subset.
If too many marker failures, count them, no imputation or supplied
guide. No escalation to final confirmation on failure.

R449/450 concurrently evaluate the fixed candidate on the exposed
seven-condition R034/R102 small panels (105 attempts including
original seven no-marker cases). Exact R133 control counts required
before judging. Require native P/R/F nonnegative by condition and
panel. No prediction claim on marker failures. R451 yeast change
conditional on prior gates; do not adjust decisions on R158. Any
new candidate still needs production implementation, fresh validation
and the never-exposed final reserves. Finite budget: respect previous
cost targets, and with ~500 GiB free gate new large runs on scratch
inventory. New small panel budget <15 GiB.

### 17:38 UTC. R446 and R449/450; R452 design

R446 108710..721 complete, 12 independent histories. 51,336
genes before rate pairing, 5,072 terminal truncations and 5,209
internal deletions (455,488 residues removed), 2,509,224 true
pairs across both rates. 499 GiB scratch remaining. R447 uses
contrast_controls.py (108722..733), R448 contrast_check.py
(108734). Logs in $REC/logs/r44*. Preserve and complete these
regardless of the following decision; no new policy selection.

R449 108735 runs contrast_standard.py R449-standard (R138, two
physical CPUs, local smoke outside Slurm refused unset thread
budget as expected). No isolated parent in this panel. Rerooted
legacy raw trees in a private temporary view honoring R138 same-
partition midpoint policy; 98/98 R133 count agreements and
61,760 calls replayed on 1,891 reconciled trees. Three dev and
four validation histories without connected markers. Of 296
internal proposals, 71 were called. R450 independent set scoring
108736 (contrast_readback.py R450-standard R449_JOBS_SHA256)
confirms 42/8 dev extra TP/FP and 21/0 validation (exposed),
agreement in all 98 cases. Mean F1 nonnegative in 14/14 strata
but dP <0 for dev baseline, turnover and missing20. Reject R442,
cancel the *conditional* R451 evaluation; do not optimize on YGOB.
The R448 independent JTT evidence remains useful for the limits of
the method. None of the final reserve seeds have been examined.

R452 diagnostic: account for every extra native call and every
error on the standard panel by ancestral family, simulation seed,
copy competition in the inferred family, available native calls
at the same split and HMM leadership. Distinguish direct HMM
support from missing opposing evidence. No threshold tuning.

### 17:42 UTC. R452 results; R453-455 design

R452 108737 71/71 additions accounted for, including 8/8 errors in
three case-families (two distinct seeds; baseline and missing20 share
a seed). All eight pairs lie WITHIN true ancestral families. Each
had two reciprocal HMM votes (38/63 TP). Six had a competing copy
in one endpoint's taxon and two were unopposed; all eight have
partners in the same inferred species daughter without an equivalent
partner in the opposite daughter, but 51/63 TP show this conflict as
well. A terminal vote or missing-partner veto is insufficient. No
membership result can demonstrate native orthology on its own.

R453 prospective hypothesis: recent copies might be better compared
as descendant lineages than by the most similar extant genes. Use
only the isolated 2..1000 part of the frozen pre-refinement families,
not the weak-edge change rejected above. For each binary species split,
restrict its aligned gene tree to the descendant taxa, then identify
maximal subtrees pure for each of the two daughter sides. Exclude native
multifurcations in the species guide from new calls at that split.
Compute identity over average ungapped length on FAMSA alignments,
average over distinct taxa equally in each block, and rank cross
blocks by mutual unique best. Orthogonal variant: remove row and
column means (average four-block contrast) on duplicated splits,
to reduce terminal rate effects. This is not a calibrated test,
and does not presume orthology of the members. Preserve independent
HMM evidence and actual zero-contraction gene trees; no use of truth
or current QfO labels to set lineages. No calling on bypasses.
R454 before choosing any policy: where can block contrasts add true
calls beyond R135, how often are they wrong, and what is their
optimistic ceiling? R455 only if potential over +.002. Use existing
cap/no-loss and score conventions. Reconstruction must be portable
across inputs, preserving unchanged upstream gene families and
native calls. Do not reuse new JTT as independent confirmation.
R179ABC and R388..390 continue, R447/8 still in progress. 513 tests
pass on the frozen package. No manuscript changes.

### 17:47 UTC. R453/454 and a complementary block screen

R453 108740..2 (2 physical CPUs per input, 14 GiB).
R453_inventory: evaluate 886,991, 730,604 and 12,270,664 possible
crossing relationships on OB, Three and QfO; retain 91,606,
270,152 and 1,202,109 raw/centered mutual predictions in 3,054,
6,486 and 44,456 block matches before previous calls. Native
alignment processing and matching 79.36 CPU seconds on QfO
(slate of existing trees, not end-to-end). R454 108744..6.
Even the impossible oracle (keep only true additions, incorporate
membership effects without FP) yields +.012731 mean F1. No direct
OB or SwissTrees improvement possible here. All: Three 35/0
extra TP/FP, VGNC 258/23, TF-A 2800/497. Novel TF-A 982/303.
Raw and centered agree on 1713 TP but also 351 FP. Purely
average quartet ranking is not sufficient. Raw unique and
non-centered in both-sided tests supplies 459/29 TF-A. R455
justified on ceiling, but require substantial discrimination.

R455 test evidence on raw/recentered maxima, their agreement
where defined and raw honoring one-sided splits. Cross three
assignment hypotheses (any, reconciled, strict speciation) with
independent HMM contrast (block, terminal, reciprocal) and existing
R424 rate and R439 site scores for reconciled calls. No ambiguous
ties. Rank by mutual HMM and observed block margins; max copy cap
4, earlier guard. Test the hypothesis that the weakest terminal
copy's evidence matters for membership as well as the strongest.
R456 measure R439 matched blocks on the complete R453 data, including
unreconciled calls, verify every overlap and record cost. R457
only if optimistic novel scope passes and R456 replay matches.
Preserve R441 A control in isolation (never combine with rejected B).
Screen without transfer labels; before transfer pick a single
non-control real nominee through R169+, investigate departures
from historical and R135 P/R/F1 separately. No retrospective
threshold changes.

### 17:50 UTC. R455 and R457 preregistration

R455 108750..2. Ten of 72 settings protected, none substantial
by R169. Strict reciprocal block partners (any:strict:best) gain
+.00176603 mean, +82/0 VGNC, +216/9 TreeFam-A, +34/0 Three;
the unconstrained top gains .008471 but loses both VGNC and
TreeFam-A P. R456 jobs 108747..9; all overlapping site scores
must match. R454 novel ceiling .004058 supports R457.

R457 keep R441 external-only calls as fixed anchor (restore
only strict narrow locally calibrated events with site opposition
checks). Reproduce that exact projection and the R455 strict-
reciprocal positive control. Evaluate whether reciprocal lineage
agreement provides additional evidence outside those anchor pairs,
with and without a site-contrast pass, then whether a new match
that was not called on the restored tree can add reliable pairs.
Use raw, both where defined, or union of contrast matches; require
R439 young+direct>1 (max with young, min over all rivals) or
direct>1 alone, require 48 comparable residues for no rival; and
require block reciprocal HMM, focal HMM or focal reciprocal hit.
Do not change the anchor projection: fixed order anchor then old
sister consensus then novel. No retained-family reassignment.
Select the best non-control per unrounded mean F1 only after
R169+ and requiring at least one new benchmark positive call
and a mean F1 improvement compared to the independent anchor.
Tie break fewer new pairs then lexical. No new thresholds from
JTT, WAG, LG, YGOB or final confirmations.

### 17:53 UTC. R456 exact; R457 locked before any JTT scoring readback

R456 108747..9, all 59,157/237,188/812,393 paired site scores
identical to R439; QfO CPU 352.78 s for 1,202,109 newly evaluated
pairs. R457 108753..5 verified A and L projections independently.
Eight of 58 including controls protect all points; seven reach
+.002 over R135. A+L .827339154 (+.003235265, rank 4.7),
OrthoBench and SwissTrees unchanged, VGNC +124/0 TP/FP, Three
+35/0 and TreeFam-A +534/22, marginal P .96043. Narrowest TF
precision gain +.00002112, little tolerance for error. Unfiltered
A+L+young:any:block .8283193 actually loses TF precision.
A+L nomination per lineage_joint.choose. No B, no unreconciled
or weak tree calls, no extrapolation to other policies. Anchor as
above, followed by strict reciprocal within-parent HMM matches
supported by strict inferred speciation and a raw or centered
reciprocal block match, same deterministic priority as R455.

R458 direct evaluation on the 48 exposed WAG and LG cases.
Recompute from scratch given fixed group/candidate tree inputs;
no R439, R453 or R456 caches. R459 independent re-score and
fragmentation/strata. R460 rebuild on empirical data and require
all three projected memberships and all native keys identical
to the A+L selection via the screened arrays. R461 optional
yeast membership transfer only after these and R462-3 pass.
R462 additional validation: replay A+L unchanged on the same
R446 JTT cases as R447/448 without selecting on them (we have
seen completion statuses only). R463 independent audit. This
is a second exposure to the same simulated histories, not a new
holdout; because R442 being tested on R446 was used in choosing
A, treat JTT as validation-exposed, not final confirmation.
Exact same gates R444/448: nonnegative mean dP/R/F1 per
taxon count and rate and product; positive native recall and
F1 gain overall per size; >=4 complete pairs, >=2 active
and no case dF1<-.005 or mean fragmentation increase. Review
every negative subset. No fallback selection on these transfers.
R449 shows no isolated family for A or L in all 98 small
controls. Hence no changes there, seven unscored, no positive
evidence in favor of the external-only proposal from inactivity.

### 18:00 UTC. R458..460; R464-466 double-origin stress design

R458 108756..61, 48/48 predictions. R459 108765 independent:
46,078/16 new TP/FP, native dP+.000184, dR+.006858, dF+.003979
on average; all eight size/rate point guards pass for both products,
37/48 active. Adverse native dP cases: accelerated 73263205
-.00002867, three errors in A (three separate loci); moderate
73263503 -.00000804 from L, two errors at one locus. All
16 errors are between different expansion tracks (11 L, five A),
not ancient or unrelated genes. No negative precision stratum means.
67,065/0 added ancestral co-memberships, dR+.006188, entirely
in burst loci. No demonstration of protection of ancient duplicates
when the method is actually active there. R460 108762..4 recovers
every A+L decision from the original trees and primary HMM hits;
QfO 109,406 additional native predictions, 13,862 beyond A; 228.16
additional CPU s given precomputed trees. Software projection,
not a CLI timing. R447 11 of 12 shards complete, final one active.
R461 eligibility also requires no unresolved negative precision
stratum, as in other yeast transfers. Never retune on those results.

R464..466 prospective complementary stress. Test BOTH the current
R138 and fixed R457 A+L. Earlier paired stress included isolated
pre-root paralogs, but no bursts in those families; here simulate
two pre-root lineages with differential retention AND post-root
expansions in each. Six independent artificial histories each at
24 and 44 taxa, seeds 73264701..06 and 73264801..06; moderate and
accelerated proteins evolved on identical histories, existing WAG
protocol. 24 single-copy loci, 12 conventional in-clade expansions
and 24 two-founder loci. For these, .03/.30 stems relative to
species depth, 8/16 tracks per affected daughter clade, balanced
random species retention plus shared taxa, preserve descendants of
each expansion. Randomized opaque IDs; audit serialized LCA
truth independently. Failure to activate on double-origin loci
is lack of evidence, not a success. Distinguish ancestral membership
from native orthology. Preserve the scores of the unmodified app
even when a new overlay is ineligible. No changes to the candidate
using any outcome on this new challenge. This is not a replacement
for the original independent reserves or an attempt at emulating
any actual yeast lineage. Record validation and failed attempts.

Existing R447 uses <100 MiB/shard for 52 taxa; R464-466 budget
<15 GiB total on 498 GiB free. 12 shards R464, four simultaneous
four-core R465 comparisons maximum via Slurm dependencies; use
original e5c44d89 and fixed R138 CLI, include any marker absences.
R466 independent raw and control counts, 20k paired draws, same
coverage and acceptance gates as R448. At least 2 active paired
histories for double-origin strata per size, no mean dP/R/F
loss at either rate or product vs R138 on the whole set or this
active stratum before further consideration; inspect every dP loss.
This experiment gauges the limitation of the trained recovery step
independently from the R461 transfer decision. Do not skip it even
if R461 is negative. No default change on transfer failure.

### 18:03 UTC. JTT replay

R447 108722..33 24/24 complete. R448 108734 independent control
and A+B assessment: 22,554/6 extra TP/FP, 40,570/0 ancestral,
no overall adverse dP per case. This does not rescue R442 given
the separate R450 rejection. R462 108766..71 A+L applied to
the same 24 controls, exactly as locked. No alternative selection.
The reserved final simulations 73261501..10 and 73261601..05
are not part of these tests.
R463 108772 verified all 24 A+L cases: 23,352/1 additional native,
41,736/0 ancestral. One mismatch within a burst at moderate seed
73264101, in A. All 1,604 extra L calls correct, no adverse case
dP on the full endpoint. No precision-stratum mean decline, every
paired history active, mean native dP+.000236 dR+.008515 dF+.004948.
This is not a species-population or real-protein generalization
interval. R461 YGOB activated under exactly this lock (108773).
R464 simulation design and truth tests established before generation;
528 research tests passed via the R138 environment.

### 18:13 UTC. Transfer rejection and likelihood sensitivity

R461 108773 reproduced baseline groups and evaluated exactly the
pre-chosen A+L (R457, R460) in YGOB. Two eligible parent trees;
118 new native calls (17 unique to L), 45 joins. Of the *pillar*
co-memberships added, only 78/236 correct. Relative to the R158
recovery Phy run, dP -.000251603 (paired pillar bootstrap 95%
-.000346804 to -.000168394), dR +.000130634, dF -.000053255.
R467 108799 reconstructs the full partition via the accepted
links, anchors first. A directly and indirectly accounts for
38/63 and 37/81 added pillar TP/FP respectively; L 1/7 and 2/7.
Twenty induced FP are within species and cannot be native
ortholog predictions. Do not re-select or optimize on pillars.
R464 108774..785 generated all 24 founder challenges, R465
108786..797 frozen matched control jobs, four concurrent at most.

R387+R388 (108469,108555..558) IQ-TREE finishes all 346 in
77,280.83 summed CPU s (median 134.2 s), not an end-to-end
estimate. R389 108559 replayed both sets under identical guide
and reconciliation. 36 inactive, 316/346 unrooted RF>0, 50
root changes. 1,043,240 calls common, 294,110 only FastTree,
439,652 only IQ-TREE. R390 108798: when recovering *additional*
pairs from those parents beyond R135, IQ-TREE gets 444/84
VGNC and 3,951/690 TreeFam-A TP/FP, FastTree 442/59 and
3,678/487. Even intersection 406/56, 2,877/300. No Swiss
change. None of ten strategies retains point precision. This
does not estimate replacing the entire production tree engine.

### 18:23 UTC. R468..471 remote support and competition

532 research tests before a8d3c49d. 494 GiB free, budget <=2 GiB
incremental, use frozen01 and retain label-free R185/R186 nominations.
R468 108800..802 asks whether band or emission sensitivity matters
after recovery. This is a detectability diagnostic on *known* pairs,
not a search benchmark. Repeat the complete directed R003 scores and
E-values, then for each band/matrix score identical targets and one
per-protein shuffle (same order/length/composition; seed 61125).
Use built-in matrix constants with actual transition costs, not a
claim of calibrated statistical significance. Do not use lists of
positives, negatives or their properties to nominate any pair.
Across 2,127 disjoint, previously weak missed positives, adjusted
BLOSUM62 band 192 passes one direction in 546 cases (252,79,9,17,189
in OB,Three,VGNC,Swiss,TreeFam-A), unrestricted 594; shuffled detections
across 149,104 endpoint rows incl negatives and retained predictions
882, 1,230 and 1,727 for 64/192/full. BLOSUM45/50/80 and PAM240
yield 114/134/641/354 against 2,839/2,553/5,755/3,297 shuffled. These
counts are not unique across endpoints or error probability estimates.
Test the intermediate band to limit extrapolation, not a global swap.

R469 108803..805: R186 positive-gap spaced-seed proposals for
both products before matching. Score every Cartesian product with
BLOSUM62 64 and 192, preserving distinct database sizes, checking
R190, R185 and original overlaps. Pool only to batch identical scores;
never require Phy evidence in Seq. R470 108806..808/R471 108809:
three R186 controls with identical counts required. Test two bands x
three proposal sources x eight guards. Require two-direction support
against the best outside *group* competitor, coverage at copy or
taxon level, and concordance of strong votes on taxon groups not
represented on either side. No assignment across competing fragments
in one operation. Compare against R135 in addition to R000. As in
R169, advance only nondecreasing P/F on all endpoints and +.002
mean F1 vs R135. Require positive activity in both simulation stages
with non-decreasing mean P/R/F within each of the 7 conditions in
each stage. Inspect adverse individual transfers. Nominate greatest
real mean gain per mode among passing novel variants, then higher
minimum condition dP, then lexicographic. Further tests of a fixed
policy only, never retune at confirmation.

### 18:25 UTC. R470 lock before larger transfer

R470/471 51 per mode, including three pre-existing controls.
The report needs frozen01 (with recovery_evidence); no scorer run
under e5c. 16/48 novel Seq pass +.002 and all stage/condition
guards. Phy 13/48 protect real P and F, seven exceed +.002, none
survives simulation. Lock Seq 192:winner_0.75_any:congruent
(+.005912853 mean, minimum condition mean dP .000114144,
dR .001349948, dF .000677011). The same rule at 64 ties on
aggregate, a prospective lexical tie break, not evidence that
widening helped. R473 compare their actual outcomes/partitions
in development only; still test the single selected rule.
R472 project unchanged Seq choice onto 40 exposed variable-length
cases from R265 and R316, 24/40 taxa, 10 matched histories at
two rates each. Require control identity, no condition-average
P/R/F loss and >=2 active histories per size to justify conditional
R474 YGOB; inactivity inconclusive. No alternative selection.
Use per-seed intervals, count introduced pairs and errors directly.
If active but insufficiently challenged, additional unexposed
simulations required before any promotion. R472-474 <=1 GiB.

### 18:34 UTC. R472-5 rejection and R476 design

R472 108810..813 + widen_readback.review in frozen01: 40/40 paired
turnover inputs received a baseline readback. 24 taxa dP+.002138
and +.014977, R+.00907 and +.06336 for lower/higher rate.
40 taxa +1,126/878 TP/FP dP -.000114483, paired 95% interval
[-.000603795, .000298500], dR +.001145878. Faster-evolving +29,196/1,023
dP+.01288937, dR+.03079822. Overall mean masks the failure on
40 lower rate (4/10 active). Reject, no R474. R475 108817
2,742/2,745 erroneous pairs within ancestral families, not different
loci. All 878 lower-rate FP in just two of twelve joins (416 and
462). A 24-taxon higher-rate history also loses precision; four
impure joins yield all 381 FP there. No reselection on these cases.

R473 108814..816 both projections exactly reproduced R470; equal
real endpoint TP/FP identities at 64 and 192 are *not* equal outputs.
Sets of added cross-species pairs differ by 480 OB, 13,075 Three
and 41,199 QfO. Reference sensitivity limits causal claims about
wider bands. Neither detection gains nor nominally high precision
justify deployment. 541 local research tests. Replay:

    python band_probe.py DATASET R468-DATASET
    python widen_fragments.py DATASET R469-DATASET
    python widen_screen.py DATASET R470-DATASET
    python widen_stress.py R471-dev
    python widen_report.py
    python widen_transfer.py R472-pI I   # 0..3
    python widen_readback.py
    python widen_identity.py DATASET R473-DATASET
    python widen_errors.py R475-audit

R476 prospective: F1-equivalent partitions can have incompatible
assignments. Freeze existing root HOGs and calls. Within these,
test whether vacancy-based optimal reciprocal HMM slots with
unopposed outgroup contrast (A from R325) and native-only paths
(N) complement weak split unanimity with matched-site and young
copy controls (B from R442). B unsupported is a rejected *control*.
No prior T or H. For B require independent positive reciprocal
outgroup tracks with zero alternative OR unique mutual leaders OR
both; compare guards requiring two vacant partner slots vs allowing
already populated slots. In combinations veto B when either slot
was assigned to another copy by A or N. No implied cross-products.
Compare AN, paired subsets and isolated channels, check R325 and
R441i controls. Purely internal evidence, no changes possible on
co-membership endpoints. R169 unchanged (+.002 absolute, all P/F1
protected). Only independently passing additions in a combination,
all nonempty subsystems must independently protect P/R/F1 vs R135.
R477 exposed 105 histories, working only on all 98 successful pairs;
require active recovery in both stages, all condition-average P/R/F
changes nonnegative. Do not reselect on transfer. Estimate <1 GiB.

### 18:40 UTC. Internal guards and a different path geometry

R476 108818: 29/29 point-preserving, five new AN+guard variants
clear .002, plus unguarded failure control ANB. Standalone R477
108819 import collision: speed helpers preceded recall marker_topology.
Load contrast_standard first (tested). R477b 108820 unchanged
R449 baseline on 98 valid cases (seven pre-existing guide abstentions).
A 34 TP and 14 FP, with 12 FP in 20% missing cases. B 63/8 as
expected. N inactive. Zero combinations pass. Do not proceed on
the basis of positive pooled results. Reproduce via:

    python internal_consensus.py qfo R476-qfo
    python -c 'import followup; followup.report("R476",["qfo"])'
    python internal_standard.py R477b-dev
    python internal_readback.py

R478 hypothesis. At the species LCA U of A and B, if C is
strictly inside A's daughter and an inferred *native* ortholog
of both A and B, C and A can represent one lineage at U. Different
from R269's three existing edges crossing the *same* cut and
R235 HMM leadership. This is not unconditional transitivity:
a duplication, discordant gene tree, wrong guide or reconciliation
can break it. Exclude outgroups and unresolved child relations.
Count distinct nested ancestor depths on either side. Test
unanimity against every eligible within-side ortholog, current
assignment to alternative copies on a missing edge, independent
support, spare partner slots, and corroborating HMM preferences.
Measure raw and best-case reach first, using R135. Never change
membership; primary masked gains conditional on that. If perfect
filtering cannot reach .002 assess only complementarity. Same
R169 and R477 guards. Scratch budget 1 GiB of 489 GiB free.

### 18:43 UTC. R478 opportunities / R479..480 protocol

R478 original 108821 uses the full 155 x 155 LCA matrix with
index range 0..154. A compact leaf-only test fixture can have
larger internal IDs than its side length. Size the depth ledger
by maximum ID and reject malformed shapes and ranges; R478b
108822 reruns the full QfO with these checks. Require exact array
identity. Verify 60 independent randomized five-leaf graphs.
573,829 extra calls with any witness, 43/2, 15/46, 562/54 TP/FP
for VGNC, SwissTrees, TreeFam-A. Multiple distinct splits yield
0/0,15/0,319/2 respectively. This is conditional pair recovery.
R479: from broad to selective, compare two distinct supporting
splits vs one from each side vs two with no strong competing HMM
leader. Single-split supplements: no occupied competing assignment
for any missing witness edge, abstain on strong HMM rivals,
optional strict direct HMM lead(s), empty target slots, majority or
unanimous support. Include no-HMM controls for comparison. No change
to memberships, tie resolution, sources or previous native calls.
R480 same code on the 105 exposed cases, record all attempts and
verify R449 IDs. As for R477, require nonnegative mean dP/R/F per
stage and condition, evidence of activity for both stages. Compare
supplement alone as well as combined so the core cannot mask losses.
For any pass of R169/R477 and protected components, choose highest
real gain (tie lower number of calls then lexical). Require stronger
tests before any use; no selection using transfer data.

### R479..480 18:48 UTC; R481 protocol

R478b equals R478 on every array. R479 108823: 74/83 pass the
real point gates, 0 substantive. Even repeated+native, +.001932,
would create 342317 extra calls for 34/0 VGNC, 15/0 SwissTrees
and 388/12 TreeFam-A TP/FP. The standalone single-split native rule
fails precision. R480 108824: not one addition in any development
case. At most one addition in the validation cases. Thus this cannot
be defended by the absence of observed simulation losses.
All combinations evaluated; no new transfer or substitution.
Frozen source for readback:

    python nested_witness.py R478b-qfo
    python nested_policy.py R479-qfo
    python -c 'import followup; followup.report("R479",["qfo"])'
    python nested_standard.py R480-dev
    python internal_readback.py

R481 hypothesis. HMM agreement and strict calibrated speciation might
be useful only when the same resolution is stable under changes to
likelihood estimation and alignment. Variation in the other calls
of the *same event* may flag misleading paralog matches that per-pair
consensus cannot. Use R424 active FastTree events, R389 IQ-TREE and
R415 trimming calls after verifying controls and parent order.
Compare all, either replication, both, or each alone with complete
event replication as well as pair replication. Include homolog
support by reciprocal or direct HMM hits, unambiguous in-family
competition, strict event and local rate concordance. Stability
must be computed on all products of the original event before
excluding R135 calls. Estimate P, R, F1 and upper limits without
assuming these cross-group calls can be made without membership
changes. Advance only if QfO point gates and conditional extra F1
are substantial (sum >=.010) or an event-stable component is at
least as precise and recovers substantially more than a previous
method. Computation is a veto for using both alternate methods on
all parents (IQ-TREE alone >77k CPU seconds); any actual alternative
must demonstrate that a cost-aware implementation can work.
Never score this diagnostic as a production method. No tuning on
the additional synthesis, no assumed zero effect on group endpoints.

### 18:52 UTC. R481 primary stopping information

QfO only, 108825. Verified all R389 and R415 masks by ordered gene
indices, canonical family-ID translation, baseline roots, paired calls
and confidence states. 346 trees (36 bypasses excluded from the active
analysis). Under unfiltered full event agreement, VGNC adds 372/56
TP/FP, TreeFam-A 1985/241 vs 2852/299 for pair agreement. No SwissTrees
additions. Of 162 conditional policies 13 avoid point precision loss;
the best (+.00110984 conditional sum of F1 gains / 5) needs IQ-TREE
and still recovers just 45/0 VGNC, 226/9 TF-A. Keeping whole events
instead of pairs reduces this to 45/0, 211/8. Below R426's protected
effect and more expensive. This does not justify further transfer.
Cross-group additions in this diagnostic do NOT model membership.
550 campaign tests pass (4 warnings). Manuscript preflight read-only:
existing Google Doc, one tab, 11 images, five tables, nine comment
threads (two resolved). No publication edits before timing audit.

    python stable_events.py R481-qfo
    python other_reports.py R481 scores --datasets qfo
### R482 and R483. Retrospective scope, 18:55 UTC

Extend R244 without changing its inputs. Include the pending R231,
R245..R481 complete _screen.tsv panels, excluding superseded R195,
simulation-only R312/R378. R263/313/314 have only sequence results;
use the sole mode for a table without mode, never assume Phy.
Keep nine native-only fixed-membership projections separate. Do not
inflate the global trial count by treating bounds, projected changes
to untested partitions, explicit-vs-implied sequence calls,
holdouts, failed controls, incomplete screens or replay checks as
independent screens. Count distinct P/R vectors as well as repeated
controls and sweeps. Inspect source hashes and ledger coverage;
summarize missing non-screen score tables separately.
R483: derive the observed (non-generalizing) maxima under R000,
R169 point constraints, simultaneous preservation of recall, and
unprotected. Rank each decision against R135 for the other mode and
eight fixed comparator configurations; count full/primary targets
and empirical Pareto membership. Also report unattainable combined
ceilings from INCOMPATIBLE best individual endpoint scores ONLY
as bounds, never a method or an estimate of test-set performance.
Primary/secondary distinction unchanged; no gate relaxation.
### 19:03 UTC. R465/466 and R482/483 readback. R484-487 registration

R465 all 48 fresh CLI runs passed. R466 108826: 12/12 paired
histories with 24 and 44 taxa (six each, two rates). The A+L overlay
was active in two ancient histories per size but failed the point
guards at both. Mean native P/R/F1 changes R138 vs e5c in accelerated
cases (percentage points) -0.407/+4.743/+2.468 at 24 and
-0.710/+9.921/+5.378 at 44. All-condition recovery F1 gate passed;
that alone is NOT preservation of precision. Point precision decreased
in 3/6 and 4/6 accelerated cases. Six-history intervals for all-locus
precision span zero. At ancient loci alone, dP -.009283 [-.018254,
-.001602] for 24, -.012910 [-.030188,.002085] for 44. Relative to
control 81973 newly recovered native TP but 7630 added FP total; 7617
were between different ancestral copies. Removed calls include 152
and 920 true pairs at accelerated 24 and 44 respectively. Keep R138
opt-in, no broader release. R484 attribute every native change via
the recovery manifest vs within-family changes. Record case, event
channel, copy ancestry and duplications, stem length, and source
purity. Do not select rules on these 24 histories.

    python founder_controls.py R465-x${n}p${i} $n $i
    python other_reports.py R465 attempts scores controls --datasets x24p0 x44p0 ... x24p5 x44p5
    python founder_review.py R466-challenge
    python other_reports.py R466 attempts strata origins intervals gates --datasets challenge

R482 verifies 117 comparable screens, 10151 arms incl repeated
settings and controls. All R244 sources intact. 7099 full Phy (5592
distinct P/R tuples), 1751 full Seq (1505), 1301 Phy projections
(fixed-membership native changes only). R483 includes the complete
inter-screen envelope: even ignoring P and development exposure,
max observed Phy mean F1 .839224 and best mean rank 4.4. Even the
unattainable endpoint-wise envelope .846412 falls short of .85.
Of these Phy screens, 737 meet P/F1 point guards vs all three panels,
130 meet incremental effect, before generalization. Best .829188
R338 fails R355. R263 .765509 highest similarly protected Seq
fails transfer. Not a cap for other models. R483 table-only readback
first had a hash mismatch solely in the two final rows of outside
(simulation labels in set iteration order); explicitly sorted, then
full byte-for-byte identical reproduction of all R482 and R483 files.
R482 counters include settings from earlier versions. Historical
scorer direction checked, later R169 effect filter is a descriptive
overlay on earlier screens. Not a list of independent experiments.

    python tradeoffs.py R482 481
    python observed_limits.py

R485-487 independent, no trial selection. Can a change in order of
sequence segments and real subsampling of species expose different
failure modes of the fixed release? Generate eight new histories,
seeds 73264901..08, 24 taxa per history with a nested random 12
including representation from both root daughters, independently
of genes. Use the existing simulation engine R370 at a fixed scale
of .75; 24 single-copy controls, 24 post-speciation bursts and 24
older duplications with differential loss. For each non-control locus
randomly choose a 3..10-tip internal clade, permute three contiguous
blocks ABC -> CAB (circular order change) in every copy from that
clade. An artificial perturbation of alignability, NOT inference of
real domain architectures or functional fusions. Control and perturbed
sequence have identical composition and length per tip, same genealogy
and same truth. Preserve input order within each taxon. Use all four
contexts (24/12 by original/permuted) with fresh e5c44d89 and R138
in both Seq and Phy; no overlay. Independently reconstruct relationships
from serialized events, quantify all attempts including any abstentions.
Report the exposed 12 within 24 separately from the actual 12-taxon run
on exactly the same endpoints (restrict pairs, do not infer new labels).
Measure P/R/F1, TP/FP additions and losses, coverage, causal contrasts
of the fixed interventions with paired resampling over histories. Compare
ortholog calls with cross-species truth, not membership. Same R000
non-regression flags. No retuning. At most 4 simultaneous 4p jobs.
Budget <20 GiB of 486 GiB free, preserve all. R169 reserved seeds untouched.
### 19:14 UTC. R484 verified. R485-487 in execution. R488-490 design

R484 108827 matches every addition and removal in R466. Classify
by treatment manifest and prior family. Additional TP/FP are
77576/7584 from HMM complementary families, 4346/42 from isolated
copies, 51/4 within-source. All 1072/26 removed TP/FP within-source.
Of 7584 complement FP, 6784 at short .03 and 800 at .30 ancestral
stems. Of 7617 wrong-ancestry errors, 6976 from previously unmixed
sources. Purity of the parts does not guarantee purity of the whole.
No selection or parameter changes on this challenge.
R485 108830-7, all validations match; 4500/23112 sequences shifted
in 24-taxon treatments and 2341/11624 in the subsets. R486
108839..846 queued at 19:09 UTC with at most four four-core jobs,
R487 independent raw parsers and shared-pair denominators. 560
tests passed, including the fixed R484 and R485-7 design checks.

    python founder_trace.py R484-challenge
    python other_reports.py R484 attribution artifacts --datasets challenge
    python order_panel.py R485-x24p$i 24 $i
    python other_reports.py R485 studies events --datasets x24p0 ... x24p7
    python order_controls.py R486-x24p$i 24 $i

R488 (postvalidation research only). The R338 etc contact-veto
experiments compared multiple genes in the same taxon or in a
third taxon. Instead, ask what is identifiable using only **four
different species of the two source groups themselves**. Given
disjoint A,B sample one deterministic median-length gene per
species to avoid counting copies as independent. Use only within-A
and within-B pairs already called orthologs. If the unrooted
species quartet splits AA|BB, the source split is uninformative:
it could be due to speciation or pre-root duplication with loss.
For informative crossed quartets, ask whether geometric mean
two-direction HMM scores support the intended species bipartition,
the grouping by original source, or neither. Compare products for
the three perfect matchings: any multiplicative query and target
scales cancel. This is an affinity contrast, not a model-derived
likelihood or biological clock. Keep tied or nonpositive scores
unresolved. Count at zero and 15% separation. Record dissent at
each source-pair level, as well as representation and no evidence.
Apply to both newly proposed R186 matched pairs and the current
R135 complementary joins (every pair of roots within completed
merges, no arbitrary partition). Native calls and actual guides.
Count unresolved splits; do not force a species dichotomy. No
reference annotations in candidate generation. Validate all shared
R190 scores. Cost control: fewer than 10M unordered comparisons
per input, avoid duplicated tree work, forecast <2 GiB on 486 GiB.
R489: oppose HMM evidence for the source split vs require affirmative
support of the species split; test conservative abstention and
combine only disjoint interventions. Restore original groups on
veto, do not silently keep their induced relationships. R490
exposed 105 histories, R169 and R477 gates before escalation. If
there is no measurable support or useful headroom, report the
diagnostic bound instead. Do not use the R464 or R485 outcomes
to rank rules. R138 remains frozen.

### R490 contract, 19:21 UTC, after R489 and before simulation scores

R489 gives 7 real point and effect passes; one unaltered dual-0.75
parent plus six veto variants with identical five reported F1s.
Evaluate all 58 on paired exposed R034/R102, require correct native
R187c controls and complete pairing on all 98 successes of 105.
R169 plus R477: require R135, historic and e5c P/F protection and
mean F gain >=.002, actual new links and at least one changed call vs
that policy's unguarded parent on **each** of dev and validation, and
nonnegative mean dP/dR/dF vs R135 in each stage by condition. Do
not repromote a known failure by changing its name. Prefer larger
mean then better minimum condition dP then lexical ID. Count net
and gross effects (a veto may withdraw true and false calls).
No new validation data used to choose policy. Estimated <16 MiB,
482 GiB available. New scientific findings here are post-freeze;
no selection on R158, R466 or R486.

### 19:28 UTC. R488-490b decision and R491 diagnostic

R488 rescored 10283 OB, 35280 Three, 1034405 QfO undirected
pairs in both directions. All 2252,19626,236318 overlapping
directional scores and E values equal R190. Only 73/1686,
209/4341,3677/23200 retained complementary source pairs
informative respectively. For R186 dual-0.75: 6/350,
32/621,446/2198. R489: 20/58 real point passes. 7 with
dF mean >=.002, all dual-0.75. Unguarded dMean +.004360;
6 veto variants .004335 each. No further real gain.
R490 108857 assertion failure after 15.02 s (15.23+2.76 CPU,
359428 KiB); log sha256
900afc41d4d670ffc9a3a4ac860c536f0f79baa09a8767e73567f14f4d00dc41.
An unconditional within-group pair assertion is invalid (R176);
dev turnover 20261105 includes 16/2916 native cross-group
pairs before and after midpoint and before new proposals.
R490b instead enforces exact cross-group set equality with
R135 in each case and accounts for all TP/FP changes. No filter.
R490b: 98/105 eligible, 344 pre-existing cross-group calls, exact
controls R187c. Only 9/619 disjoint proposed pairs vote for dual.
Two opposed-majority vetoes do not change the parent at all.
Four others change 6..58 development calls. Zero validation edits
by all six. 5299 TP 51 FP for parent; strong_any drops 30 TP and
6 FP, all_any drops 52 TP and 6 FP. Even the best minimum
condition dP is negative among these. None passes R490.
569 tests passed. R490b readback uses frozen01 for imports.

    python guide_quartet.py D R488-D
    python other_reports.py R488 support --datasets ob three qfo
    python guide_screen.py D R489-D
    python followup.py R489
    python guide_standard.py R490b-dev
    python quartet_review.py

R491 (retrospective attribution, no intervention selection):
partition R484 added hmm_complement TP and FP by quartet
identifiability on inferred vs true species guide, abstention
vs conflicts using exactly R488. Distinguish not enough taxa,
no within-source native pairs, concordant topological partition,
unresolved signal, conflict. No changes on transfers. Use known
histories only for assessment; verify exact per-case native
accounting against R484. Budget <100 MiB at 482 GiB free.

### R491 verified, 19:31 UTC. R492 and R493 plan

R491 108861. The full 24 founder cases reproduce R484 all
complementary joins (77576 TP, 7584 FP; other channels excluded).
For the 298 source pairs there are no changes in R488 category if
the true simulated guide replaces the inferred one. 199 same-split
pairs (66841 TP,7052 FP), 71 undersampled (1036/186), eight with no
within-pair evidence (1407/0), 13 guide-supported (6210/68) and
seven source-supported (2082/278). This is limited identifiability
under this statistic, not proof that sequence distances, independent
outgroups or genomic position cannot distinguish histories.

    python quartet_diagnostic.py R491-challenge
    python other_reports.py R491 sources categories --datasets challenge

R492 publication audit, outcomes fixed. Independently read partitions
and native files from both original e5c and R138 CLI for every real
panel input. Validate all scientific scores and count gross churn,
coverage, native cross-groups, fractions and group mixing under known
reference labels. Do not equate tree families to orthogroups. VGNC
negatives only with both symbols represented in both species, no FPR
for OB, BUSCO only among labelled markers. FNR and FPR raw have
different denominators from official weighted and adjusted rates.
<10 MiB new files, ~480 GiB free. R493 descriptive endpoint
contrasts and reproducibility checks for control vs recovery.

### 19:37 UTC. Endpoint audit complete

R492 108862..4: 20/20 CLI scorecards including all denominators
and contrasts match R002/R135. R493: 150 cells, 240 weight variants
and 30 summary rows (10 configurations x 3 panels) reproduced.
OB Phy 53 ->49 of 70 RefOGs split; one mixed-label OG both arms
(not the same as OB FP). Three Phy 118 ->75 of 255 BUSCO groups
split; Seq 142 ->95. No mixed BUSCO groups. The BUSCO near-zero
FPR is *solely* within markers, not all proteins. VGNC 2391 ->750
split labels Phy; 2861 ->2868 mixed-label roots. Roots do not
define all pair calls! VGNC FP remains 13 on 279210245 eligible
label- and taxon-constrained negatives; extra TP 2449, lost TP
7. TreeFam-A FP 835 ->898 (added 91, removed 28) in spite of
higher P; 1696/82 TP added/lost. All 6 real Phy outputs have
zero cross-group pairs. Pooled tree rows are not a partition of
orthogroups: fragmentation and mixing of their labels in the
audit refer only to identifiers present in the source and should
not be interpreted as a count of erroneous orthogroup splits.
Reported R493 P/R/F follow the official scorers. Marginal P uses
R135 conventions (weighted for OB and raw scoreable additions
elsewhere); paired intervals use original R135 family resamples
only where defined. All other descriptive costs remain as R222,
BASE_RESOURCES, not sequential ratio tests. 576 tests passed.

    python endpoint_audit.py D R492-D
    python other_reports.py R492 audit --datasets ob three qfo
    python endpoint_tables.py

### 19:38 UTC. R494-496 preregistration: a held-out HMM rate background

R424 informed *within-tree* event geometry. R177 compared
aligned amino acid identity in arbitrarily large provisional
trees. Neither estimates a relative age for the inter-root
HMM links where the R488 topological contrast abstains.
Use R186 three matching panels and retained R135 in Phy.
Apart from the link data, only same-input scores from outside
the entire candidate screen are used for background. For each
species pair use up to 96 randomly sampled (fixed seed 61125)
native calls from wholly single-copy groups of >=3 taxa, at
least .75 length ratio, not incident on retained complementary
or island joins or any proposed joins of any policy. Exclude
target populations even when estimating the baseline for an
individual rule. Require eight anchors per species pair. Take
one representative per species per source as R488. Rescore
all cross-source directed pairs, and within-source reps where
the corresponding native call is present. Include self scores.
Compare log score deficits -ln sqrt(Sij Sji / Sii Sjj) clipped
at zero. Missing nonpositive scores abstain; add .02 to the loss
and species-pair median before taking a ratio to stabilize near
identity. This statistic is NOT an estimate of substitution
counts or an evolutionary clock likelihood.

Per-source-pair contrast: median normalized deficit across the
split vs the larger available within-source median (assume the
faster rate) or geometric mean of available within-source rates
with one global prior observation of 1 (requires local support).
Require at least half of the possible crossing comparisons
observed. If no anchor or internal evidence then abstain.
Pre-set excess thresholds 1.25,1.5,2; examine veto, affirmative
support for new links, and veto at both stages as R489. Test
exposed R034/R102 and all five via R490 gates without changing
any constants or relying on a differential trigger in any
confirmation series. The combined intervention must also protect
on the new-links-only and old-links-only ablations. No claims
for interventions that do not transfer, no tuning on R465/486.
These are new post-freeze diagnostics, not a new configuration
to publish. Limit 10M unordered pairs per input, <1 GiB new
files of 480 GiB free. Prioritize explicit abstention accounting.

### 19:43 UTC. R486-487 readback; R497 prospective localization

R486 jobs 108839..846 eight panels complete. R487 108865
re-read all 128 CLI arms (fresh runs, no failures); shared12 means
inferred with 24 then scored on the restricted 12. The 8 independent
seeds are the units, not 128 independent samples. Full24 Phy dP in
percentage points plain -1.416, moved -1.165 (8/8 declines each),
dR +3.472, +2.462, dF +1.393,+1.431. Seq dP -.143,+.050, dR
+2.361,+1.789, dF +.910,+.919. Coverage can increase despite
false calls. Recovery opt-in retained. Input order *within proteins*:
moved vs plain Phy dR -20.823/-21.833 pp, control/recovery.
Inference on 24 vs 12 tips at matched 12 with recovery improves
Phy recall by 11.414/13.079 pp plain/moved (both use the same
genes for scoring). Deliberately strong artificial stressor,
not a prevalence estimate for natural domain rearrangements.

    python other_reports.py R486 attempts --datasets x24p0 ... x24p7
    python order_review.py R487-order
    python other_reports.py R487 attempts scores contrasts intervals --datasets order

R494 in 108866..868 reproduced 15028/37020/387032 directed
R190 overlaps. Anchors support 66/41/1552 species pairs in
OB/Three/QfO. Dual-0.75: rates available on 347/350,
441/621,1948/2198 proposals. R495 108870..872, R496 108869.
No R465, R485 or independent confirmation cases in R494..496.

R497: Trace R486 losses before designing a new experiment. Same
TP universe by taxon count, matched across plain/moved. Compare
one-vs-both/no ends affected; test pure species controls and
collateral changes. Rescore all directed reference pairs using
the CPU HMM, no prefilter, full native calibration, verify all
admitted directions at production precision. Measure whether
the same direct evidence, graph, membership, candidate scope
or event calls are lost; include reference negatives for the
final products. Use operational, not causal, labels. The original
R487 remains a locked confirmation of R138. Since order sensitivity
motivates a new direction, the R485 panel is now development-exposed
for all subsequent changes. Any new intervention needs independent
seeds and a different order design before consideration (reserve
73265101..08, 73265201..08; do not compute or use for fitting).
Estimate <500 MiB on ~480 GiB free. Do not target simulator-specific
rotations. No retuning of the frozen R138.

### R495..497b readback, 19:49 UTC

R495: 20/64 pass real P/F, 11 with dMean >= .002. None of
64 transfer. The strongest point-passing arm is still the
unmodified R186 dual-0.75 parent. Of 98 paired exposed cases,
two lack anchor evidence for any species pair. No combined
veto nominated, no port. R497 108873 fresh-process ImportError
on startup (legacy marker_topology, 3.39 s, 3.37 CPU,
181052 KiB). Log sha256
f4328951d05ef6e3b4f70bd44e4121685bb00a06866494ef9972d82689070aa5.
Load order_review first, no changes to scientific inputs.
R497b 108874..881 all 1,061,114 common directions reproduce
HMM scores. Matched 24 species, exactly one moved end: retained
104,563 positives (denominator); unfiltered HMM both directions
tested, either significant 104462 ->11975; actual admission
67303 ->5509, edges 60678 ->4422, candidate membership
78837 ->9057. Final Phy with recovery 83150 ->9430 native TP.
Of 73778 lost in that stratum, 73713 have no significant
direction under the production band even without prefilter,
38 below prefilter coverage and outside the merged candidates.
No target-specific conclusion from this artificial stressor.
583 tests passed.

    python rate_pairs.py D R494-D
    python other_reports.py R494 support --datasets ob three qfo
    python rate_screen.py D R495-D
    python followup.py R495
    python rate_exposed.py R496-dev
    python rate_exposed.py review
    python order_trace.py R497b-x24pI I
    python other_reports.py R497b sources stages losses errors --datasets x24p0 ... x24p7

R498 distinguish proportional band from alignment-order effects
on exposed R485, 24 taxa x8 seeds and both treatments. Measure
direct Viterbi both directions with BLOSUM62 width 64,192,
unrestricted. Include every same-locus between-species paralog
as a difficult negative. Quantify false support and score
suppression, compare also 3-way multiple probe correction; this
is an opportunity analysis, not a biological prediction. Verify
every 64 hit and reference count against R497b. Store those
scores for reuse outside candidate nomination; no reference
labels at inference. R499: only if the opportunity is real,
test a reference-blind, bounded HMM off-diagonal search and a
separate genuinely order-specific test for cyclic similarity.
No fixed rotation fraction in inference, no simulator detection.
Storage R498 <300 MiB of 478 GiB; preserve original replicates.

### 19:52 UTC. R498 and R499 prospective pipeline test

R498 108882..889. Affected-end exposure exactly one per pair,
both treatments scored identically at width 64 in R497b.
Plain condition either direction significant D64/D192/full:
104462/104462/104462 of 104563 known positives; 25477/25477/25477
of 26059 same-locus cross-species negatives. Moved:
11975/103887/103904 and 784/24614/24677. Thus most *direct*
lost evidence reflects the standard proportional band, but the
wider band restores support for many paralogs too. Not pair calls.
Only 17 more detected true pairs and 63 more paralogs beyond
192. R498 stores diagnostic raw scores locally, never a query list
for candidate selection.

    python order_width.py R498-x24pI I
    python other_reports.py R498 probe --datasets x24p0 ... x24p7

R499 unconditionally widen initial production HMM (only) from 64
to 192, identical candidate order and calibration. No change to
downstream inference. Fresh research wrapper on R138; check
each invocation, Seq/Phy search equality, independent outputs.
Test both contexts full24 x8 x two modes. Compare to paired
R486 R138 using matched products; include coverage and marginal
precision, all original losses, costs (four-core diagnostics
only, not matched timing). Gates: P/R/F1 nondecreasing separately
on both treatments, +.02 recall in moved, no additional failures;
all actual benchmark promotion requires R000/R169, independent
validation and overhead <=10%. Do not conflate with the initial
band-independent R468 post-cluster screens. Storage ~0.5 GiB.
R500 test conditional routing if overspending or imprecise.

### 19:54 UTC. R500..R503 lock before downstream trial readback

R498 only nominates *mechanisms*, not test examples. R500:
detect displaced evidence among the actual primary prefilter
candidates. Keep every admitted hit unchanged, retry only a
previously insignificant candidate. Use comparable lengths
(min/max >=.75), exact unambiguous unreplicated within-sequence
4-mers. Require at least four seeds with a consistent proportional
phase outside +/-64 aa (allow +/-12 aa centered residual).
Search at most one additional alignment per affected candidate.
R501 "offset": retry the original sequence with enough room
for the displaced diagonal, width 192 inclusive; double the
retried E value to account for two probes. R502 "cyclic":
require the two arms, two seeds on each side, and align after
rotating the target by the inferred displacement (one trial),
width 64. Multiply the retried E value by target length plus
one (all possible shifts plus control). These are conservative
heuristics, NOT calibrated expectations for cyclic alignments.
Do not retune thresholds, assign species-specific constants,
read truth or inject sequence boundaries. Identical raw input,
original families not edited, only primary search changes.
Require no alterations of existing significant scores and
determinism. Restrict to prefilter-supported candidates; no
claim of complete rotation invariance or biological prevalence.
R503: compare P/R/F per exposure and mode vs original R138
and always-wide. Gates as R499; report changes in cost, coverage
and all tp/fp movements. For promising results validate on
independent conditions, no optimization on remaining heldouts.
Target <1.5 GiB new total with 478 GiB available. Preserve
all on-disk results and job IDs. Same verification as R499.

### 19:59 UTC R500 implementation and R504 direct-opportunity audit

R500 tests cover boundary at 64, noncanonical residues, repeats,
both signs, phase offsets 78/184/450, opposite direction, mixed
retained/adapted scores. Corrected a test: rolling by 64 creates
a second arm displaced by -236 in a 300 residue protein, eligible
for the offset-only test. Nonwrapped test uses a padded shift.
Six passed. R499 108890..897, R501 108898+108900..906,
R502 108899+108907..913. All fresh 4 physical core jobs.
R504: compare R003 actual candidate reachability (positive
rank <=100, whole target corpus) vs widths, one retry and
cyclic for all known pairs. Match R468 direct 64/192 raw values.
Include only actual prefilter nominations for primary contrast;
also report counterfactual no prefilter. Stratify by precomputed
R135 residual strata, separately preserve positives not lost
and explicit negative support. Not a production nomination
procedure and not a change in F1; indirect paths can change.
R505 cost validation: representative sample independent of
annotations before considering larger-scale deployment.

### 20:04 UTC. R179 AB, R504 readback and R505 lock

R179 24/24 complete commands, four 12-taxon identities with
eight-core runs. Two blocks too few to conclude; 12-taxon CPU
ratio Phy 1.0244 Seq 1.0492 vs e5c, two-run median wall .909
and 1.093 respectively. Wait for C; wall excess under load
individually >10% in A 4p Seq and Phy, B 12p Seq. No resubmission.

R504 108914..916 complete: out of (OB 16842, VGNC 1815, Swiss
984, TreeFam 21594, Three 991) eligible **missed** references,
respectively (235,2,22,132,12) gain *first* direct significance
under the wider band with real candidate ranks. Only (22,1,0,36,5)
for offset and (5,0,0,1,1) for cyclic. Sum across endpoints
counts references, not unique relationships. Bypassing the
prefilter raises wide to (2174,33,44,853,102), underscoring
why the direct opportunity on stress histories need not transfer.
Not orthology gains and not a bound on indirect graph changes.

R505: independent of labels select 12 ordered distinct species pairs
by cyclic neighbors of one fixed permutation per dataset RNG 61125,
512 random queries without replacement per species (all if smaller),
full target. One physical core. Include prefilter + index; use
balanced order of the four algorithms after untimed activation
tests for all paths. Compare original hit *and score* readback
with frozen checkpoint, every candidate identity across arms,
original significance retained and old scores in selective retries.
CPU and wall are diagnostic paired kernel measurements, not
production timing or accuracy. Keep per-direction query ids,
scores and matches compressed. <150 MiB vs 477 GiB free.

### 20:11 UTC. R499, R505 receipts and R506..R511 prospective empirical test

R499 32/32. No membership or pair changes on plain. On moved24
dP -.003382 Phy (seven losses), dR +.215410, dF +.134162; Seq
+.052947/+.191753/+.112291 (one precision loss). R505 108917..9
18,432 queries, 1,784,589 candidates, 50,107 hits/scores EXACT in
original. Wide/offset/cyclic +10888/+725/+41 hits and SUM CPU ratios
1.378/1.178/1.164 for primary search only. Wide changes 18,660
prior scores, zero changed by selective. Neither extra hits nor
runtime effects can be substituted for full-pipeline claims.

R506..R511. External transfer after whole-genome duplication.
A new question, not another search over filters: do the gains on
fragmented families survive naturally duplicated genomes when the
reference can distinguish loss of opposite copies by gene order?
Do not optimize against this evaluation. R138 fixed in advance,
regardless of the other research-only trials. No data or metadata
from these trials may influence a method, threshold or release.

POInTbrowse (https://doi.org/10.1186/s12859-023-05298-w,
https://wgd.statgen.ncsu.edu/help.html and Downloads/README.txt).
Use the 2020 **paired** CDS and bestorthos archives from Downloads/
AtAlpha/ (six species) and TGD/ (eight). Both have a single genome
doubling before the sampled divergence and a distributed best track
assignment with confidence. Not yeast (avoid recycling YGOB).
These are *external synteny predictions*, not experimental truth.
Some taxa may also occur on earlier panels. Not complete proteomes.
No addition to primary aggregate, ranking or timing endpoints.

R506 pin raw inputs and parse provider columns, verify full order
and ID coverage. Convert the archived nuclear CDS to proteins with
the standard code, strip terminal stops, translate internal stops
or ambiguous residues as X, count incomplete codons and all repairs.
Reject if unresolved missing/duplicate ID discrepancies prevent
trustworthy mapping; never infer the track from the FASTA order.
Use all mapped proteins even below confidence floor, opaque IDs with
permutation independent of track, no grouping files in CLI paths.
Do not expose names, order, confidence, coordinates or tree to a
method. Archive every transformation and input digest locally.
See release validation policy in R000.

R507/R508 e5c and R138 frozen high sensitivity Seq and Phy
with the original flag sets. R509 OrthoFinder 3.1.5 independent
-og and full phylogenetic (one realized run each, not a stability
claim). 8 physical cores/sample, 32 GiB; fresh, **accuracy-only**.
Never use these timings to claim equivalence or relative speed.
R510 use high-confidence sites (BESTPROB >= .95) as scored subset,
and all sites as prespecified sensitivity; only different-species
pairs *within one pillar*. Same track = positive; opposite track =
putative negative. Cross-pillar predictions unlabelled, report
separately. Compare final co-membership for Seq and native pair
calls for Phy; also show Phy membership. Distinguish reciprocal
loss (both species are single copies, different tracks) and retained
duplicates. Keep copy multiplicities; no restricted alignment
or candidate shortcuts. Report all gross TP/FP gains and losses,
conditional precision, recall and F1, FPR/FNR. No imputation of
failures, undefined cells or missing calls. R511 paired block
resampling (20,000 draws of contiguous 50-site blocks along the
distributed order, same resampled blocks for every method within
a dataset, final partial block retained). Compare R138/e5c primary
and vs OF3 descriptive; do not pool datasets or endpoints. Recheck
from native predictions via independent code. Retain unfavorable
outcomes and disclose scope. No new release or validation-set
selection. 475 GiB available; expect <35 GiB for two small panels.
R506 pre-inference audit 20:13: each BestOrthos ID is unique.
AT-alpha IDs have scaffold suffixes and PAC colon converted to
underscore in FASTA. Verify each within-pillar ID strictly matches
exactly one entry by equality or full FASTA ID plus underscore,
not by position. TGD exact. 55,233 and 53,962 CDS respectively.
152+55 CDS have incomplete final codon. Drop only trailing
incomplete bases, no frame search. Primary keeps all; sensitivity
scoring only additionally excludes pairs with one of these,
noncanonical bases or internal stops. Normal final stop removal
is not a repair. Nonsynonymous ambiguity B/Z/X -> X.
### 20:18 UTC. R506 receipt and R507..509 launch

R506 108920/1 both complete. Cross-check all ID/site sets
against **unphased** gene orders by species as well as the
best-track projections. 109,195 proteins, 5,835 of 7,243 plant
and 2,210 of 5,589 teleost pillars >=.95. Repairs 205 and 55
records respectively. 1,653 internal stops for plant, zero for
teleost, retain as X; this concentration of stops in a few plant
records warrants the prespecified sensitivity. Opaque sequences
and within-pillar per-gene mapping retained in local results only.

R507 plant-seq 108922, fish-phy 108929, fish-seq 108931,
plant-phy 108928. R508 plant-phy 108924, plant-seq 108927,
fish-seq 108930, fish-phy 108933. R509 fish-phy 108923,
plant-seq 108925, plant-phy 108926, fish-seq 108932.
Two lanes, no inference reuse. Use exec Python rather than
/usr/bin/time wrapper for 507..9 to match the cgroup monitor's
requirement for an initially single worker. 610 tests passed on
frozen01; all raw files retained only under REC. No changes in
the user-facing tool or frozen timing code.

    python order_width.py R498-x24pI I
    python order_experiment.py R499-x24pI I width_trial.py
    python order_experiment.py R501-x24pI I offset_trial.py displaced.py
    python order_experiment.py R502-x24pI I cyclic_trial.py displaced.py
    python geometry_audit.py D R504-D
    python geometry_cost.py D R505-D
    python synteny_source.py
    python synteny_panel.py D R506-D
    python other_reports.py R506 inputs --datasets plant fish
    python synteny_run.py D ARM MODE

I=0..7, for R504..5 D=ob/three/qfo, for R506..9 plant/fish,
ARM original/recovery/of, MODE seq/phy. Use other_reports.py
to concatenate R498 probe, R499/501/502 attempts contrasts,
R504 signals, R505 activity. R503 does not select another rule.
### 20:23 UTC. R501-503, R510-511 preparation, R512-3 retrospective plan

R503 108934 128 end-to-end attempts independently re-read, no
extra refusals. Equal primary candidate counts. On ordinary inputs,
6 extra directed hits for wide vs none for the selective routes,
no changes in membership or native predictions. On reordered inputs,
4,301,118 candidates across histories per mode; 1,002,172 initial
directed hits scoring identically for both selective interventions.
Wide adds 158,000 (changes 34 original scores), offset 138,402,
cyclic 108,254. Offset and cyclic reroute 177,645 and 115,292.
None alters precision or recall on the plain histories. Moved Phy
dP/dR/dF vs R138: wide -.003382/+.21541/+.13416, offset
-.003150/+.21443/+.13370, cyclic -.002609/+.21401/+.13450.
Whole-history paired dP 95% intervals [-.00526,-.00112],
[-.00495,-.00102], [-.00488,+.00008]. Per rule, seven of eight
dP negative. Seq improves on average (.05295/.05401/.04192 dP,
+.19175/.19099/.18228 dR), not uniformly, and R505 incremental
signal is limited under general prefiltering at considerable
search CPU. Moved Phy diagnostic median CPU ratios 1.122/1.111/
1.147. No primary-search change. Retain unused order histories.

New Phy TP/FP: 76117/4802, 75779/4721, 75742/4615. Losses TP/FP
6112/338, 6094/349, 5866/386. All added FP across both modes
match to homologous copies **of one locus**, not unrelated genes.
This can reflect family or downstream event assignment, not just
a change to pairwise sensitivity. Do not generalize from artificial
permutations as an estimate of domain rearrangement prevalence.

    python order_comparison.py R503-order
    python other_reports.py R503 scores contrasts intervals movement --datasets order

R510-511 prepared. All 16 synteny tests passed. Provider truth
reconstruction checks all track labels, masks and site index pairs.
Within-pillar negative with a single surviving copy in each taxon
is reciprocal loss; conditional precision NOT genome-wide precision.
R512-513 repeat R482/483 with two additional registered *complete*
screens, not posterior stress readbacks. R482-era input and output
digests must reproduce before examining updated envelope.
### 20:29 UTC. R512..513 retrospective readback

Replayed the older 117 screens before addition. R483_outside
had one stale R465 status ("running" -> "verified") because
that study finished after the summarized set and before the
ledger commit. This is outside the screened cohort; no change
in hash for its scientific output. Kept that single status
synchronization. All 8 R482/483 tables then recheck byte-for-byte.
R512 119 screens including duplicates, 10273 global arm settings
=7221 full Phy, 1751 full Seq, 1301 fixed-membership projections.
5,679 distinct Phy P/R vectors; 777 settings pass all three sets
of P/F1 comparisons, 148 additionally reach the incremental +.002.
R513 extreme values unchanged, notably R338 .829188 failed new
histories. The intentionally unrealistic cross-setting endpoint
envelope for point-protected settings remains only .833508. Not
a theoretical cap on improved algorithms.

    python tradeoffs.py R512 495
    python observed_limits.py --updated

### R514..517 prospective controlled attribution

R330 is a paired native-call diagnostic, NOT a direct test of
reconciliation. Use the archived OrthoFinder 3.1.5 *upstream*
intermediates for mechanistic diagnosis only. No DIAMOND or OF3
input to the application, runtime claims, strategy selection or
"improved" OrthoHMM2 results. Do NOT add this crossed diagnostic
to the competitor panel. Freeze before scoring. R514 audit all
raw OF3 gene trees, ID files, complete MCL groups, species maps
and inferred rooted species guides on OB, QfO, Three; check each
against the existing provenance. Map by exact member set. Quantify
coverage and omissions without reference access. Do not use
rooted/reconciled gene trees or assigned pairs as prediction inputs.

R515 on unmodified OF3 source groups, raw gene trees and species
tree use the same R138 canonical species-overlap root duplication
and positive-paralogy reconciliation; include the reference
rooting and midpoint-if-membership-invariant, both prespecified.
Keep canonical single-copy and single-species bypass unchanged.
Do not apply HMM-context satellite or post-tree bridges across
unrelated upstream sources: this evaluates the conditional tree
step, not production. Only score complete mappings; document
incomplete and unsupported groups rather than silently drop them.
R516 re-score as group projection and raw pairs on matched endpoints;
quantify how many competitor-only TP observations are 1) within
these trees, 2) retained by OH reconciliation, 3) also within the
HMM candidates. Show cross-root filtering explicitly. A conditional
difference does not isolate search versus family size, alignment,
gene and species tree errors, aftercare, or the scoring convention.
R517 test the sensitivity of the diagnostic to using the production
OrthoHMM species guide instead; compare all group/pair signatures.
New records <6 GiB (469 GiB free). Full memberships not synthetic
edits to either original tool. If co-assignment needs very large
trees profile potential exact speedups separately.
### 20:37 UTC. R514 and prospective cross-controls

108935..937 native OrthoFinder 3.1.5 archive: 12,679 + 21,642 +
26,447 raw gene trees all matched unique exact memberships and
owners; 8,266 + 14,974 + 13,591 required multicopy families,
zero omissions. Largest n=7,873. R515 108938..940 (OF guide)
and R517 108941..943 (HMM guide) in per-dataset order. One CPU
each, 10/10/32 GiB. The same canonicalization takes the minimum
original index per root, once per group. Neither guide receives
membership references. R516 pending both, compare with R330.
### 20:42 UTC. R518..521: exact implementation opportunity

The largest R514 case has 7,873 leaves (31M possible pairs).
Original HMM superfamilies are smaller (maximum 180 OB, 191 Three,
234 QfO, 107 YGOB), but R010/R036 already considered larger families.
Before any changes, profile the frozen code without reading truth
labels. Sample several sizes including the largest native trees;
record which steps dominate. R519 use the real recovery CLI ledgers
and per-tree checkpoints for both the original min-duplication-loss
root and guarded midpoint rule. Include every multicopy family.
Hash ordered root groups, annotated Newick, root, choices, detailed
event records, pairs and confidence, not rounded metrics. Include
checks of exact public paralog API if that computation changes.
No modifications to archived runs or the R138 freeze.

If indicated by profiles, R520 test exact means of reducing memory
and time in the tree pass. No change to inference, group/pair
filters, confidence or API defaults. R521 measure single-worker
component CPU with balanced order, no CLI claims from these tests.
Retain only for exact scientific equality and repeated improvements.
R515/7, R179 and R507..509 ongoing. At 467 GiB free; expected new
reports and tree receipts <1 GiB; all raw trees reused read-only.
### 20:49 UTC. R518/519 partial, R520a and R522

R518 108944..947 QfO active. On the 24 largest OrthoBench trees,
_root_external_gene_tree accounts for 127.9 of 156.5 s under
instrumentation, only 18.9 s in min-duplication-loss rooting.
YGOB tail 43.1 of 57.2 (10.8 in min-duplication-loss). These
profiled times include huge observer cost and are NOT performance
estimates. DendroPy 5.0.8 builds a full pairwise distance matrix
for midpoint, including the taxa with each distance. The actual
scientific outcome uses only the midpoint of a diameter. R519
108948..951 uninstrumented replay. YGOB exact 1,565/1,565.
R520a mid01 test build, parent c2672a68, receipt d06ec0ab;
108953..956, two modes each. Linear-space two-longest-downward
DP, retaining DendroPy on ties incl rounding, non-interior midpoint
or invalid lengths. No adjustment to species topology or family
definition. 108952 52 targeted tests pass. R522 108957/9 collection
failed as the build path omitted the application scripts; R522b
108960/1 adds the source root AFTER mid01 for unit and JIT-disabled
tests. 108958 independent integration run started. No rerun edits
to inference. Prospective R521a: 4 paired AB/BA blocks on one CPU
for uniform size quantiles and 24 largest native families, plus
one external tree per OB/Three/QfO at maximum <=1250 only as a
large-tree stress, no reference labels. No within-job warm cache
re-use of scientific outcomes. Compare ordered calls and trees,
component CPU and RSS, not claims of equivalent CLI runtime.
### 20:55 UTC. R521b, R522b. R523..525 prespecified

R521a 108963..966 stopped before timing: strict JSON rejects
upstream unconstrained margin infinity. R521b 108967..970 carries
only source_genes and target_genes, the exact downstream inputs,
not unused scores. R522 initial integration 108958 picked up
incompatible MCL 02-063 and did not find FAMSA; 16 pass, 4 fail,
4 skip. 108971 reruns with ORTHOHMM_TEST_MCL 14-137, FAMSA 2.5.2
on PATH. 108960 and 108961 pass. R518 24 largest QfO trees cProfile
species_lca 160.92/448.88 s in min-loss root +35.41 s reconciliation.
Revisit exact ancestor computation after midpoint. R516-ob 108962
reproduced R330. Of 9,615 OF3-only TP, 8,828 not in the same
candidate. 9,215 survive OH on OF upstream, 8,428 of those outside
our original candidate. 8,650 new and 2,969 removed FP: lower
weighted P (-.03289). Identical conditional group and pair results
between the guides. This is conditional only; no native inference.

R523..525. A different upstream test motivated by R516-OB and
R330. Production scores are Viterbi / sqrt(length product).
Ask whether the upper envelope differs across species pairs.
Motivated by Emms & Kelly 2015 doi:10.1186/s13059-015-0721-2
for BLAST, not a claim of equivalence to any implementation.
Adapt to surviving HMM Viterbi hits. No OF scores, trees or identifiers.
Pool reciprocal directions by unordered species pair; nonself hits.
Regress log raw Viterbi on log length product in the top 5% by raw
score per equal-count length band (>=200 hits/band, up to 30 bands;
clip fitted slope to [0,1], min two bands, otherwise exponent .5
with scale from upper scores). Replay original best-hit threshold
logic and unchanged first-hit tie policy. R001 original HMM RBNH,
not DIAMOND, is comparator. Validate source and numeric consistency.

Unlike R032 (change CPM) and R218..23 (local diffusion of fragments
only inside original parents), R524 MCL across each whole HMM graph
at a single fixed inflation 1.5. Start OB and Three; cap QfO costs,
document infeasibility or incomplete projections, never claim this
diagnostic as an end-to-end comparison. R525 summarize retained TP,
lost and added TP/FP, residual R135 and R330 within, risk from huge
groups, coverage of missed relationships. Neither raw group closure
nor transfer of a competitor is a Phy result. Compute competing
partition support before deciding whether to run any additional
HMM-supported trees. R169 criteria unchanged; no use of independent
validation for decisions, no changes to R138. At 464 GiB free; <=9 GiB
estimated for edges, partition evidence, transient ABC files and logs.
### 21:03 UTC. R521b and R522b verified; R523 succeeds

108967..970: Four AB/BA paired trials on size quantiles plus 24
largest recovery trees per dataset; some families appear in both
samples, not independent replicates. Reference and mid01 exact for
all observed roots, events, ortholog pairs and confidence. Median
CPU ratios candidate/reference .498..613 per quantile sample and
.504..564 per tail sample. 31/32 paired differences faster, slow
replicate on QfO base. Single stress trees (external only, from
R514; n=1232,961,1249) .263/.269/.303. RSS is process high water
which may be dominated by parent launch; do not infer a pipeline
resource saving. 108953/4/6 R520a complete, QfO still required.
R522b 108960/108971/108961. Unit 2645 passed + 2 skips (unavailable
retained terminal receipts and GPU), integration 24 passed, 147
additional checks with JIT disabled. Combined line hit coverage
6700/7552 (88.72%), 6965/7552 (92.23%) adding nojit. R326 88.66%
and 92.19% respectively. No promotion from implementation checks.

    python tree_cost.py d R518-d profile
    python tree_cost.py d R519-d reference
    # mid01 on PYTHONPATH for the next line only
    python tree_cost.py d R520a-d comparison
    python tree_bench.py d R521b-d mid01
    python tree_qa.py R522 mid01 108957 108958 108959 --failed
    python tree_qa.py R522b mid01 108960 108971 108961

R523 checked reconstructed integer score for 18,235,373 +
17,579,739 + 89,703,492 nonself hits before estimating envelopes.
All within 1e-7: use exact integers, no imputation. Inter-species
median exponents .4603 OB, .2820 Three, .3137 QfO vs fixed .5.
R524a native / b calibrated, temporarily encoded ABC files rebuilt
losslessly (17 digits, digest recorded). 108975/6/9 & 108977/8/80.
Nominal -I 1.5, no custom pruning or suppression of MCL's adjustments
to inflation during convergence. 3 CPUs OB, Three; 8 QfO, 96 GiB
ceiling. R525 108981..983. Separate independent transfer and timing
continue, no changes to evidence or gate.

    python conditional_graph.py d R523-d
    python global_flow.py d R524a-d native
    python global_flow.py d R524b-d conditional
    python global_capacity.py d R525-d
### 21:07 UTC. R526-529 paired whole-root challenge, prospective

R516 Three 108984: of 884 comparator-exclusive BUSCO true pairs,
843 outside original candidates, 858 retained on comparator trees
and guide, 842 with HMM guide. F1 .980800/.979598, 0 scored FP,
conditional only. R525 OB 108981 global MCL raw HMM graph adds 627
TP opportunities, conditional graph 441; merely keeping whole R135
groups contained brings these down to 79/68. Consensus provides 269.
These are not predictions. R528 will not feed either OF or MCL results
into a method. R525's broad partitions are expensive to re-infer and
slice through many current roots. Instead test focused realignment.

R526 distinct from R084 (one strongest external hit, below-root
overlap graft only), R169 (transfer of outgroup calls), R218 (within
shattered parents), R349 (restore mixed parent) and R524: challenge
pairs of *entire* R135 roots even if partial overlap in taxa and
even if they never shared a parent, with the same primary Viterbi
hit database before and after calibration. Each gene votes by target
species for a leading external root when unique and agreed under
both score systems. Weight by score relative to best hit to that
species under both; normalize for number of target taxa with
external hits per protein, and group size. An exact external tie
across roots abstains. Do not use reference annotations, MCL,
species names or labels. Require both directional supports.
Nominate disjoint pairs via (D) reciprocal highest directional vote
or (S) reciprocal maximum geometric mean of directional votes.
Use both layers independently; one hypothesis per root per layer.
Sole paired eligibility bound <=250 proteins combined. Assess
reciprocity before any biological or eligibility filtering.

R527 bound incremental score for contact across both roots with
perfect precision and all prior assignments protected; report
worst-case contamination if all pairs co-assigned. R528 require
optimistic five-way F1 gain >=.002 and coverage in at least two
datasets for each layer. Test affordable shared subset before
large computations. Focus on ambiguous duplications, so require
taxon overlap, >=2 taxa together, and >=2 genes voting on at least
one side. Also enumerate a stricter panel with at least half the
members voting per side and at least one perfect competitor
(non-weaker than all other hits, including internal) per side.
Use FAMSA and FastTree -lg under actual R138 guide and both root
procedures, align each distinct joint family once. No new membership
unless joint tree places both entire sources in one root; no new
native calls by closure; retain original calls and count conflicts.
R529 consider support, internal pair concordance and agreement of
both rootings. R169 and out-of-sample requirements unchanged.
R526..527 <=2 GiB new receipts and arrays; 464 GiB free. If
tree phase indicated, estimate its costs prospectively.

R526..7 verified. In the challenge stratum maximal possible mean F1
benefits over R135 for D and S are +.00840 and +.00936 (both
+.00651). Both stricter layers still have >.0055 ceilings. D closure
adds 1562 TP /15826 FP in OB, 25/6664 VGNC; S adds 1212/13987 OB
and 64/7334 VGNC. No use of unfiltered closure. R528a: 32 equal
count strata by (gene count * total residues) separately inside
and outside strict per dataset; median of each bin, 192 challenges
in total, no reference selection. Estimate strata cost with
weighted wall times and check max RAM, disk. Retain pilot calls
as separate inputs (complement only in R528b). Disk free 454 GiB.
Analyze D, S and intersection independently at challenge and strict.
Require both versions to put all genes in one root. Compare new
cross calls (1) guided R138, (2) both resolutions, (3) high in
both. Compare no within-root gate to all pre-existing pairs
recovered in both resolutions; retain all initial assignments in
all cases. Always assess group benchmarks on intact new groups,
not on pair subset. R169 controls including effect and simulation
validation still apply. OF guide QfO R515 started 20:36 with
02:40 limit; 108943 R517 QfO pending canceled before start,
replaced with 108991 six hours for long-tailed families (7873
genes cost ~2095 CPU s and ~18 GiB in the reference arm alone).

21:21 UTC, R528a verified on OB 108992, Three 108993. Of 64
challenges each, 42/58 unite, but only 19/26 preserve all old
native calls under both procedures. Estimated total 7636/10008
single-worker family wall s incl both roots, not a CLI timing.
Pilot storage <6 MiB each, projected together <1 GiB, free 453 GiB.
For research this is justified to quantify the upper to realized
conversion; would have to investigate the >10% burden before use,
and inference for a single proposed rule would require fewer trees
than this entire panel. R528b advance OB & Three with four workers
each, R529 after both shards within each dataset. QfO independent
budget after pilot. R529 via same additive scorer as R169. No
increase in confidence by closure. Research tests 646 passed.

### R530..531. Recovery mechanism, 21:23 UTC

R519 verified 52,999 gene trees per rooting. R520a QfO has begun.
R528b OB/Three running. The existing development screen and fresh
identity checks establish combined gains but do not apportion
effects among interacting modules on common input. R530 explanatory
factorial (not selecting or changing a feature). Use the verified
frozen primary hits with and without the R053 missing-species Viterbi
hits (H). Keep the R138 inference rules, but independently enable
complementary intact family joins (C) and single-copy restoration (I);
then in Seq enable reciprocal-core separation (S) or in Phy vary
within-family root choice (M: protected midpoint vs reference).
Within-family results may only differ for calls where membership is
invariant; do not add closure inside a tree. Full must match R135
exactly, none must match R002. Report all 16 combinations per mode
at each endpoint, groups and pairs, raw differences and stage
counts. Compare adding each module last with the mean contribution
over all 24 orders; require sum to equal observed changes in all
scores. No causal interpretation for individual families, no claim
of a runtime effect of toggling cached evidence. R531 verify from
independent score tables. No validation or confirmation set. <1 GiB
new output at 453 GiB free.

21:25 UTC. QfO R528a 108994 completed. Of 64 families 60 join, 16
retain internal calls by both schemes. 36,339 single-worker family
s estimated (8.9% of R139 CPU as a rough diagnostic, excluding
nominations), 7.5 MiB observed suggests <1 GiB extrapolation.
Advance remaining QfO 6,418 with 8 workers. Whole R528b/529
expected <3 GiB. R530 intervention isolation tests passed.

### R530..531. 21:28 UTC

R530 109001..109003. Both true endpoints and native sets verified.
R531 checks both limits against the independent R492 CLI audit;
160 observations, 24 orders per measure, telescoping checked. Contributions
in F1 percentage points averaged across orders (not standalone gains):

    module                                      Seq      Phy
    H extra taxon-targeted HMM search          +0.2383  +0.2754
    C complementary intact joins               +2.3280  +1.2410
    I restore single-copy components           +2.1306  +1.6751
    S separate Seq cores                       +0.6748       NA
    M within-root protected midpoint                NA  -0.0289
    total                                      +5.3717  +3.1626

I accounts for +9.998 VGNC recall points (Phy). C contributes
+7.073 Three recall, H +1.850. Without M, Phy TreeFam-A precision
.9583876 vs .9593314, violating the point gate. M adds .323229
SwissTrees precision points and costs .58078 recall there when
applied last. It is not a general precision-recall improvement.
Incremental removal of H costs .4747 Seq and .5497 Phy F1 points;
on its own H is evidence only and has no measurable change. No
module selection. Negative contributions are retained.

    python challenge_roots.py D R526-D
    python root_capacity.py D R527-D
    python root_challenge_trees.py D R528a-D pilot
    python root_challenge_trees.py D R528b-D rest
    python screen_root_challenge.py D R529-D
    python followup.py R529
    python recovery_factorial.py D R530-D
    python other_reports.py R530 scores
    python factorial_summary.py

Use R138 env, D=ob/three/qfo, followup after all three. R528b and
R529 active or pending. R526/R527/R528a/b reports with other_reports
census, bounds, counts. Full research suite 649 pass. R179 C active.

### 21:29 UTC R532..535 discriminative gap characters

R531 isolated copies account for +1.6751 Phy points on average and
much of the remaining loss is among shattered parent groups.
R414 trimmed gappy alignments, R439 matched amino acids on columns
observed in three copies. Neither uses homologous gap boundaries as
individual characters. Relevant cautions: Evolution of protein indels
in plants, animals and fungi (https://pubmed.ncbi.nlm.nih.gov/23826714/),
and Indel Reliability in Indel-Based Phylogenetic Inference
(https://academic.oup.com/gbe/article/6/12/3199/548332). Recurrence,
overlaps and alignment uncertainty preclude using this as proof.

R532, before any labels: exact maximal gap at [a,b), two canonical
residues on each flank, compared only to the same exact gap or a
fully occupied tract and flanks. No terminal, ambiguous or partial
calls. Retain events observed as gaps in >=2 taxa and as filled in
>=2 taxa. Record shared gap, shared and distinguishes a competing
copy on one/either side, shared discriminating both, both different
with/without a matching competitor. Opposing signal requires that
a second gene in the taxon of the filled member shares the identical
gap. Count per tract not column; no probabilistic independence claim,
no direction inferred. Missing/uncovered is not agreement. Reuse only
R439 inputs and verify every alignment and pair roster; unmodified
species guides, R138 HMM calls and decision boundaries. R533 evaluate
coverage and real opportunity in the same QfO projections as R440
including exact controls. Test shared, only discriminating,
both-sides, two such tracts, opposed, opposing excess and clean
subsets. If informative test R534: simple opposition veto and direct
or repeated support with no contradiction, coupled with independent
HMM and tree evidence for real groups and native predictions. No
use of final data to set parameters. If R169+ is attained require
independent validation and testing of indel opportunity itself
before inferring transfer. No tuning on R450/461 etc. Free 452 GiB;
expect <1 GiB new evidence using cached alignments.

### R533 21:34 UTC; R534/534i preregistration

109004..6 all R439 alignments, gap states and candidate keys checked.
R533 109009 unfiltered controls identical to R440. Of 1,214,404
external hypotheses 181,543 have one discriminating shared gap,
29,165 two or more. The latter include 67/0 VGNC, 0/0 Swiss,
43/0 TreeFam-A TP/FP. However their ceiling is only +.000478
in five-way F1 if other endpoints unchanged. One gap discriminating
in both taxa (50,676 pairs): 93/4 VGNC, 194/1 TreeFam-A. Shared
(529,501): 251/16 and 1576/241. Internal: 327,240, 154,138 with
a discriminating gap, including 85/3, 35/15, 144/19. Opposing
gaps for 98,802 include 29/3 Swiss, so no automatic veto justified.
At least one discriminating event has summed upper potential
>.002 each across new QfO calls in external or internal arms, but
neither is expected to suffice alone. Assess without aligning
additional proteins. R534 the six R441 external options with
at least one direct HMM direction (no tree-only) and R534i
eight internal alternatives with HMM support across both weak
parsimony thresholds. Keep older substitution/leader gates as
in R441 none (do not add R441's tested matched-site threshold).
Factorial across: ungated, shared, distinguishing, bilateral,
repeated, shared or distinguishing or repeated with no opposition,
veto and majority. Verify all common controls. R535 combine only
where both arms each give a strictly positive point-eligible gain
(no P/R/F1 loss from R135) with direct positive tract evidence
(shared, distinguishing, bilateral, repeated or their clean
counterparts), choose highest average F1 then fewer extra calls
then lexical order per arm, combine disjoint pools exactly once
if joint .002 attainable. R169 and independent validation still
apply. This is development, not a confirmation. No changes to app.

R510 109007..8 dependency after 108928/108933; check raw successful
receipts before assessing, then collect both for R511.

### R515b. 21:38 UTC

Slurm 108940 R515-qfo terminated by signal 11 at 21:36, after
the seventh large family (i=6) and ~3631 CPU s, peak 18653628 KiB.
GNU time on this host reported Exit status 0 despite the signal.
There is no verified.json, and this is not a measurement. Do not
impute. R517b is independent and still running, do not duplicate.
The raw nested depths in the first twelve trees were 29..52, so a
pathological deep tree is not evident. Root cause not established.
Reject any signal or nonzero time status in the receipt reader.
Repeat the identical R138 case (both rootings) with independent
Python workers and checked checkpoints, first isolate i=7, preserve
failures and explicitly verify the resulting scientific tables and
every key against R515 OB. No fallback to a different root policy,
inference code or partial dataset. Plan R515b-qfo four workers,
48 GiB (18 GiB largest known single task), no more than ~3 GiB
new disk at 451 GiB free. R524a-qfo done; R524b underway.

### 21:45 UTC audit, R537..9 prospective

R515b OB 109015 identical group and pair arrays at both roots
and a separate readback matches all 8266 per-family scientific
records and roots.tsv. R515b QfO 109014 isolated i=7 completed;
others running. R536 through job ID 109013: 1,279 unique job IDs
in numeric job columns of the archived R*_jobs.tsv. Ten nonzero
statuses are explicit negative controls/failed trials R331, R521a,
R522. All other 1269 exit zero, no signal-counted success. This
checks recorded process status, NOT a guarantee of scientific
acceptance or enumeration of jobs without summary tables. R535
109016 refused combined table due to absent columns padded NA;
checked values identical for all 540 records. R535b use required
exact source values plus only NA additions, same choices.

R537..539. R518 on largest QfO quantile has 27,912 species_lca
calls (160.9 cumulative instrumented s) in orient/rooting plus
28,006 calls (35.4 s) in reconciliation. Root species union for
a given family is constant on every edge. Use per-tree caching of
species sets for LCA, hoist the root union and avoid repeated
internal mapping. No global caches or dependencies. Retain same
root comparisons and validation exceptions. Skip further split
compression unless profiling indicates its need; do not affect
public API. Evaluate incrementally against mid01 (not original)
with R521b matched process design. R537 exact replay vs R519
including all real tree decisions in both modes, R539 package
tests and coverage. Wait for successful R520a application commit
first. No change to frozen R138 benchmark or claims. R537..9
<1 GiB at 450 GiB free.

### R532..535b. 21:46 UTC

R534 external 33/60 and R534i internal 14/80 meet the point gates;
neither has an incremental winner. R535b 109017 rechecked 540
trial rows, locked external any_one:distinguishes (+.000601953)
and internal weak70_certain_leader:shared (+.000825671). The first
adds 68/0, 0/0, 73/2 TP/FP to QfO, the second 61/0, 6/0, 108/1.
Neither changes OrthoBench or Three scores. The QfO sets are
disjoint and reproducible. Keeping only their new TP still yields
at most +.00143176 across the five. Stop this branch; no transfer
selection or unexamined histories used.

    python gap_characters.py D R532-D
    python gap_character_effect.py R533-qfo
    python gap_character_score.py D R534-D
    python gap_character_score.py qfo R534i-qfo internal
    python followup.py R534
    python followup.py R534i --pairs-only
    python gap_character_joint.py R535b-qfo
    python status_audit.py R536 109013
    python tree_blocks.py D R515b-D of

Use other_reports as above with R532 (no tables), R533 scores,
R535b bounds, R515b roots manifest; latter command for D=ob/qfo
only, four workers QfO and two for OB. R515 and R517 originally
run with tree_cross.py D LABEL-D GUIDE, GUIDE=of/oh. Use
tree_transfer.py qfo R516-qfo --of R515b after both guides verify.

### 21:47 UTC. Exact R520a accepted, R537 implementation

R519/R520a 52,999 in each of two modes, 8/8 ledgers identical
including every per-family field except CPU and wall durations.
All R520a modules match mid01 and all 47 receipt sources match
the working app. Mid01 receipt d06ec0ab841788bc671cb40b467ee309adf0733b73063e5ceae7788c150f7414.
Pushed application b541d049f6b301460a0cf27cdf15218864765406.
Component comparisons R521b, not CLI speed. Full unpaired
protected replay CPU candidate:prior .914/.954/.741/.852.
The reference path does not use midpoint; its unpaired ratios
.883/1.226/.975/1.196 illustrate why not to infer a universal
end-to-end benefit. 667 research tests. R537 use LCA associativity:
map leaves once, fold child mappings and cache each pair of mapped
nodes within a single call. Thus no repeated conversions from
species sets or root comparisons. Include a coverage check on
deep and multifurcating guides and every nonempty leaf subset.

### 21:58 UTC. R537..R542 exactness and release protocol

R537unit 109018 passed (71), R537 109019..22 QfO, OB, Three and
YGOB on lca01 (e7819283c4144280ee73ad6ccd8b7b11763ad53fbf7b4b929c2c0b984a88015c).
R538 109023..26 same order, same protocols and quantile/tail/stress
rosters as R521b but change mid01 to lca01. R539 109027..029 coverage.
R538 incremental CPU ratios qfo .562/.615, ob .855/.907, three
.729/.996 and ygob .712/.891 for base/tail, 26 of 32 paired trials
faster. Stress .970/1.057/1.060 on QfO/OB/Three, each 2/4 faster:
no claim of stress gain. Not total CLI estimates. Require R537
ledger identity across both roots and R539 suite before accepting.

R540..542: once exact application changes are accepted and pushed,
freeze the same recovery method on the current CPU package with
build_receipt.py. R541 run one fresh execution of both modes per
original full panel and YGOB (8 commands, not 8 new independent
validations) on 32 cores/128 GiB after 108115. This repeat checks
implementation only. Never combine with R179 or infer speed from
n=1. R542 compare to the R222 roster, re-hash all programs, inputs,
search checkpoints, edges, source assignments, alignments, trees,
reconciliation events, memberships, pairs and recovery evidence.
Verify corrected singleton counts versus actual partitions. Any
scientific discrepancy blocks treating the new package as equivalent.
Keep R138 and its R179 timings frozen. ~449 GiB free, allocate under
40 GiB additional, require at least 180 GiB free at launch.

### 22:08 UTC. R537..539 exact and accepted

109019..22 exact across all non-timing fields, including the
per-family rows, R519 -> R537 on 52,999 trees under *each*
of the reference and protected rules. Total component CPU
seconds reference/protected, R519 711/1554, R520a 714/1231,
R537 405/781 (not paired CLI runs). Raw job measurements in
the cost, jobs and matched tables; R538 is the incremental
paired comparison. R539 109027..109029 2649 unit, 24 integration
and 147 targeted no-JIT passes. Of two skips (CUDA unavailable in
this CPU setup; archival data), also ran the retained 20-receipt
test separately, identical test file in the sibling archive via
pytest --import-mode=importlib, importing lca01 (module path
checked), passed. No writing to archived tests or fixtures. 88.746%
combined; 92.255% with no-JIT. Research 670 tests. Sphinx extended
reference build passed (-E -W --keep-going). All 47 source checks.
Pushed 023f9fd4a38e7dbac6c45916af72b926a3d979a0 and documentation
f9409c9d112710883f15335dc6853a5f55160ca8. Compared post-push fresh
release01 to lca01; only non-participating CUDA object differs.
R524b QfO completed, R525 QfO in progress. R528b and R529 also
complete Three but not QfO. R517 QfO passed i=7. R510 plant success.
R179 C running. No interim scores used to select R540.

    # R537 lca01, R538 frozen01; D=qfo/ob/three/ygob
    python tree_cost.py D R537-D comparison
    python tree_increment.py D R538-D mid01 lca01
    python tree_qa.py R539 lca01 109027 109028 109029
    python other_reports.py R537 cost --datasets ob three qfo ygob
    python other_reports.py R538 trials matched --datasets ob three qfo ygob
    # R540 protocol; see earlier command for native build
    python build_receipt.py release01 release01.json --status frozen
    python release_check.py lock release01.json

### 22:12 UTC. R540 freeze. R525 and initial R543..546 design

R540 app f9409c9d, research d51acf7f. Frozen release01 receipt
3b3f56cbefc1550a429d51b9dc00350baddb325aacd3cf9e0b070dd71e41f181.
Plan SHA 77e9e7e51d0ef752d64bdb3f4e872cd050554023f469f42bb1497bdd20b2cc54.
R541 submitted afterok 108115, sequential A..H 109030/31,
109033/34,109036/37,109039/40; R542 checks 109032/35/38/41
after respective pairs. Each CLI uses fresh_cli.py as R139 but
--receipt release01.json --freeze-sha (above); audits use
release_check.py check D R542-D (plan SHA). Fixed method, CPU
only. ~447 GiB free. No additional timing replicates.

R525 108981..3 R524b calibrated graph contains 13736 missed
TreeFam-A relations (R524a 12050); treating membership as orthology
adds 14127 FP there, 591560 VGNC. The prior candidate partition
contains only 3256 missed TreeFam-A. Even under a 1000 gene cap
R524b has up to 6112 available with both prior roots intact. A
looser partition is not a solution by itself. The high group
closure false positives motivate testing *multi-root* reconciliation
with competition from other copies, not direct transfer of group
closure. Neither graph used OF search scores, MCL labels
from other tools or trees. OF3 MCL is a separate capacity control.

R543 select *new* contexts using only HMM results from R524b and
the frozen R135 assignments. Exclude any context already equal to
an original candidate or pre-refinement family. Require repeated
species and two or more distinct species among intact sources,
at least two complete R135 roots in the new context; other genes
can inform the tree but not enter new assignments. Split into
3..200 and 201..1000 genes. Measure favorable TP-only ceiling on
potential additions between *different* intact roots per stratum
and union (including a diagnostic of agreement with R524a).
Compare to the R169 hurdle. R544 independent pilot based only on
median by cost proxy in 24 equal-count bins in each size class;
prepare all attainable contexts if scientifically justified and
feasible. No relabeling of endpoint data or selection by family.
Original frozen Phy guide, FAMSA, FastTree LG and original tree
pipeline with protected midpoint. No claims of default eligibility
without timing and held-out simulation validation. Reserve seeds
untouched. Budget 20 GiB in addition to R541.

R545: require intact sources map to a single new reconciled root,
use a separate check of whether the tree retained the source's
old pair calls. Record split and unresolved cases as well. R546
score additions only from those new trees with original within-root
pairs preserved. Assess confirmation in both HMM graphs and
high-confidence native assignments separately. Scope from label-
blind evidence; no reference-guided exception. Different from
the two-root challenge R528, original pre-parent R349 and local
secondary MCL limited to fragments in R219/R223/R298.

### 22:21 UTC. R543..544b and preregistration of context comparison

R543 109042..44 QfO, Three, OB verified inputs from R524a/b and
R135. The optimistic TP-only envelope across *distinct*, intact
roots is +.00355353 for 3..200, +.0221045 for 201..1000, +.0254601
combined (max .8495640 if every scorable addition were correct and
no prior prediction lost). Of 5729 TreeFam-A missed calls, 5402
are large, in 43 contexts. Maximum counts 41/408/1/5729/110 for
OB/VGNC/Swiss/TreeFam-A/Three. Thus both bins have sufficient
opportunity to justify a screen, neither alone can reach the
aggregate goal. >1000 separate stratum +.0163318 but only 26
contexts (124646 proteins), 901e9 quadratic residue work units on
QfO compared with 25.7e9 within-cap. Not a speed claim.

R544a 109045..7 JSON rejected numpy int32 stratum index before
inference. Retain failures, cast only those IDs to Python int and
test JSON round trip. R544b 109048..50 same roster (QfO 48 trees
11094 genes, Three 48 9367, OB 43 7333); 27,794 total. R545 re-read
every alignment/raw tree digest and re-evaluate both roots; native
reference and protected reference-or-midpoint, same group identity.
Record all calls, split old roots, prior native containment. No
transfer set used. Assess cost before dispatching complement.

R546 protocols, specified before examining any scores from the tree
reconstructions. Apply each policy across all datasets and compare
to the unchanged R135 member labels and pair list, never use the
conditional partition itself as a prediction. Candidate edges only
between distinct, intact old R135 sources in a *single* new tree
root. Keep all existing native pairs. Arm names combine:

- small, large, combined, as above;
- intact or protected (each old source retains every one of its
  native calls in both tree decisions; zero calls vacuously pass);
- protected rooting, intersection of both decisions or high in both;
- no further requirement, raw (both sources assigned intact to
  the same uncalibrated R524a context), one or both directional
  HMM hits leading for the target species (positive and beating
  their runner by >=15% of score as in earlier R138 evidence),
  raw and one, raw and both; or the R526 mutually top external
  partner relation (either layer before size filtering). Use the
  verified R201 primary + targeted HMM leaders.

126 arms. Merge only the connected components of qualifying native
links, never close the native pair set. R169, cost and validation
criteria unchanged. No inference on held-out data for a screen.

### 22:25 UTC. R515b and R540..546 reproduction

R515b 109014 complete 2510.81 elapsed s, 8260.05 CPU s in the
4-core diagnostic, all 16 batches. No inference about the cause
of the earlier crash. R517 original-guide swap in progress. R544a
failure accounting from GNU time via tree_qa.resources, retained
input failure logs. R544b trees under way; 15 context tests pass.
Analysis for small, large and combined applies across all datasets,
including where no new scored calls are attainable. Same frozen01
environment for each step (D=ob, three, qfo), no repeats of the
pilot in the completion sample.

    python context_scope.py D R543-D
    python other_reports.py R543 census bounds
    python context_tree.py D R544b-D pilot
    # Conditional on costs
    python context_tree.py D R544c-D rest
    python context_evidence.py D R545-D R544c
    python context_score.py D R546-D
    python followup.py R546

For R544b,c use other_reports.py LABEL work counts. R545 counts.
Use fresh output names on replication and bind their receipts.
The R540 freeze and R541 ordering are independent of R543..546.

### 22:34 UTC. R517b, R544c, R547 and induced path hypothesis

108991 R517 QfO signal 11 after recording i=26 despite GNU time
status field 0. No receipt. R516 109056 submitted before the failed
collection was known, refused absent R517 row, exit 1 in paired_tree,
no eligible results. Kept both attempts. R517b job 109057 as R515b
using OH guide (16 batches, no change of algorithm). Wait for all
shards, verified.json and _jobs.tsv before R516b, both --of R515b
and --oh R517b; fresh destination required.

R544b + R544p 109052/3/4 verify all 139 calls (two rooting procedures,
exact every predicted pair, confidence class, root and checksums).
48+48+43. Summed individual family-seconds projected by strata:
OB 4725, QfO 43140, Three 10680, not CLI wall time. Plus e.g. 10688
CPU s QfO R524b recalibrated graph even if R524a raw not used. This
is a concerning burden against 10%, but an effect ceiling of +.02546
justifies measuring biological potential, not default promotion.
Pilot disk projections total ~1.42 GB at 445 GiB free. R544c
109051/55/58 OB/QfO/Three, respectively 4/12/6 physical CPUs, fresh,
pilot excluded; R545 109059..61, R546 109062..64 (OB,Three,QfO)
depend on preceding result. R529 108997/8 complete; QfO 108999 active.

R547. Target diagnostics, not altered acceptance. Exact pooled
integer count arithmetic for VGNC, Three and single-label smoothed
TreeFam-A only. Reproduce all three unmodified CLI values and R543
ceilings. In an add-only arm VGNC Phy with 22117 TP, 13 FP needs
>=1702 TP to accommodate a single new FP. Only 1815 eligible misses,
408 in R543: no FP affordable. Three needs 291 TP without FP to
reach .95 vs 110 reachable, no FP affordable. TreeFam-A needs 5310
TP at zero new FP to reach .75 vs 5729 potentially available. The
241 FP budget at 5729 is a *precision* constraint alone, not a
guarantee of F1. Don't treat SwissTrees and OB as pooled micro
scores. Also report target recall at fixed precision for all five.

R548. New diagnostic, before any scores. The full undirected
orthology graph of a fully resolved speciation/duplication history
under the classical model cannot contain an induced path on four
vertices (https://pmc.ncbi.nlm.nih.gov/articles/PMC5123252/).
However R135's calls are not a complete relation; absence does
not signify paralogy. A violation is not a sufficient reason to
add or remove any edge. Unlike R269 (two-color cross-split
bipartite graphs), count all induced paths on four vertices in
the R135 native graph, no inferred species split, HMM augmentation
or benchmark selection. Check all edges in one reported root;
unlinked roots cannot participate. Tabulate deletable existing
edges and insertable missing cross-species chords, with separate
central/outer and near/far counts, count identities and exhaustive
small-graph controls. R549 after this: how many scoreable FP are
eligible for review and how much favorable gain if all eligible
FN but no FP were added within roots? Inspect no held-out data.
Apply R169 and do not promote or change a default. <2 GiB planned.

### 22:40 UTC. Four-vertex result and R550..552 species triples

R548 109065..67. All native labels and pair keys reproduced the
R222 files for the Phy runs. Across 981463 OB, 1371003 Three and
6852974 QfO native pairs, NO induced path on four vertices. Sum of
center counts equals count of terminal nonedges after complementation
and both tip counts twice that. All 1024 possible five-vertex graphs
agree with independent enumeration; also checked disconnected and
multiword examples. R549 vacuous by exact zero input: zero candidate
FP for removal and zero missing chord TP. No graph edit justified.
Do not infer correctness from absence of this necessary inconsistency.

R550 distinguish consistency with *a* duplication/speciation
labeling from agreement with the inferred species tree. For triples
with x--z and y--z present, x--y absent, all species different,
the complete classical relation would imply xy|z in a matching
species tree under duplication/loss. See
https://pmc.ncbi.nlm.nih.gov/articles/PMC5123252/ and
https://arxiv.org/abs/1712.06442 for theoretical context. These
are not complete relations. An unresolved triple will not count
as support or conflict; a discrepancy does not determine which
call, missing call or tree split is wrong. Do not use a reference
tree. Reconstruct the alternating union/join decomposition within
each R135 root; verify R548 independently, preserve original pairs.
Count all same-root nonedges with at least one conflicting witness
and existing edges involved. Separate same-taxon exclusion, distinct
witness taxa, support and opposition, and whether the whole two
sibling modules containing the missing edge are disjoint in species.
Test a per-pair insertion's feasibility in the full relation and
the opportunity if all allowed cross-links between two compatible
modules were proposed. R551 compare opportunities against actual
scorable missing and true/false existing QfO sets. Membership
unchanged on OB/Three. If reaching >=.002 favorable mean appears
possible, R552 test tree-consistent candidate transformations with
and without HMM corroboration, never close arbitrary graph paths.
No transfer selection or change of defaults; R169 gates unchanged.
Limit new evidence to <3 GiB, 445 GiB free at last check.

    python precision_headroom.py
    python relation_paths.py D R548-D
    python other_reports.py R548 counts
    python context_pilot_replay.py D R544p-D
    python other_reports.py R544p estimates

### 2026-12-26 22:50 UTC. R506..511 independent synteny transfer

R507/508/509 all 12 fresh CLIs (108922..33; R510_sources cost,
inputs and receipts). Accuracy at 8 cores only. R510 109007/8,
R511 109068/9, all matches verified including reversals, all
20,000 paired draws valid on the high-confidence pooled axes.
No reference or membership labels were used by the inference.
R510_census: partial sets of 55,233 / 53,962 proteins, NOT whole
proteomes. AtAlpha and TGD high-confidence fractions 5835/7243,
2210/5589 pillars. These are putative orthologies conditional on
gene order and retention. Within-pillar only, not a genome-wide
accuracy estimate or a second independent measure of the *same*
five development benchmarks. The 50-pillar blocks are a dependence
sensitivity, not verified independent chromosomes.

- Seq F1 plant .825857 -> .827281, fish .866260 -> .871566.
  P improved .000568/.001601, recall .002885/.010918. OF-Seq
  .831486/.877836. FPR increases .000136/.001711 even though
  precision improves. Keep the two quantities separate.
- Phy native .907712 -> .908558 (dF .000846 [.000537,.001185])
  and .941253 -> .944018 (dF .002765 [.001969,.003639]).
  dR +.001496/+.005256. P .976635 -> .976610 (dP -.000025
  [-.000150,.000045]), .970868 -> .970829 (dP -.000038
  [-.000225,.000110]); intervals spanning zero do not prove
  equivalence. Relative to full OF (.939798/.965746/.952595,
  .949302/.985057/.966849), precision is higher but recall and F1
  lower. No extrapolation to unseen taxa.
- Investigated both dP. R510_scores, high/native, 154 TP, 7 FP
  gained, 1 FP removed, 0 TP lost for plants. Single-single gains
  135/0; one duplicated 12/6; both duplicated 7/1 with 1 FP
  removed. Fish 350 TP/13 FP, no removals: 339/6, 7/7, 4/0
  respectively. Rare gains when one side retains two copies have
  low marginal precision. Stronger than counting all new calls
  as TP; second example of risk following polyploidy. Do not use
  these observations to tune. R138 stays opt-in.

    python other_reports.py R510 scores sources census --datasets plant fish
    python other_reports.py R511 checks intervals --datasets plant fish

### 22:50 UTC. R550..551 opportunity beneath the guide

R550 109070..72 strict guide conflicts among 10,608/2,980,040
OB, 11,112/5,938,611 Three, 2,973,521/36,014,189 QfO informative
triples. These are overlapping triples, not independent tests.
R551 109073 rechecks R492 before scoring. Among 573,829 missing
QfO links with at least one conflict, VGNC 43 TP/2 FP, SwissTrees
15/46 and TreeFam-A 562/54. Adding them all loses precision on
all three. Deleting existing edges implicated would lose 137 TP
for 1 FP on VGNC, 883 for 57 on TreeFam-A. Neither the guide nor
all current calls are truth. Even perfect addition of only scored
TP among these conflicts gives at most +.002701 in the five-way
mean with unchanged membership. Only +.000901 for complete disjoint
sibling joins triggered by a conflict. However admitting all
disjoint siblings or feasible individual insertions regardless of
conflict gives a generous +.005109 bound before compatibility.
This is an opportunity estimate, not a result. Tests enumerate
all 1,024 labelled graphs on five vertices for single edits.

    python species_triplets.py D R550-D
    python other_reports.py R550 counts
    python triplet_capacity.py qfo R551-qfo
    python other_reports.py R551 capacity risk --datasets qfo

R552 precommit: no changes to memberships or existing native
edges. Two types of edits: join disjoint sibling modules completely
or add a single legal edge between siblings. At most one use per
sibling, never incomplete crosslinks to unrelated children.
Recheck the entire resulting graph for P4s as local edits at
different levels could interact. Compare conflicting witness,
all, and multiple-taxon conflict evidence, with/without additional
one-way and reciprocal HMM leadership established via R201. Select
unambiguous support or disjoint matching, ties by fixed order only
as a sensitivity. Measure marginal affected TP/FP and full QfO
metrics. R169 point and transfer gates remain unchanged. Biological
interpretation requires more than the absence of induced paths;
a join can hide genuine duplications. No updates to the holdouts.
689 research tests passed before R551, plus two R551 tests.

### 2026-12-26 23:00 UTC. R552. Further context tree experiments

R552 109074, 36 global policies with separate results for tie-ordered
sensitivity. Four targeted tests; P4 check on all changed roots after
joint edits. 10/36 satisfy all P/F1 points; none >= .002 gain at
those points. join.taxa0.hmm0.greedy adds 133389 across 3310 roots
including 68/0 VGNC, 8/0 Swiss and 217/21 TreeFam-A TP/FP, the latter
.911765 marginal P and -.00050571 total P. Best protected gain
one.taxa0.hmm1.unique +.000319 (4448 pairs, 36/0, 2/0, 1/0). Do not
promote. R516 OB and Three partial tables recovered from receipts.

    python triplet_decisions.py qfo R552-qfo
    python followup.py R552 --pairs-only
    python other_reports.py R516 allocation changes scores --datasets ob three

R553/554 precommit. R239 identifiers: 38,805 old QfO groups include
multiple components of the native pair relation. A whole source
test during reconstruction can exclude a new assignment when a
*different* unconnected subset of the same prior group moved.
R241 tested HMM-only atom relocation. Here retain the entire old
membership as well as the native pairs, adding only direct native
tree calls from the guarded R544 tree decision. R546 requires the
entire previous source to be in one new root, never considers
additional calls within a source and filters individual edges;
R553-4 relax the **unit**, strengthen the **call** invariant. For
each eligible unit (whole source control or connected component),
require one context, one alternative root, and that the new tree
recovers every old call on that unit. More conservative sensitivity:
preserve its internal relation exactly. Build independent extensions
from induced *connected components* of the new relation on all
such units. No selective addition of isolated high-scoring edges
from one component. The resulting union must be P4-free if input
relations are. Cross-group extensions join membership only; no
implication that every cross-product pair was called. No splitting
or sacrificing any original call.

R553 verify the global calls against R545 and the R239 native
component count; census opportunities and measure optimistic
TP-only gains (membership gain only via connected joins). R554 if
>=.002 achievable with added TP alone: test all, small and large
contexts; accept entire eligible extensions, or require each
incident unit to see a new link with high tree confidence, at
least one decisive HMM direction, both, or the combination with
high. A sensitivity also requires such evidence at every new
contact. Rank by R169. Never tune on independent data. Existing
R544 trees only; no new alignment or search. 443 GiB free; limit
new artifacts to <2 GiB. No joint timing use.

### 2026-12-26 23:08 UTC. R528b, R529 complete; R555+ plan

13,768 total joint contexts in R528a/b (192 pilot + 13,576
complement). Per-dataset complements 2752/4406/6418, QfO alone
38,109.67 CPU s on complement, 5846 wall s, 1,250,556 KiB maximum
process. R529 global policies: 2/36 satisfy point guards and none
dMean >= .002. both.challenge.intact.high +.0008546282, OB
413/41 added TP/FP (weighted dP +.000514, dF +.003369); Three
11/0 +.000859 F, VGNC 2/0 and Swiss/TreeFam-A zero measured gains
despite 8732 additional native QfO predictions. Guarded version 4/2
VGNC loses .00009019 P. Pair challenge limited by applicable cases
and intact, complete-source constraints. No promotion.
R553 OB/Three opportunity pass. Wait for QfO before applying R554;
132 policies, recheck graph and source eligibility. 701 tests pass.

    python other_reports.py R528b counts
    python followup.py R529
    python context_components.py D R553-D
    python other_reports.py R553 capacity
    python context_project.py D R554-D  # conditional
    python followup.py R554

R555..556. R543 above 1000 proteins omits 3543 possible TreeFam-A,
567 VGNC links between intact groups. New hypothesis: forest of
bounded subfamilies within each giant context. Use the R523
calibrated HMM network only. At most 200 or 1000 genes, deterministic
descending edge weight with lexicographic ties, skip oversized
unions. Control: no contraction. Contrast: contract each complete
prior source (other genes individual context only); compare maximum
edge and mean of per-gene best relative scores to the other source
over all genes on the less supported side. Normalize each gene's
HMM score by its best link outside its source within the current
giant context. Include all copies and count a missing link as zero.
No ordering by reference annotations. Report total eligible tree
work, inclusion and attrition. Split only the 2/3/21 excluded
giant contexts on OB/Three/QfO; use same R543 requirement of >=2
intact sources, repeated species, >=2 distinct represented taxa
and not previously an identical candidate or pre-refinement set.
All other R135 predictions remain fixed. Never close a family.

R556 measure optimistic upper bound distributed by regime prior
to tree building. For biological testing require at least .002
optimistic gain on the five-axis mean and reasonable cost. Prefer
cap 200 on relative support, then 1000 if necessary. No family or
dataset-specific selection. If feasible R557 split pilot, remaining
trees, R558 audit, R559 new calls only with R169, protecting against
prior losses. No tuning on transfer. Bound <6 GiB storage with
442 GiB free; job cost not a matched end-to-end comparison.

### 23:17 UTC. QfO guide transfer and segmentation trials

R517b all 16 independent shards verified 109057. R516b 109081
QfO counterpart to R516 (same R330 controls, matched predictions).
This is **not** a new inference method: use OF3 MCL families AND
raw OF3 gene trees, compare OH reconciliations and the effect of
changing only the guide. Multiple inputs differ from R135; no
attribution of the whole shift to clustering alone. On the OH
guide, within-root guarded native calls: of 1487/469/9557 OF-only
true positives for VGNC/SwissTrees/TreeFam-A, 1138/420/7903 were
outside the OH candidate family; the conditional recovered totals
are 1208/389/5529. Net TP changes 1211-272, 389-525 and 5750-1813.
P falls on all three and dF is +.01933/-.01223/+.07341 vs R135.
For comparison swapping OF to OH guide with OF input and guarded
raw calls changes 388599 lost and 370924 gained native QfO calls;
the measured VGNC endpoints stay identical. Do not infer unchanged
calls from equality of scores. Three recovers 842 of 884 with the
OH guide and 858 with OF; OB the guides agree on results.

    python tree_blocks.py qfo R517b-qfo oh
    python other_reports.py R517b roots manifest --datasets qfo
    python tree_transfer.py qfo R516b-qfo --of R515b --oh R517b
    python other_reports.py R516b allocation changes scores --datasets qfo

R555 109078..80, R556 109082..84 done. Sources exceeding cap supply
context only as single genes, never an intact source. R556 verified
all 30 endpoint-parent opportunities before segmentation. Relative200
retains 54295/111580 genes in intact eligible QfO roots vs 37367
without contraction. Upper bounds from intact sources +1447 TreeFam-A
and +449 VGNC, zero other, mean +.00782047. Relative1000 upper
+.012614 for nearly 5x workload. Follow the precommit, only test
relative200. R557a 109085..87 scheduled 24 QfO, 24 OB, 23 Three.
R557p re-audit 109088..90. If reasonable, R557b 485 QfO, 25 OB,
none Three. R558 verify all assignment files; R559 apply the same
intact and protected, guarded/both/high, raw/calibrated-eligible,
HMM-vote comparisons as R546 but one combined <=200 stratum only,
42 policies. No other changes or use of hidden labels.

    python giant_forest.py D R555-D
    python other_reports.py R555 census
    python giant_capacity.py D R556-D
    python other_reports.py R556 bounds
    python giant_trees.py D R557a-D pilot
    python giant_replay.py D R557p-D pilot

R560..561: quantify opportunity remaining in each substrate, not a
selector. Begin from R135 and include every true scorable pair on
the same current group, same original satellite_v2 candidate or
connected through unions of those memberships. Extend to alternative
additional layers, including pre-refinement families, R524b and
the external OF3-MCL control. Connected-component closure erases
constraints, never an inference or a claimed endpoint score. Include
an even more optimistic zero-FP bound and retain all original TP.
Compare actual R516/b guide-swap outcomes vs R135 using within-root
pairs and native memberships; count exact overlap on scorable TP
only, verify against R330 and R516/b. Do not rank diagnostic
swaps as methods. New tables <50 MiB; 441 GiB free.

### 2026-12-26 23:34 UTC. R557 and R560..562 verification

R557a/R557p: all 71 prespecified pilot trees replayed. QfO
weighted estimate 42,533 summed family seconds plus the upstream
R523/R524b cost (about 10,783 CPU s). This puts the projected
extra work in the vicinity of 13% of R139 CPU; unlike direct
end-to-end wall timing, this mixes resource units, so use only to
budget the diagnostic. The experiment distinguishes missing links
in large components from reconciliation failures and has not been
promoted. R557b complement 25 OB and 485 QfO, all Three in pilot.

    python giant_trees.py D R557b-D rest   # ob and qfo
    python giant_replay.py D R558-D full
    python giant_screen.py D R559-D

R560 QfO pass 109091. R560a 109092/3 refused OB/Three because
tree_transfer.py changed after R516 to support sharded QfO. Input
check worked. Retain initial script digest
07476bdb018433eb86147da97411a94bc8e468d532712b987b78010f886f4fe6
and logs. R516c 109094/5 replayed the original inputs with the
updated script. Confirmed byte identity for scores, changes and
allocation; R560b explicitly requires both receipts and identity.
All three rerun, including independent QfO copy. For R561 use
frozen01, not e5c import context. Initial local reporting stopped
before accepting output (allow non-applicable padded tn/fpr);
all required metrics and QfO tables rechecked. R562 reconstructs
candidate+membership reach with a bipartite graph from CLI products
and verifies precision, recall and F1 separately via rational
contingencies, not the R560b graph labels. Maximum disagreement
1.11e-16. 716 research tests passed, 4 warnings.

    python tree_transfer.py D R516c-D  # ob and three
    python other_reports.py R516c allocation changes scores --datasets ob three
    python substrate_limits.py D R560b-D
    python other_reports.py R560b bounds counterfactual
    python substrate_report.py
    python limit_check.py D R562-D
    python other_reports.py R562 check

Grant every eligible positive inside the connected union of current
candidate families and final memberships, losing no previous true
pair. Reachable raw misses OB 1480/16842, VGNC 477/1817, Swiss
119/987, TreeFam-A 3256/22186, Three 41/991. Indirect reach adds
zero over candidate reach. Keeping existing FP, five-way F1 at most
.84973947. Erasing all FP raises it to .86533374, still below the
.868965 comparator. This is an oracle, not a method. It ignores
transitivity, conflicts and coupling; endpoint weighting and
smoothing still apply. Minimum new true pairs OUTSIDE even this
region needed for individual targets: TreeFam-A 2054 (1515 with
all old errors removed), Three 250. This explicitly does not bound
changes to candidate formation. Adding pre-refinement links or the
calibrated graph to closure gives .890458 and .920470 respectively
under the same unrealistically perfect add-only assumption. Even
the latter falls short of .95 on Three. Actual OF3 family/tree
control + OH guide and guarded reconciliation .858489 with four
precision losses and a Swiss F1 loss (R561_swaps); diagnosis only,
not a plausible drop-in or a scored method. No independent labels
used to choose these diagnostic scenarios.

### 2026-12-26 23:39 UTC. R563..566: ambiguous roots and hidden loss

R562 demonstrates that errors within current families alone cannot
explain the comparator gap. R544 and R557 generate additional
broad multi-copy HMM contexts. Existing analyses (including R247,
R389 and R546) use specific reconciliation or rooting choices.
Try a qualitatively different approximation to probabilistic
orthology (motivation: [Arvestad et al. 2003](https://pubmed.ncbi.nlm.nih.gov/12855432/)).
Not their continuous birth-death method or a calibrated posterior.
Can speciation survive uncertainty about both the root edge and
the number of unobserved daughter lineages? No reference input.
Use all available binary gene topologies without branch lengths;
abstain on multifurcations rather than make up a resolution.
Use the frozen binary guide, condition on the MRCA of sampled taxa.

For a retained lineage entering a species stem, duplicate with
probability d, leaving two independent retained lineages on the
same stem (sum both child orders). Otherwise a terminal taxon
emits a leaf. At a split let daughter absence weight l independently,
conditioned on retaining at least one daughter. Thus given no
duplication, a bifurcation has weight (1-l)/(1+l) and a single
descent l/(1+l) per side. Sum across all ancestral states, all
orientations and all unrooted gene edges as possible root positions;
exchangeable tip labeling within each species is a constant. Compute
marginal speciation mass at the LCA of each leaf pair. This is a
deliberately simplified conditional model, not identification of
biological rates. In particular no ILS or topology uncertainty.
Contrast low turnover d=.02,l=.10 with high d=.15,l=.35 and take
the MINIMUM, not a fit to the benchmark. R563 must agree with an
independent exhaustive-root computation, no invalid probabilities,
unit event mass for every pair and exact exclusion of within-species
predictions (up to floating point). R564a/b apply unchanged on
R544 and R557. R565 estimate ceiling and raw membership and native
consequences of adding links at .50, .90 and .99; all old calls
protected. If combined optimistic gain cannot reach .002 do not
advance. Any further corroboration must be locked before scoring.
Original R169 conditions apply. These trees cost additional alignments
and must ultimately justify that work. No changes to the CLI, independent
data or publication. 435 GiB free; estimated <6 GiB for compact scores.

### 23:47 UTC R563 verified; R566..569 preregistration

31 engine checks and 4 driver + bound checks passed. Explicit
enumeration includes all displacement paths, daughter orders and
gene roots for 9 small trees x two regimes. Pair values agree,
unresolved trees abstain, complete taxon and token maps required.
The .99 arm is an informative null. For each speciation emitting
daughter subtrees, an admissible alternative has one duplication
plus two one-sided descents at that same vertex. Their weight ratio
is 2 d (1-d) l^2 / (1-l^2). The injection implies an upper bound
of 1/(1+ratio) for speciation mass, <.99 at high turnover, tested
analytically and numerically. Keep R565's .99 as a negative control,
not a live suggestion. R565 OB and Three combined raw .90 gains
215/14201 and 41/0 TP/FP; never close unsupported links as a method.
QfO results pending. 1024/1181 OB and 999/1986 Three core trees
resolved. Pilot R544b OB/QfO/Three and R557a Three/QfO: 315/315
multifurcations were all terminal exact sequence duplicates, checked
against tree inputs only. R567a/b: run original binary inference plus
collapse a polytomy iff all its children are terminal exact copies from
one taxon. Keep no arbitrary resolution of different taxa or sequences.
Assume the duplicated observations share one placement, not a biological
claim. Condition root outside that bundle, expand external links to all
copies, never create same-taxon links. R568 require byte-equivalent
binary-only subset and nondecreasing opportunities, separate from R565.

R566/R569 (before QfO scores). If across core and giant at .5 the
optimistic mean is >=.002 above R135, test both .50 and .90 for:
within old group only; all; within or both sources have all their
old native pairs supported by the working model at .50 (empty allowed);
within or each gene of each involved source has at least one proposed
link to that other source (complete two-way coverage). Corroborate
each new link with (i) none, (ii) at least one strong HMM leader,
(iii) both strong leaders, (iv) other guarded tree call, (v) other
guarded call and at least one strong leader. Count coverage AFTER
corroboration. 40 global settings, including liberal controls, no
domain cherry picking. Require nonempty extension before R569.
Treat as screens, not proof of coherent native pair sets. Any result
passing R169 must still pass compatibility, cost and transfer tests.
Estimated <6 GiB for second arm with 435 GiB available, existing
binary evidence to be reused unchanged. Do not promote on projections.

### 2026-12-26 23:55 UTC. Binary and terminal-observation tests

758 research tests, 4 warnings. R544c 6,644 complement trees
complete: 1,138 OrthoBench, 1,938 Three, 3,568 QfO. QfO alone
43,872 CPU s or 4,834 elapsed seconds, shared, diagnostics only.
R545 is checking all tree choices before eligibility. R564/565
and R567/568 verified on OB and Three, queued for QfO. Identical
terminal copies can recover 975/987 unresolved Three core trees but
only 62/157 on OB. Both domains, .90 raw projections: 95 additional
true Three pairs without extra BUSCO mistakes; 255 additional OB
and 3,640 new OB false calls compared with binary projections.
Projected upper bounds are not predictions. No rule selected.

    python -m pytest -q test_event_margins.py test_context_margins.py test_margin*.py test_screen_margins.py
    python context_margins.py D R564a-D core
    python context_margins.py D R564b-D giant
    python margin_capacity.py D R565-D
    python margin_duplicates.py D R567a-D core
    python margin_duplicates.py D R567b-D giant
    python margin_extended.py D R568-D
    # after verified and sufficiently large opportunities only
    python screen_margins.py D R566-D R565
    python screen_margins.py D R569-D R568

### 23:57 UTC R570..574. Taxon influence on constrained HMM grouping

The best *unconstrained mean* through R513, R0181 single_overlap,
has .839224 Phy but minimum dP -.013056 vs R135. Its endpoint vector
does not describe a safe improvement. It also predates R138. Can a
frozen set of intact source groups safely admit additional HMM links
that are stable to deliberate changes in evidence from any individual
taxon? This is not resampling a reference, nor R162 omission of scored
labels, R269 local paths, R248 column resampling, or R352 guide
stability. A single changed species can reverse priority, block
transitive joins or create new ones throughout the constrained
agglomeration. Hold present groups and their taxon masks fixed;
permit no gene, membership or native pair loss and no joining of
parts of disrupted old families. No production exceptions by dataset.

R570: recover both R0180 and R0181 single_overlap (including full
scoring of original control and opportunity on the current partition)
from hashed sparse nominations. Cap 100 Seq, 200 Phy. Project original
evidence, including the R011 rank-one supplementary search, to whole
intact R135 sources disjoint in taxa. Measure perfect optimistic
opportunity in both projections before perturbations. Do not assume
the missing taxon matrix has the same cost as R138; include upstream
requirements if an arm advances. If >=.002 gain in the optimistic
rank-one projection, proceed with R571. Estimate <2 GiB total with
431+ GiB currently available. No novel alignment or external engine.

R571: recompute the complete group priority and constrained fusion
after setting all votes involving one taxon to zero or twice their
weight (two sensitivity panels). Use the complete algorithm once per
taxon per mode, not gene-wise scores. Deterministic pair and tie
order, sum in the same sequence as the complete arms including zeros.
Require the unperturbed projection to match the original reduction.
R572: characterize the loss budget after intersecting partitions.
R573/574: Seq/Phy respectively; if scope exists, use intersection
of full with none, deletions, doublings, or both, with/without
intersection with R0180 (primary-only nominations); require no other
support, incident reciprocal support per source, or incident reciprocal
support with a 15% margin per source. Veto whole new components, not
individual calls. Twenty-four settings per mode. Include all controls,
rescore new native pair closures between these disjoint whole sources
only, and keep previous within-source decisions. Require >=.002 F1
gain on average and no F1 or precision loss per endpoint (R169),
inspect every negative change, then cost and transfer. No independent
outcome data for selection.

### 2026-12-27 00:05 UTC. Perturbation results and independent cost controls

R570 failed 109128..30 before any score: R018*_scores has run,
not dataset. SHA a1d5e588d3a7b6fd5ff23936829fbb699c615a6e891c0f39e4e316954057af5f.
R570b 109131..33 schema fixture; checked every original field against
per-dataset files, independently enumerated calls, memberships and all
20 P/R/F/count vectors unchanged. R0181 gave .013765 and .017254
upper mean gain on Seq and Phy sides of R135. R571 109134..6:
408 re-fusions. QfO 2,037,868 proposed Phy additions; mean lost 122,596
(zero), 149,880 (double), gained 92,876 / 148,675. This is variation
among alternative proposals, not sensitivity of actual submitted tools.

R572 109137..9 controls recovered exactly. R573/574 109140..5.
Seq six of 24 meet R169, Phy zero. Phy full now .83986 (+.01576,
rank 4.4) but dP losses .00756/.00065/.01116 on OB/VGNC/TreeFam-A.
Even deletion-stable plus primary agreement gives -0.0000434 VGNC
(61/1) and -.001184 TF (380/44). No Phy promotion. Lock R573
drop.primary.all on Seq, largest mean, .7548112363 (+.00358855)
rank 7.0. Adds 179/0 Three, 70/2 VGNC, 135/0 TreeFam-A.
OB/Swiss no TP change. R008 QfO top-four search cost 72338 CPU s;
using rank one would not necessarily decrease seed search cost.
Neither point gains nor simulated performance can waive cost checks.

    python taxon_influence.py D R570b-D
    python other_reports.py R570b replay capacity
    python perturb_grouping.py D R571-D
    python partition_influence.py D R572-D
    python screen_influence.py D R573-D seq
    python screen_influence.py D R574-D phy

R575: expose ONLY the R573 winner on the 105 existing R034/R102
training/validation histories; no peeking at confirmation. Replay
primary plus exactly top-one R008, require R133 controls exactly,
count changed pair calls and summed search work. If no effects,
only justify a larger heterogeneous stress test if cost credible.
Separate gates on each of the 14 stage x condition cells: mean
precision, recall and F1 each >= R138, no case dF1 below -.005;
inspect point losses, require activity in both stages.

R576: repeat perturbations on primary HMM votes alone and on
primary plus the R138-available R053 targeted HMM search (no extra
general search). Reproduce R570b primary-only votes & labels.
R577 Seq R578 Phy, identical four perturbations and three contact
guards; intersect with primary where nonredundant (36 per mode).
R169 unchanged. If qualified, take the greatest mean in each mode,
ties by less search then fewer perturbations then lexical. Assess
R579 on the exposed cases above with the same R575 guards (only
eligible phylogenies and report incomplete denominator). No hidden
labels used for selection; any qualified rule still requires new
histories, transfer, cost verification, exact CLI and review. <3 GiB
additional compared with 432 GiB free.

### 2026-12-27 00:12 UTC. R575-8 results and R580-2 gates

R575 109155 verifies all 105 R133 exposed controls; R573
drop.primary.all adds 461 true, no false calls, activity 4/70
development and 5/35 old validation. Importantly R008-style
search tested 545401 pairs in 30.23 CPU s but added ZERO new
significant hits on these small histories. The apparent benefit
on this panel is grouping, not evidence of rank-one transfer.
R576 primary-only reconstructed all old votes and both R570b
partitions across all three inputs; R577/578 preserve original
controls. R577 18/36 point gates, 14/36 effect, lock
targeted.drop.only.all mean .75410978 (+.002887, rank 7.2).
135/0 Three, 74/2 VGNC, 127/1 TreeFam-A, no OB or Swiss delta.
R578 0/36 Phy clear point gates. R579 109156 Seq only.
R575 and R579 use same stage conditions, no substitution by outcome.

R580: apply each surviving locked Seq rule to R265 and R316,
24+40 taxa x 10 history pairs (turnover and divergent turnover).
These are development-exposed due to prior use, NOT independent
evidence. Preserve every baseline call, labels and CLI output,
measure new candidates, novel significant HMM scores, actual
sum of extra computation. Verify every baseline using retained
receipts, unmodified inputs, same replay, and the independent
partition scorer. R581 independent readback: require mean dP,
dR and dF >=0 per size x condition, no dF<-.005 history, activity
in >=2 seeds per size; inspect individual losses and paired 20k
seed intervals (61125). Never regard a no-op as validation.
If either passes also require R582 resource and empirical tests
on a different organism group. R582 assess R573 cost separately:
use ten equal-count bins of target residue size in each real
input, take the upper median target in each and 1/32 of queries
(stratified deterministic index from all proteomes, constant
stride 32), score top-one with full target postings, require
exact top-one identity vs R008 and scale variable work as a
coarse CPU estimate, not official timing. Avoid another full input
search until economically justified. Test targeted/no-new-search
candidate independently of rank-one feasibility. No new runs on
final panels. Estimated <2 GiB additional; 430 GiB free.

### 2026-12-27 00:23 UTC. R545-6, 553-4 and 564a/567a closed; R575-82

6783/6783 accepted contexts R545 both rootings. R546: 10/126
nondecreasing, 0 substantial (best .8247439; unrestricted .8349899
decreases precision on OB/VGNC/TreeFam). R553 atom/source optimistic
dMeans .008054/.007896 did justify R554 109158..60 (QfO OB Three);
58/132 pass point gates but best dMean .0001567601; unrestricted
.83128675 decreases P on the same endpoints. Reject both. R564a
5,298/6,783 resolved. R567a recovered 1,041 with homogeneous copies.
Await R557b complementary large contexts.

R579 109156 cached nomination 715/0 TP/FP in 17/105. R580 109157,
109161..3 and R581 109164 fresh inference of both locked rules on
40 exposed control runs, 80 independent partition checks, no
existing pairs lost; see cases, verified, intervals, decision.
First unit fixture used obsolete project_cpu field; switched to
projection_cpu before running review. 24/40 divergent turnover
cheap rule dR .02388/.00919 with dP .00673/.00476 but 40 ordinary
dP -.0001643435 [-.0007158, .0003123] 909 TP and 878 FP (active
3/10). Rank1 dP -.00010929 [-.000664, .000336], 535 TP/462 FP
(active 2/10). Rejected even though uncertainty includes zero.
No transfer to unexposed panels. R583 addresses overlap with R472
by comparing actual paired predictions, not totals, and ancestry
within proposed joins; no reselection. Preserve even weak evidence.

R582 109165..7 (OB Three QfO), four threads. Projection using
top1 in R008: all 184,801 significant hits identical in ID order,
rank, score, seed support of 523,542 candidates. Projected CPU
+49.0%, +55.8%, +31.3% of R145/146/144 Seq, respectively. Most
cost is priority ranking, not scoring. Descriptive CPU estimates
with single target per bin; not timing trials or precise bounds.
Rank1 cannot be justified over R576 using cached results. 783
research tests passed on frozen01. No public or manuscript edits.

    python influence_transfer.py R580-pI I    # I=0..3
    python influence_review.py R581-dev
    python rank_cost.py DS R582-DS           # head35/new
    python other_reports.py R580 cases --datasets p0 p1 p2 p3
    python other_reports.py R581 verified intervals decision --datasets dev
    python other_reports.py R582 blocks estimate

### 00:28 UTC. R557b and R583; R584..589 before scoring

R557b 109102/3 all 485 QfO and 25 OB complementary tree jobs
finished (33,624.33 QfO CPU seconds). R558 checking all decisions.
R583 109168 (influence_errors.py R583-audit). The 878 errors are
the SAME pairs in R472 and R580 cheap. All 941 R580 rank1 errors
are in the 1,397 cheap errors. All 1,397 are within-locus; in 40
taxa ordinary the pure error join (8 x 52 genes) adds 416 FP,
and the other (22 x 24) 66 TP/462 FP. Every active R580 join also
contains a multicopy taxon including all 20,147 TP in cheap; a
blanket one-copy filter is not meaningful transfer. Mechanism:
disjoint taxon sets do not certify post-speciation duplication.
Agreement of methods is not independent evidence.

R584. Test a graph certificate of recent duplication. If all
copies in a taxon are true co-orthologs of external partners,
their coalescence should be shallower than that split. Try a
maximin path inside each source at the cross-affinity boundary,
not one preferred anchor (cf R023/R059) and not crossing quartets
(R262). HMM similarity is not a molecular clock: treat this proxy
as falsifiable, not as proof. Keep full original membership and
calls and only admit entire proposed unions. No thresholds from
R583. No new searches, use primary and targeted hits. Check IDs,
cached controls and all score deltas. Each proposed whole union
must have external evidence incident to each source. Require every
same-taxon set to be internally connected with positive similarity
at least the larger incident external maximum (local gene or
global source); direct edges within same taxon or paths via other
taxa of the source, with min or max of directional scores (absent
is zero), crossed with requiring or not requiring each repeated
species to have at least one outside affinity. Include unguarded
and one-copy controls. Apply to full.only, drop.only, both.only
R576 targeted, no relaxed eligibility. Exact priority ties pass.
Total 54 policies incl controls per mode R585 Seq, R586 Phy.
Verify the unguarded identities vs R577/8. R169 gates; nominate
at most one new certificate per mode: best passing mean, then
greatest primary mean, then lexical. No picking a second option.
R587 check locked choices on exposed R034/R102. R588 if Seq
passes, use the same R580 exposed stress protocol plus exact
R581 guards as known-error checks only. If Phy passes reserve a
new multi-taxon paired challenge before testing transfer.
R589 independent verification only after all prior gates pass;
hold out seeds 73261501..10, 73261601..05 as before. Do not
modify R138 or R540. Estimated <0.5 GiB extra on 429 GiB free.

### 00:40 UTC. Tree families, marginal projections, R584-588, next hypothesis

R558 109104..6: paired replay on all 49/23/509 regions (OB, Three,
QfO). Actual QfO 42,334.52 summed family s vs 42,532.67 pilot
projection, GNU time 35,598.55 CPU s. R559 109107..9: 8/42 pass,
best .82437451. R564b 474/581 resolved, R567b 35 more collapsed.
R565 109116..18 and R568 109125..7 combined .5 ceilings
+.00560332 and +.00760339; R568 adds scored opportunity on OB
and Three, not the QfO labels. Thus R566 and R569 triggered.
R566 109179..81 and R569 109182..4: both 2/40 meet point gates;
best .82419139 and .82436323, below .002. Unrestricted winners
.82624521/.82742428 lose P on OB/VGNC/TreeFam-A. The marginal
weights are discrete support, not calibrated posterior confidence.
No default, no port.

R584 109169..171: 7 tests incl independent scipy connected
components for random score ties and intermediate reachability,
native/fallback match. 33.72 CPU s QfO incl setup. R585 109172..4:
36/54 meet point gates, 12 substantial incl controls. R586
109175..7 0/54 Phy. All controls exact. Top eligible noncontrol
Seq drop.local.path.either.any .7540381157, +.0028154316. R587
109178: 715TP, 0 FP (17/105 active) including exposed training
and validation. R588 109185 fresh enumeration vs fixed challenge:
no effect on additions in ANY stratum compared to R580 cheap;
all 878 erroneous pairs remain in 40 ordinary. R588_decision reject.
Do not try next-best guard on these histories. R589 not triggered.

    python influence_errors.py R583-audit
    python copy_coalescence.py D R584-D
    python screen_coalescence.py D R585-D seq
    python screen_coalescence.py D R586-D phy
    python -c "from followup import report; report('R585',['ob','three','qfo'],'seq')"
    python followup.py R586
    python simulate_coalescence.py R587-dev
    python transfer_coalescence.py R588-dev
    python screen_margins.py D R566-D R565
    python screen_margins.py D R569-D R568

Use frozen01; D=ob,three,qfo. Collect as in other_reports.py:
R583 joins paired --datasets audit; R584 census; R587 cases strata
and R588 decision cases intervals --datasets dev. All research
screens remain exploratory. Preserve the control and all failures.

### 00:42 UTC. R590-593. Cross-component cograph insertion

Motivation: 9.2M old calls satisfy no induced P4 (R548). R552
considered conflicts and single/all disjoint sibling changes WITHIN
old groups. R553/4 require occupied whole units to remain consistent
in new contexts. R566/569 permit new non-uniform contacts without
requiring the abstract relation to be a cograph. None adequately
handle a copy inherited by one side of a split but absent elsewhere.
Try moving a whole guest into a *subset* of a host across old
components. New contacts may join old groups but must be explained
by wider HMM-derived trees. Retain every old pair and co-membership.
No induced P4 is necessary, not sufficient for the correct history
or agreement with the inferred species tree. See
https://pmc.ncbi.nlm.nih.gov/articles/PMC4343152/ and for the
general insertion characterization https://arxiv.org/abs/2001.07765.
Here maximize the number of *allowed* incident edges by deletion
from a proposal, not by adding unsupported edges.

R590. For each host A and guest B, only vertices in A with
positive support toward ALL of B can form a new neighborhood S.
A and B are separate R135 native connected components. Since
substituting a cograph for one vertex preserves absence of induced
P4 (any induced P4 using >=2 guest vertices would have a nontrivial
module unless wholly in B), solve for one new vertex. At a disjoint
union node: choose the union of all fully eligible children OR the
best admissible subset in just one child. Two touched children
and a partial child would give a P4 via an edge from the touched
to untouched part of that connected child. At a join take the
complement argument: all fully eligible children can be included,
and one partial child only if all others are complete. Stable tie
break, compare to exhaustive insertion. Permit disjoint orientation
competition only, no two edges touching same component at deployment.

R591. Compute all directed nominations independent of labels, by
support: alternative guarded call (R544b/c + R557a/b), R568 minimum
weight >=.5, >=.9, and guarded intersected with these two. Check
every positive is across species, not old. Mark old HMM leaders,
prior retention in auxiliary signal and coverage. Resources and
new evidence, not an insertion into production. R592 quantify raw
opportunity per signal, TP-only ceiling ignoring conflicts and added
FP (indirect membership reach allowed), full-rectangle contrast and
evidence cost. R593 only if >=.002 capacity. Precommit in that
case: support in {none, >=1 leader anywhere, >=1 on every added
pair, both endpoints on every pair}, occupancy in {any, all guest
and host old calls retained by the auxiliary signal}, allocation
in {unique undirected partner, greedy disjoint by supported fraction,
then product size, then stable IDs}. Prefer direction with most
contacts within eligible reciprocal nominations; size cap 250
per merged group, reject duplicate-using atoms and never omit an
already selected edge. Recheck P4 and integrity of every modified
group per arm. 5x4x2x2 global cells, R169 gates, cost and independent
validation still required, no reference input. 429 GiB free; plan
<3 GiB. R138, timing, release and held-outs untouched.

### 00:50 UTC. R590..3 outcome; archived direct-evidence contrast

R590 passes enumeration of every labelled graph on 1..5 vertices
and each supported neighborhood of each cograph (independent
P4-by-degrees enumeration including all possible subsets), substitution
of the 3-gene star on 4-vertex cographs, 230 nonadjacent bit positions
in a clique data structure (selected 0, 129, 229). R591 109190..2
five nomination rosters with 1,268,726 guarded QfO directions,
137,124 partial. R592 109193..5. Guarded peak dMean +.0191343,
rectangles +.0132605, partial +.00647982; overlapping relaxed
opportunities, not achievable scores. Partial additions include
956 TP/83 FP TreeFam-A and 42 TP/10 FP SwissTrees. R593
109196..8 with independently validated P4-free proposals in
every changed final root, all 80 policies complete; 16/80
nondecreasing, best .82419342 (+.0000895). Highest unguarded
mean .82654907 loses precision on OB and all three QfO tests.
No change. Tentative downstream structural constraints are
insufficient to identify true cross-partition relationships.

    python insertion_offers.py D R591-D
    python other_reports.py R591 census
    python insertion_capacity.py D R592-D
    python other_reports.py R592 capacity
    python insertion_screen.py D R593-D
    python followup.py R593

R594..6. Existing paired competitor diagnostics distinguish direct
and indirect losses but do not ask how often the omitted direct
links are reported by an independent local search under the same
input and restricted result counts. Verify the existing DIAMOND
2.1.11 very-sensitive comparator (September all-hit checkpoints,
NOT the internal hit stream of OF3). Use both directions on exactly
the existing R003/R005 truth-probe universe OB/QfO. Check input
hashes, genes, lengths, taxa, emitted hits. Compare (i) HMM actual
E<1e-4 (R003), (ii) same HMM forced over probes, (iii) DIAMOND
all reported E<=1e-4, (iv) its first 100 ranked raw by query and
target species, (v) equal maximum emitted count per query and
target taxon as the actual HMM, descending raw and lexical target
ID, with ties checked; characterize depletion when no budget exists.
No claim of equal calibration or workload. Independently verify
top100 from archived numeric variant. Only use archives to describe
already finished predictions. Link unambiguously to complete R330
pair accounting and R005 stage failures. Do not replace our search
or use this comparator's results at inference. Three has no such
control; retain the independent in-method observations. 427 GiB
free; <0.25 GiB new data. Continue R179, R541, R542 unchanged.

### 00:57 UTC R594 and R595. Is primary ranking still limiting?

R594 109199..200 OB/QfO, file and source validation, all 12/78
inputs exact. Same names and lengths; owner numbers differ but
partitions and owners by name identical. 100,099,147/593,510,904
DIAMOND rows vs 18,486,508/90,687,327 primary HMM rows. Do not
equate statistical calibration or E-value conventions. Predeclared
direction probes 78,484/227,870 of which 66,170/211,850 DIAMOND hits;
all probes agree on identity, raw scores, lexical ties and species
counts vs archived top100 (66,169/211,722). DIAMOND here is a
separate control, not asserted to be OF3's native search.

R595 109201..2 exact R330 and R005 cross-tabs. Among full OF3-only
reference positives OB 9615 (1006 within species), VGNC 1487,
Swiss 469 and TreeFam-A 9557, primary direct HMM hits 1467/1127/
90/4387 and counterfactual forced HMM pass in >=1 direction
7491/1464/412/9175. DIAMOND all at 8642/1486/397/9478, same
top100 here; at each actual HMM emitted-count cap 4219/1406/186/
7598. This is an asymmetric sensitivity diagnostic, NOT evidence
of better methods, equal search budget or independent errors.
Counts with at least one passing HMM direction ranked 101..5000
and neither emitted: 2797/335/170/4189. Independent of whether
recoverable by any particular classifier. Many already connected.

    python search_contrast.py D R594-D
    python other_reports.py R594 bindings --datasets ob qfo
    python residual_search.py D R595-D
    python other_reports.py R595 joint loss --datasets ob qfo

R596. Estimate support and reach among these misses by existing
R053 (targeted), R008 (global top four), R185 (spaced targeted)
and any 2-hop path through a significant unmodified HMM hit in
either direction on each leg. Include Three where only HMM and
OF3, not the DIAMOND control, apply. Separate via external taxa.
Propose new pairs for HMM scoring in R597 if additional *direct*
reach includes >=100 Phy misses in one benchmark, not necessarily
OF3-specific. The inferred result cannot be defined by paths;
require actual HMM significance with unchanged full search space,
checking retained scores and no benchmark-specific nominations.
Do not use any comparative search or labels in the candidate code.
R596 <0.5 GiB, 427 GiB free.

### 01:03 UTC. R597..9 prospective: relay discovery, not assignment

R596 preliminary OB includes 1634 cross-species OF3-only missed
pairs with HMM reach via a shared gene even after all three prior
channels. R597 predeclare reference-blind proposal via the primary
significant-HMM graph (maximum of either direction). Keep up to two
strongest neighbors per other or own taxon for both steps, retain
first 24 as intermediates. Aggregate two-hop bottleneck scores to
new cross-species targets without either direct hit: strongest +
0.25 x sum (one best leg alone is informative; repeated paths
increase support; no independence assumption). One best proposal
per species then up to eight per source, break equal scores by
smaller internal gene index. No group labels or benchmark/competing
information. Bound <=16 directed scores per gene on average, both
directions with unmodified frozen01 BLOSUM62 band 64, E<1e-4
full target taxon via verify_spaces.rescore. Quantify overlap
with R053 and ensure exact scores. R598 after scoring audit vs
R003 and R596 only, including marginal novel hits. R599 evaluate
placement into the first graph or new independent evidence for
recovery, with R169 conditions and transfer guards unchanged.
427 GiB free; estimate <3 GiB additional across all three.
Preserve R179, R541..2 and reserve >=180 GiB.

R596 109203..5 complete. OF3-only misses with passing probe but
no primary or targeted hit in either direction AND a common HMM
neighbor and cross-taxon eligible: OB 2583, VGNC 214, SwissTrees
136, TreeFam-A 4186, Three 174. After excluding R008 and R185
research hits too: 1634/0/27/1150/38. R597 trigger met. These
are diagnostic opportunities, not a prediction or expected gain.

    python relay_capacity.py D R596-D
    python other_reports.py R596 support

820 research tests passed before R597 implementation.

### 01:08 UTC. R599a/b replay at first graph

Ablate all significant proposed directions (a) and a more
conservative subset where both proteins independently nominate
each other AND both directions pass (b). Append at the end of
the immutable primary hits in increasing (source, target) order.
Restore the exact R001/e5c44d89 production pipeline from RBNH
through four Leiden passes, singleton placement, profiles,
refinement and candidate expansion (R017 control); no R053
in that pipeline yet. Compare with unmodified Seq on five
datasets, plus pre-refine and candidate grouping only (neither
is a prediction or scored as native Phy). Record TP/FP turnover.
Subject to R597/8 checks. Advance to full recovery on changed
partitions if point P/F nondecreasing versus e5c on each endpoint,
or if mean Seq F improves >=.002 with <.005 worst P loss (research
only; NO relaxation of R169 acceptance). Otherwise test ablated
scores as an incremental channel in the approved R138 partition.
426 GiB free. Two additional replays <2 GiB.

### 01:11 UTC R597 outcomes; plan R600..602

R597 OB/Three/QfO 109206..8. 2.33/3.44/9.46M directions scored,
1.76/2.13/6.61M significant; R053 overlap all exactly matched
(10,619/22,015/73,324). QfO 597.85 CPU s, 282.53 s wall with 10
physical cores; diagnostic costs only. 109220..2 R598 audit.
R599a 109211..3 and R599b 109214..6 replay started concurrently
with R598; condition all downstream interpretation on R598 success.

R600..602 test full vs mutual relay after the existing R138 result
even if first graph disturbed. Append only extra significant
directions to primary + R053 as in R576. Restore two modes, intact
groups only, fixed R576 nominations and whole replays under
drop/boost/paired/none. Three existing vetoes all, reciprocal,
reciprocal margin .15; compare all permitted vs only components
with at least one direct new winning nomination inside each join.
No retuning of parameters. 48 global cells per mode. R169 plus
no promotion via repeating the failed R577/8 policies: require
>=.002 benefit from inclusion of R597 over matching targeted
control for all-source cells; novel-only has no joins without
R597 so compare with R135. Require all previously exposed turnover
challenges before any new independent validation. 425 GiB free,
estimate <2 GiB.

### 01:15 UTC R598 and R603..6 design

R598 verifies scores of every overlapping R003 direction and
R011, R053 and R185 significant hit, including 3,363,104 QfO
directions in their union. Of the Phy misses (OF3-only plus
neither) with new significant direct support after R053:
OB 887, VGNC 109, Swiss 70, TreeFam-A 1511, Three 149. Outside
original candidate families 686/88/59/1012/134. R599 OB
early insertion degrades Seq precision by .1330 or .0691,
so neither replay can meet the advance criteria. Finish both.

R603..606. Does a global sparse species-guide traversal of
unrestricted HMM evidence produce better alternatives than
nominations inside existing families? R401 used a dense local
matrix only on isolated genes in pre-refinement parents <=1000
genes. That excludes all inter-parent contacts along with
competition from older copies. Implement a sparse global version
of BOTH affinities (peak and minimum of per-side mean best, zero
for uncovered members), ignore unresolved multifurcations and
same-taxon pairs. Rank reciprocal best clades with strict 1e-12
relative gap, one gene per species; never nominate by reference.
R603 reproduce dense inference on random inputs; R604 require
agreement on the full R401 domain, lineage, gap/floor, affinity
and keys (double tolerance 1e-12). R605a/b unrestricted full
proteomes: primary + R053 and same with R597 full extra; inferred
R138 species guide (not available for Seq). No edge from the
control DIAMOND search. R606 quantify F1/precision/gross recall
change for unrestricted lineage as an auxiliary model versus
the current native calls, residual potential, intersections
with candidate and root partitions, direct vs indirect winners.
Preserve prior work and use R169 gates. 423 GiB free; estimate
<4 GiB for sparse assignments. R179 C11 active.

### 01:18 UTC. Policy lock and sparse check

R600 109224..6 full/mutual verified; R601 109229..31 16/48
Seq point passes; R602 109232..4 0/48 Phy. R607 fix the highest
eligible mean against R135 and >=.002 ablation gain before ANY new
stress tests: mutual.boost.only.reciprocal.new, dMean +.005486234,
.756708918 rank 6.8. Full direction pack used to propose; both
directions significant AND mutually nominated before R053 overlap
removed; require a new winning direct contact inside each retained
component, consensus with all double-taxon perturbations and
reciprocal incident partners of each source. No secondary selection.
Reproduce across 105 exposed Seq controls from R133. R608 test
24/40 paired histories if exposed guard holds, require activity
and no decline of mean P/R/F per stratum plus -.005 F1 individual
floor, no unexamined data yet. R604 (109236..8) exact keys and
lineages across all six local controls (462276 call instances);
max balanced absolute difference 3.11e-15. Proceed R605a/b.

### 01:24 UTC. R605/606 evidence; R607 results

R605a 109243..5 and b 109246..8. Sparse global hierarchy over
53,450,750 primary+targeted interspecific contacts, 56,905,828
including R597 (QfO). Peak ancestor calls rise 3167250 to
3549706, balanced 2524699 to 2924313; direct fraction increases.
R606 109251..3: maximum new TP if cherry-picked peak relay calls
182 OB /984 VGNC /41 Swiss /1834 TF /244 Three, of which
153/695/25/1301/214 outside previous candidate families. The
raw replacement model (auxiliary, not a new Phy variant)
loses many members on most tasks despite high precision.
Full retention and perfectly identified extra TP without
any FP would yield only .75347/.98202/.84583/.68577/.94648.
R607 109250 passed 14/14, active 19/105, 1369 TP 2 FP both in
divergent_turnover 20261108 (+108 TP and positive dP).
R608 paired challenge running, 109254.

R609. Use unrestricted inference to protect source joins rather
than replace established relations. Evaluate peak and balanced
relations from both R605 channels, plus their within-channel
agreement. Require nonoverlapping taxa of intact sources for
every join; only assign explicit supported pairs across them.
Global sensitivity: source intact within a lineage, strict
majority on each side, any member, or any single-copy source;
gap .10 at this node, path minimum .10, or unfiltered. For
agreement require both measures. Sort by floor, local gap, then
score, numeric pair. Do not change any native pairs inside prior
groups. 72 cells. R169 and previous transfer rules. <1 GiB new,
411 GiB free; R597..608 together <2 GiB so far.

### 01:27 UTC. R608 and R609

R608 109254 four strata pass 20k paired bootstrap point checks,
active 28/40. Ordinary 40-taxon dP +.000039 [-.000252,+.000349],
not established as positive: 73262509 loses .000895 P and
.000101 F1. All 416 FP and 219 TP of this seed already seen in
R580, verified by direct intersection. R583_joins shows 416 =
8 by 52 genes of a single earlier cross-copy component and 219
from 3 by 73 elsewhere. Preserve results. R609 109261..3 none
of 72 reaches gates, maximum .832679 loses P on OB, VGNC and
TreeFam-A plus worse F on at least one endpoint.

R610. Single YGOB assessment of locked R607 policy only. Use
R141 native prior restored and verified against R275, R158,
current R423 scorer including 20,000 paired resamples.
Do not retune. Require P preserved, R/F positive. R611
partition all R608 changes into locus-level origins and losses,
including 73262509. Check runtime vs R138 by component if
advancing or a material cost. 401 GiB free, <1 GiB additional.

### 01:29 UTC. Execution scheduling note, before release launch

The R179 timing panel is strictly sequential through 108115. C11
took 624 s (4736.5 CPU s) with 32 cores, vs 280..347 s earlier
at 3894..4706 CPU s: effective 7.59 occupied cores, so sequential
verification of all datasets at this load may exceed 24 h. Full
release recheck cost estimated ~756k CPU s; 401 GiB free. For
R541 **correctness only**, split the pending chain into
C->D (QfO) and A->B->E->F->G->H (OB, Three, YGOB), both
afterok:108115, separate pinned 32 physical cores and 128 GiB
per Slurm task as available. Same files, builds, commands,
and validation receipts; no change to the frozen plan, settings
or within-dataset order. Only adjust dependencies of 109033 and
109036. No pooling, speed comparison or runtime claims from these
checks regardless of elapsed times. R542 remains after both of its
corresponding jobs. No other workloads affected.

### 01:30 UTC. R610 transfer decision and R612

R610 109267. Lock survived; reject. R423 scorer identical to
R158 control. 427 TP, 708 FP, 43 joins. P -.0006708202
[-.00084776,-.00050497], R +.00071514 [.00044779,.00101294],
F1 -.00010648 [-.00027269,.00006695] vs R141; unfavorable
at protected P. No reselection. R612 diagnose YGOB concentration
and recurrent errors in failed R423 and R610 assignments without
using gene labels for inference or tuning. No holdout use.
844 tests before R610; release dependencies confirmed as above.

R611 109268 independent enumeration of 518 altered components,
30 with errors. 34,863TP, 1,252/1,350 FP within original simulated
loci and 98 between. R612 109272 YGOB. Of 39 altered components
(43 joins), 22 correct-only, six mixed and 11 wrong-only, worst 325,
worst five 602 FP. 138 erroneous pairs also made by earlier R423.
Retain the archived predictions and full paired contrasts. No use of
YGOB to modify the method or choose alternatives.

Reproduction in the R138 frozen01 environment (D = ob three qfo;
Slurm, D-specific serial steps, dependencies in EXPERIMENTS):
    python relay_search.py D R597-D             # 10 cores
    python other_reports.py R597 census
    python relay_audit.py D R598-D
    python other_reports.py R598 overlap reach
    python relay_replay.py D R599a-D full       # e5c R017, 4 cores
    python relay_replay.py D R599b-D mutual     # e5c R017, 4 cores
    python relay_groups.py D R600-D
    python other_reports.py R600 census
    python relay_screen.py D R601-D seq
    python relay_screen.py D R602-D phy
    python -c 'from followup import report; report("R601",["ob","three","qfo"],"seq")'
    python followup.py R602
    python hierarchy_verify.py D R604-D
    python other_reports.py R604 identity
    python global_hierarchy.py D R605a-D standard
    python global_hierarchy.py D R605b-D relay
    python other_reports.py R605a inference
    python other_reports.py R605b inference
    python hierarchy_reach.py D R606-D
    python other_reports.py R606 capacity
    python relay_exposure.py R607-dev
    python other_reports.py R607 cases strata --datasets dev
    python relay_challenge.py R608-dev           # 2 cores
    python other_reports.py R608 decision cases intervals --datasets dev
    python hierarchy_join.py D R609-D
    python followup.py R609
    python relay_yeast.py R610-ygob              # 4 cores
    python other_reports.py R610 scores contrast --datasets ygob
    python relay_errors.py R611-audit
    python other_reports.py R611 joins summary --datasets audit
    python relay_pillars.py R612-ygob
    python other_reports.py R612 components summary --datasets ygob

### 01:34 UTC. Timing cost interpretation

R179 C completed all twelve 108103..114. Validate via 108115
before timing updates. R613 after audit: re-read all 18 successive
control/recovery pairs and use pre-existing stage clocks for a
descriptive decomposition into search, profiles, trees, clustering,
two recovery stages and remaining time. Check ratios over 1.10
including isolated replicates. No causal adjustment for contention.
Do NOT promote archive/runtime ratios to paired comparisons;
tabulate paired comparisons WITHIN the 36 archived R178b records
separately (by original blocks). Compute CPU, wall, RSS and
anonymous/task peaks, detect identity of original and recovery
scientific products at fixed configurations including C.
No new inference, no replacement of slow jobs.

### 01:37 UTC R179 completed; release launcher correction

Audit 108115 exit 0. 36/36 fresh commands validated. Exact
upstream search and edge identities across arms, gene trees,
species trees and alignments per size in Phy; all six 12p links
to the separate 8-core R145/142 controls exact. Run:
    python timing_statistics.py ABC
    python runtime_review.py

R613 median paired wall ratio Seq 4/8/12 1.1405/.9774/1.0598;
Phy 1.0680/.9495/.8160. Median paired CPU .976..1.065. Peak anon,
task and RSS median ratios all <=1.025; no single memory rise
over 10%. Five individual wall ratios over 1.10:
A4 Seq +14.63s includes +13.48 recovery, C4 Seq +31.69s includes
+10.6 recovery +21.7 search. Added stages median 12.68% of
4p Seq control. See R322/3 and R327: cold gather code materially
contributes, later replaced in c2672a68 (NOT used here).
B12 Seq +78.65s includes +46.83 recovery, +27.74 profiles.
C8 Seq +124.66s includes +93.99 primary search. A4 Phy +154.76s
includes +163.42 phylogeny. Only CPU ratio >1.10 is C8 Phy
+5255.07s including +4912.23 in unchanged phylogeny. Report
variation, not a speedup. R178b earlier matched OF3 vs e5c
Phy block ratios (OF/e5c) .920/1.366/1.031, Seq same-mode
7.879/3.780/3.399. Do not pair R179 with R178b.

Release checks: 109030 and 109033 never started inference:
an external /usr/bin/time process made the former's initial
sample have two processes, while the latter failed to get
fresh_cli's exclusive lock. R541A initial manifest/samples and
empty output preserved under production/failed_109030_R541A-ob-seq;
109033 only a log. No changed runner. Removed ONLY ten pending
unstarted descendants of these failed jobs, not other work.
Restored **strict sequential** A..H direct exec python launcher
(no /usr/bin/time) and fresh directories with identical plan,
CPU and memory. First R541A sample verified single, no escape.
    sbatch --hint=nomultithread --cpus-per-task=32 --mem=128G ...
      --wrap='exec env ... python -u <campaign>/fresh_cli.py D MODE RUN --receipt release01.json --freeze-sha 3b3f56cbefc1550a429d51b9dc00350baddb325aacd3cf9e0b070dd71e41f181'
Use regular audit jobs for release_check.py. Jobs 109279 AB
through 109290: A/B 109279/280, check 281; C/D 282/283 check 284;
E/F 285/286 check 287; G/H 288/289 check 290, all prefix 109.
All pending on the previous inference; check after each Phy.
No speed claims. Keep the exclusive lock intact.

### 01:38 UTC. Targeted small-panel follow-up

R614/615 separate engineering check of the lone R179 cell with
>10% median wall increase: ob4 Seq. Lock a three-way Latin square
of fresh 32-core,128 GiB runs, original e5c vs R138 vs complete
R540 at unchanged canonical settings. Same included stages and
monitor; one cell only (post hoc). Three consecutive blocks with
order balanced per arm. Compare timings by block (ratios), never
pool with R179. Require equality with R179 signatures per arm
and between R540 and R138. No claim about universal acceleration
or isolating just one change (also profile batching etc.). Schedule
only if feasible after ensuring priority to R541..2, estimate
<4 GiB and 15..35 minutes, 397 GiB free. R615 reproduction
audit. This is a diagnostic, not a selection experiment.

### 01:44 UTC: R599 completed and R614/615 scheduled

R599a/b QfO verified 109213 and 109216; no jobs missing.
Use other_reports.collect for diagnostic and then
screen_report.summarize (Seq vs e5c, not followup.report which
requires additional vs_selected fields and correctly did not
accept these earlier-stage measurements). Both fail. Means .711237
and .707699 vs .697506 original, but OB P -.13305/-.06907.
R599b VGNC F1 -.003974, Swiss -.003334, TreeFam +.011113,
Three +.069787 vs original. Profile expansion does not repair
the shift caused by adding these early. Do not deploy.

R614 lock bdf1f613a53471237807d4f762d9983d059b7fc037c20dfab7af4e3d0e52c53d.
Jobs {"R614A1-ob4-seq":109302,"R614A2-ob4-seq":109303,"R614A3-ob4-seq":109304,"R614B1-ob4-seq":109305,"R614B2-ob4-seq":109306,"R614B3-ob4-seq":109307,"R614C1-ob4-seq":109308,"R614C2-ob4-seq":109309,"R614C3-ob4-seq":109310}.
Use the R541 direct-exec pattern, start after 109290, all jobs
chained afterok. For the original use --freeze-sha <panel digest>
and no --receipt. R615 109311 after 109310, small_panel.py R615-ob4
<plan digest>. 397 GiB free at submission. Collect R615 only after
all nine verified. No edits to frozen code/inference or R179 protocol.

### 2026-12-27 01:49 UTC. R616/617: synchronize partial species matches

R597 demonstrates missed direct evidence. Simply injecting it before
the first partition (R599) or adding weak joins at the end (R601)
did not protect precision. R525 puts 13,736 missing TreeFam-A TP in
one alternative substrate, but co-assignment would add 14,127 FP.
Test a different model: reconcile competing partial bijections for
every species pair by composing them across *all* distinct third
species, synchronously across the data. No requirement to be in
the same earlier partition. Unlike R269 path completion of native
calls, R320/321 intra-family slot assignment or R605 guide traversal,
the same genes can change partners in both directions between rounds,
without any annotated family, taxonomy or external scores.

R616 input: primary and R053 representative HMM hits as R138. Two
fixed anchors: unique bilateral best across species, or additionally
>=15% gap to runner-up on both sides. Each round, every third species
with an established two-step map from x to any member of the target
species casts one vote for that member. Add one vote from the fixed
original reciprocal match if present. Accept only strict majority
of cast votes from both directions and >=2 matching votes if not
anchored. Test rounds 0 (anchor), 1 and 2. No convergence shopping.
Maintain separately the counts from the untouched anchor; second
round consistency is not independent evidence. Verify permutation
invariance, missing and duplicate cases, ties and independent counts.
R617 quantify eligible gain at these settings and contamination cost
in both modes as projections, not scores. Only proceed to full group
projections if pooled positive-only opportunity exceeds R169 +.002.
Keep prior confirmation sets closed. 408 GiB free, new files budget
<3 GiB. Scientific diagnostic runs 1 CPU each (<24 GiB), not timings.

R616 109316..8. Nine tests: five shuffled random graphs against
independent enumerate-and-count, tie and symmetry fixtures. R617
evaluate whole intact sources already accepted at R135, disjoint
taxa only; no splitting of original Seq groups or Phy candidates.
For each layer and round, quantify the TP-only upper opportunity
through a direct source contact, plus the subset connected by at
least one newly synchronized match. Projection for contamination:
reciprocally unique maximum sum of agreeing votes (original anchor
vote plus third species traversals) over synchronized pairs of
genes, divided by geometric mean of source sizes. No second
opportunities after removing conflicts; no chaining; protected
current calls. One projection per layer and round, not tuned.
No reference features or feedback into the map. Keep all arms.
Decision on testing further safeguards uses the TP opportunity,
not this one arbitrary weighting.

### 01:55 UTC R616/617 observed; R618..620 design

R616 QfO 1 CPU 94.15 s peak 3,513,384 KiB; unique map 3,021,153
pairs, round 2 4,600,987 of which 2,026,618 novel and 217,540
novel with no originally shared third. R617 109319..21:
using new-only contacts, mean TP opportunity (not an attainable
output) up to .00650 Phy/.00281 Seq, clearing .002 on both.
Projection all six policies per mode failed P vs R135 on OB. One
passes against e5c only. In Phy, each introduces one VGNC FP,
no new Swiss calls; in clear2 Seq OB 163 TP and 259 FP vs R135.

Test an explicit all-species conflict veto on whole proposed joins.
R618 quantify three forms of disagreement. Slot: any member from A
points to a taxon present in B but a different source, or vice versa.
Witness: both ends of a proposed gene pair have a match to a distinct
third species, but those genes belong to different accepted sources.
Separate witnesses/slots on ORIGINAL anchor and round under test.
Keep disagreements even if partners are displaced in later rounds.
Unique and clear anchors; do not condition on benchmark scores.
Report coverage of passing voters and labels only after scoring.
R619 (Seq), R620 (Phy) retrospectively check that the reciprocal
projection with no veto reproduces R617 exactly first. Apply each:
slot only, both, both + no duplicate species across either source,
both + at least one ORIGINAL shared third per source-pair proposal.
Projection either R617 reciprocal uniqueness before veto, or admit
only entire complete connected components in the allowed graph
after veto (no transitive additions without a direct contact between
sources). Six maps x 4 veto levels x 2 joining rules = 48 per mode.
No splitting of any asserted parents; no moving a taxon into another
copy by selecting among ties. Old native roots untouched; all new
cross-root relationships declared. R169 gates incl +.002 vs R135,
lock only the largest mean per mode (then ascending policy name)
for exposed stress tests if any passes. No new dependencies in
application. 418 GiB free. Budget <2 GiB additional evidence.

### 01:59 UTC. R618..620 check; R621, conditional R622

109323..5 R618 verified. R619 109328..30 24/48 pass point
and effect; R620 109331..33 0/48. Each reproduces all R617
metrics before veto. Locked Seq clear0.pair.slot at .75437313
(+.00315045 vs R135), gains OB 148 TP/20 FP, VGNC 71/0, Swiss
0/0, TF 88/6, Three 123/0. No iterative correction selected.
Evaluate the single locked rule without other arms on exposed
R034/R102 (dev / earlier validation) under R607 criteria (all
14 mean condition-by-stage P/R/F1 nondecreasing, no dF < -.005
per case, active on both sets). Then R622 exposed R265/316 via
R580 controls if all pass; R608 thresholds including >=2 active
seeds per size with every P/R/F1 condition mean nondecreasing.
No modifying the winner if it fails. No new holdout exposure.
R541A completed 109279 partition and output match, not certified
until paired R542. R541B running; no release timing claims.

### 02:02 UTC R621 completed; larger challenge and error check

109338 verified, 29/105 active, 1662 TP and 1 FP, all 14
condition-stage checks passed, one small precision loss in divergent
20261110 (+11 TP/1 FP, dP -.0004094). R622 running 109343.
R623 re-examine every added error of R621 and every challenge
join from R622. Compare observed original matches to closure for
the small trial. Test whether larger-case errors also arose in the
R608 relay intervention using actual pair overlap. R624 ONLY if
R622 all four pass and activity criterion met: one unmodified
transfer to YGOB against R141. Require P nondecreasing, recall
and F1 improve. Record every output, no yeast-based selection.
R621/R622 are development-exposed, not independent confirmation.

### 02:05 UTC. R621..623. Reject; R624 not triggered

R622 109343, 40 exposed cases, 3/4 conditions pass, failed
40-taxon turnover dP -.000011098 [-.000421,+.000359], dR
+.000586 and dF +.000168. Not significant evidence of harm,
but fails strict mean guard. All 416 new FP in that condition
are a single within-locus merger (also all 416 in R608 for
this seed). No changes using that case; no yeast evaluation.
R623 109344 31,040 more TP, 1,386 more FP (1,323 within locus,
1,079 also R608) total; largest product 21x21=441 entirely
wrong. In R621 the single extra error came from one 2x6 union
where the 1 direct match was correct (11 TP / 1 FP overall).

    # All use frozen01. D=ob,three,qfo. One CPU except R622 (2).
    python species_sync.py D R616-D
    python other_reports.py R616 census
    python sync_reach.py D R617-D
    python other_reports.py R617 capacity
    python screen_report.py R617
    python sync_conflict.py D R618-D
    python other_reports.py R618 census
    python sync_screen.py D R619-D seq
    python sync_screen.py D R620-D phy
    python -c "from followup import report; report('R619',['ob','three','qfo'],'seq')"
    python followup.py R620
    python sync_exposure.py R621-dev
    python other_reports.py R621 strata cases --datasets dev
    python sync_transfer.py R622-dev
    python other_reports.py R622 cases intervals decision --datasets dev
    python sync_errors.py R623-audit
    python other_reports.py R623 exposure summary joins --datasets audit

R617 _screen flags reflect e5c, not R135; recheck vs_selected
fields as a separate contrast. No R617 arm meets the R169
point gate. R619 winner uses clear0 (no iterations), unlike
the broader reach probes. R622 policy guard = clear0.pair.slot.
cheap = preexisting R580 targeted.drop.only.all for comparison.
No supplemental HMM search in this nomination beyond R138.
R541A finished but awaiting R542. Release not substituted for
R138. Reconciled superseded early register entries R154/155,
R221, R227, R451/474/589; use CLI records not audit-job cost
for R179 timings. Nothing changed in scientific evidence.

### 02:09 UTC R625-626: least fixed-guide completion, not whole-group closure

Motivation: R623 found a true direct match can force wrong
assignments under a whole product; R590..3 protected the absence
of an induced four-vertex path, but compatibility with an inferred
guide imposes additional requirements. See Lafond & El-Mabrouk
2014 doi:10.1186/1471-2164-15-S6-S12, esp. Theorem 4 (consistency
with a given species tree), not a claim to have implemented the
authors' algorithm. Investigate the following positive-only special
case and its consequence for prediction under a fixed **binary**
species guide. Assume a vertical speciation/duplication tree,
arbitrary loss, no transfers, no ILS. Positive input pairs are
required for this construction; other cross-species pairs unknown.
A disagreement does not imply a ground-truth error by itself.

Process the species nodes bottom up. At split s, take components of
the positive graph induced by taxa descending from s. For each
component, require every pair between opposite children. Necessity:
all genes connected by such a path are descendants of the same
lineage entering s (a path restricted to these taxa cannot pass
through a duplication above s); thus opposite-child members of one
component have a speciation MRCA at s. Equivalently the root of a
connected component spanning both children cannot be a duplication
after pruning to these leaves. Sufficiency: for each component
spanning s, on each side combine the disjoint child components
with duplications, join the two sides with the speciation s.
Combine remaining components with duplications above this history;
no other positive pairs needed. Distinct extant genes of one taxon
are separate leaves. Completion never joins previously disconnected
vertices at any split. This gives a unique inclusion-minimal
extension of positive pairs, not a unique gene tree. Fixed guide
is a strong model assumption; never impute unknown pairs as
benchmark truth, or interpret a guide conflict as a certain FP.

R625: construct and verify this operation; compare to all possible
compatible tiny histories, an independent connectivity formulation,
matrix order, taxon permutations and incomplete lineages. Evaluate
how much R135 already violates this condition. R626: independently
check on real data (all populations); score all additional calls
against QfO only, groups unchanged; preserve all R135 links. Assess
possible and actual benefit before extending to HMM matches between
distinct native components. Same earlier screens and R169 controls;
no alteration of deployed method, no training on reserved samples.
Budget <2 GiB storage at 408 GiB free. R541B in progress.

### 02:15 UTC R625-626 confirmed. R627: prospective single-link products

R625 109362..4 all 3 verified, 11 tests including every positive
edge subset on four rosters of five genes (enumerate all binary
duplication/speciation-labelled topologies), plus shuffled and
balanced checks. R626 109366..8 sparse SciPy components labelling
each split de novo on both the asserted and spanning graph confirm
every count and identity. On these specific cographs the added
edges equal R550 local incompatible triples (by identity, not just
count). Reconfirmed R551: 573829 QfO additions, VGNC 43TP/2FP,
Swiss 15TP/46FP, TF 562TP/54FP; precision lost on all three.
Do NOT add all the forced links; the inferred tree can be wrong,
and the input itself includes false positives.

R627. Instead restrict to two distinct connected components A,B
whose native calls already agree with the fixed binary guide (NO
R625 additions in either). Contrast one proposed HMM-supported
link x,y across them with a whole Cartesian-product join. Conditional
on this single assertion, the only implied additions are across
these two components. A pair u in A, v in B at species split s
is newly required iff u is connected to x and v to y in their
old clade-restricted graphs at s. This follows because the new
edge is the only cross-component step. Compute path heights using
the R625 spanning forest; verify versus full recalculation.
When several proposed pairs join the same components require the
existence of one proposal implying all of them. If p implies q
its split must be at or below that of q, and mutually implied
pairs at a shared split give the same product. Thus try a lowest
postorder split, require all, abstain on incompatible alternatives.
Never choose which contacts to cover using reference evidence.

Maps: unique0 (base), unique2 (iter), common to rounds 1 & 2
at both score floors (stable). R627 inventory includes all single-
edge implications without requiring membership disjoint in taxa.
Inspect product sizes before projecting; R628 positive-only reach
and contrast to assigned calls, measure agreement with other rooted
HMM trees and genome-wide match coverage without consulting labels
for inference. Initial budget <3 GiB new at 387 GiB free; no new
alignment or search. Deployment would need complete source guards
and R169 conditions as before, and independent testing.

### R627 result and R628 before evaluation (2026-12-27 02:21 UTC)

109380..2, 19 focused tests incl direct, unrestricted recalculation
over every possible individual assertion in randomized small examples.
R627_costs: on QfO 393081 stable anchors across components, 228083
on clean products, 171075 survive the single-contact constraint across
35993 distinct offers. 2116259 pairs would be required (vs 3715091
in complete products including same species). This is a union of
*alternatives*, not a prediction. Alternatives can conflict.

R628: establish total TP-only potential if all offers are available
independently; for native tasks only, score the unfiltered union
additions for error diagnostics. Validate the complete HMM vote
counts, absence of overlaps, provenance and input order first. Test
how reach changes with intact source groups (including within-group
products), taxon overlap, any or complete alternative tree support
(R544b/c & R558 rooted contexts, R351 all eligible context pairs,
R406 weak90 D+L unanimous), direct HMM matches across maps and
a test of every gene in the group participating in the implication.
No de novo thresholds from label data. Prespecify R629 only if all
offers have mean TP-only gain >=.002 over R135 in at least one map.
R169 gates and no re-use of unexposed data for tuning. Search indices
and trees used here already archived; future deployment would require
equivalent costed evidence or different on-demand checks.

### R629 prospective conditional plan (before R628 results)

At most one accepted product touching each original R135 group,
including within-group pairs (a loop is counted once). Rank on
votes * (votes / implied): require a unique best on both sides;
do not fall through to weaker candidates after veto. Ties abstain.
Use each R627 map, scopes unrestricted, intact sources (or within),
intact disjoint sources only and every participant touched. Veto
tests: none (reference), tree corroborates at least one anchor,
tree corroborates every anchor, every pair witnessed by HMM or
tree, both latter requirements, every pair witnessed by tree.
3 x 4 x 6 = 72. Disjoint links give one-step membership unions.
Only the positively implied additions count as new native calls;
verify direct closure with all seed links before scoring. Guard
R169, select highest mean breaking exact ties lexically if
justified, before any transfer tests. Tree support experiments
use HMM-derived trees only; timing here is cached development cost.

### R628/629 readback and R630..633 plan, 02:27 UTC

R628 109392..4. Even perfect choices conditioned on the stable map
have TP-only reach of +.01380, and on the raw map +.02664. On
SwissTrees admitting all stable contacts would add 49 TP and 290
FP. Requiring any rooted evidence on these offers leaves zero of
both. These are alternatives, not coherent predictions. Requiring a
tree for *every* implied edge in base reduces mean capacity to +.00800.
R629 109398..400 all 72 pass consistency checks, zero pass point
gates. Highest mean base.open.some .8263313 (+.0022274), incremental
TP/FP over R135: VGNC 124/0, SwissTrees 29/0, Three 11/0, OB
12/65 (weighted P -.001578) and TF 295/40 (P -.001171). All
72 lose TF P, 51 lose OB, 18 VGNC, 9 Three, 8 Swiss. Reject all.

    python forced_links.py DS R627-DS
    python other_reports.py R627 costs
    python forced_support.py DS R628-DS
    python other_reports.py R628 capacity
    python forced_projection.py DS R629-DS
    python followup.py R629

R630/631: reverse the roles of proposals and corroboration. Distinct
datasets of assertions: take eligible edges in either of the global
contexts, the pre-refinement contexts, the weak-edge D+L panel, and
the edges supported by at least two of these three sources. These are
correlated judgments, not statistically independent trees. Derive
maximal single-contact products as for R627. First verify the new
inventory and positive-only reach. A reciprocal HMM map is
unambiguous *for this test* if unique0 (R616); a rival means the
other species has a match to a gene outside both groups. Check using
all product edges, not a label-selected subset. R631 conditional on
any map with +.002 ideal capacity. 4 channels x 3 scopes (open,
intact including within, intact disjoint) x 6 gates (none, any direct
unique0 evidence, rival-free, no two-sided rivals, rival-free with
direct evidence, no two-sided rivals with direct evidence). Same
mutual selection and full guide verification as R629. R169 applies;
best eligible five-way mean then lexical trial ID before transfer.
Estimate <=3 GiB additional disk; free 386 GiB.

R632/633: determine how *any* one-step, disjoint choice among the
seven inventories could do, even with perfect use of reference labels
only as a bound. Tighten TP-only capacity by charging bundled errors
and accounting for competing offers on each source, including the
special OB weights, VGNC negatives and macro scoring. Use explicit
verification of bounds. Never feed reference-derived choices back
into inference. Distinct from R167 species-pair credits within intact
groups; here the choice can cross the original taxon boundaries.

### R630 readback and R632/633 certificate specification, 02:33 UTC

R630 109402..4 all four inventories justify R631. All tree contacts
admitted independently offer at most +.02051 (global), +.01461
(parents), +.01850 (parsimony), +.01562 (twice). Only global
reaches any Swiss positives (3) or OB (502). Under a unique direct
anchor and no rivals, still 3 additional VGNC FP each; removal
of most clean true candidates is not itself protection.

R632 diagnostics *after* inference reconstruct costs for the two
paired screens at the level of each scored bundle. Verify exact
TP, FP, FN and axes for all 720 rows before using them. For
memberships, count non-reference additions per RefOG weighting,
including the low-certainty exclusions; for Three only BUSCO
membership. On QfO use the actual eligible sets and VGNC false
pair rule. Multiple alternatives for the same endpoints compete.
Only compact evidence hashes and summaries in Git.

R633 LP upper certificate for any disjoint one-step extension from
each pool, ignoring recognition error and allowing different
choices for each endpoint. For pooled counts set D=T0+F0+N
(N=total truth); a target b bounds F1 if for each proposal i
adding t_i true and f_i false calls,

    (t_i+f_i)b + y_u + y_v + lambda(f_i - k t_i) >= 2 t_i
    Db >= 2 T0 + sum y + lambda(k T0 - F0)

where y are nonnegative group prices (charge loops only once),
lambda>=0 and k=(1-Pmin)/Pmin. Sum over any legal decision;
sum of charged prices cannot exceed sum y, and precision implies
sum(f_i-k t_i)<=k T0-F0. No assumption that the LP is integral.
For OB use exact inverse family weights. For TreeFam-A pooled
Beta(2,2) add 2 to T0,F0 and 4 to N. For SwissTrees instead
bound precision and recall for each family independently without
a joint P guard, using corresponding numerator/denominator prices.
Allow slack for published rounding and floating-point arithmetic;
verify every inequality rationally after solving. Bound is not
attainability and applies only to these diagnostic bundles; no
observation from this check to be used as a decision rule.

### R631 02:34 UTC

109405..7, no eligible improvement. Highest mean global.open.direct
+.001978 loses OB (12 TP/87 FP) & TF (293/31); six policies
meet point gates but highest of those parents.open.clean reaches
only +.00037348. It recovers 5 VGNC, 17 TF, 18 Three with zero
additional measured FP. Do not select. No reopening the freeze.
902 research tests passed (4 warnings) on frozen01.

    python tree_offers.py DS R630-DS
    python other_reports.py R630 capacity costs
    python tree_projection.py DS R631-DS
    python followup.py R631
    python offer_counts.py DS R632-DS
    python other_reports.py R632 events

R632 109408..10, 35 inventories reassemble all 720 results
exactly via marginal charges. Raw sums are NOT simultaneous
opportunities: e.g., 5628 base OB credits for at most 3142
distinct true pairs. R632_events reports alternatives before
constraints. No software change. Disk free 414 GiB.

R633 109411..413 failed before LP at roster validation: rows()
is a generator, now materialized once in source(). Regression
test exercises nonempty and incomplete TSV via actual reader.
Failure receipts R633_jobs and logs retained. Retry R633b on
same R632 and objectives, no change to inputs or gates.

### R633b and R634 (02:42 UTC)

109414..6, 109417. Rechecked prices with integer least common
multiples, consuming the saved certificates directly, with no
optimizer. 120 certificates (three pools x 36 Swiss axis terms
and 4 remaining F1 terms) all passed. Combined has 12852 tested
inequalities. Maximum possible F1 no higher than OB .7685635258,
VGNC .9761804965, SwissTrees .8401833907, TF .6875286156,
Three .9430327428. Combined upper mean .84309775428, HMM alone
.84062312182, trees alone .83400661238. This is NOT a proof for
all approaches, even with these inputs. Here only *one* proposal
can touch each R135 group. Conditions and formula above. Small
roundoff slack goes in favor of the upper bounds. The publisher
does not need group or gene identities to inspect this result.
R634 verified.tsv contains a dataset field already, use summary
alone with other_reports (initial collection tried both and
raised duplicate dataset keyword; output not changed).

    python offer_bound.py DS R633b-DS
    python other_reports.py R633b bounds
    python offer_audit.py R634-dev
    python other_reports.py R634 summary --datasets dev

### R635..637. Multiple paths, multiple sources

Allow a component to join many others. For positive relations on a
binary species tree let C be R625 completion. Distinct inference
paths may imply the same relationship even if not anchored in the
same species. In general C(A intersect B) is a subset of C(A)
intersect C(B). The latter is itself closed: by monotonicity
its completion belongs to both closed inputs. No change to the
inferred guide or to prior within-group assertions. Restrict to
clean R625 components to isolate old conflicts from new inference.
Each graph includes old clean components. Eligible additions may
include arbitrary component multiplicity and do not require a
single contact witnessing the whole product. Context trees are
correlated with HMM scores, not independent data replicates.

R635 register compressed clade-restricted equivalence classes,
rather than enumerate products on dense graphs. Compute for nine
graphs: HMM base, iter, stable (R627); global, parents, parsimony
and twice (R630); peak and balanced with supplemental relay
(R605b). Plus clean control only. Test controls vs R625, no
benchmark references. R636 determine coverage (opportunity only)
via the intersection at each split, use actual induced components
for membership. Compare HMM-only, trees-only and mixed; decide
eligibility before label scoring from resource costs and favorable
bounds. R637 if justified. No tuning on yeast, simulations, POInT
or historical transfer tests; R169 remains mandatory. Disk estimate
<4 GiB at 413 GiB free.

### R635 controls and R636 before opportunity measurement (02:46 UTC)

Compressed mapping reproduces all 64 graphs on four genes;
randomized permuted-guide tests first caught a fixture relabelling
error (undeclared change of tip IDs on the diagonal, corrected).
R635 base on QfO: 511029 clean proposals put 278933 genes in the
largest connected unit and would require 17663167911 additions.
Do NOT enumerate such products. R636 derive exact membership and
call cardinality from split equivalences alone. Original clean
calls must hold in every layer, dirty atoms cannot be anchors,
existing conflict edges retained without propagation.

Examine 9 singles; each of five HMM x four tree; HMM pairs
base+iter, stable+peak, stable+balanced, peak+balanced; and
peak+balanced or base+iter with each of global, parents, twice.
41 alternatives. Compare TP-only reach in all components vs
a prospective resource guard: only admit **whole** new connected
components of size <= 4 * total input taxa, uniform across data.
This limits diffuse chaining; it is a computational assumption,
not a biological principle. Report the full ceiling too. No
test of single true assertions separately. R637 conditional on
finite cost (<=12M extra implied pairs per dataset for the
guarded rule; assess measured controls too) and >=.002 mean
TP-only reach after this size limit. Nomination before scoring.
Within this domain compare a full projection to vetoing any
incompatible old root split, any taxon overlap across sources,
or nonparticipating members. Never omit part of an accepted
component. R169 gates, no selection on previously tested transfer.
Bound storage before execution. R541B active.

R635 109418..20, 386 MiB total raw artifacts. QfO all-anchor
graph product census verified without materialization (17.66B
new), parents 2.83M, relay balanced 10.13M. R636 preflight
unit test: correction to cardinality, 9+20+4+6 = 39, not 41.
The enumerated alternatives above are unchanged. Seven direct
graph comparisons passed including mismatched opposing children.

### R637 fixed veto definitions before R636 readback

Take all and the three specified vetoes plus their conjunction:
(1) roots, all old groups in the component must have intact
candidate sources and no new pair internal to an old group;
(2) disjoint, no taxon represented in two different old groups
being joined; (3) covered, every member of the proposed block
must occur in an added relationship. Score the five as-is.
Existing dirty components may share a membership class but may
never take part in new pair inference. Verify full limited
projection by direct closure and equivalence of native unions
to inferred groups before testing whole-component filters. R169
screen and transfer sequence as in R629, with same exposure rules.

### 02:52 UTC. R636 readback; R638..639 scope

R636 109421..3 all 39 listed alternatives qualified. Largest
limited QfO product 2146270 calls. Peak relay highest limited
ceiling +.02038 (mean .84449). R637 109424..6 active, only
cache costs. No tuning or method comparison using these ceilings.

R638 ask whether even *removing* the 4x-taxa limit and allowing
perfect decisions to include or exclude WHOLE components can
attain the targets. No inference from reference data. Marginal
weighted, smoothed and raw charges computed without enumerating
dense hypotheses. Compare all 39 x 5 endpoints in limited and
unlimited scope to R636 favorable counts, and compare per-rule
limited controls using the ordinary R637 pipeline in R639.
Use all 39 global sets; no mixing among endpoints to infer a
strategy. Under fixed total added weight (TP+FP), descending
marginal precision maximizes TP for fractional independent blocks.
For one pooled endpoint this optimizes both F1 and precision
at that weight. Search all prefix vertices plus any fractional
crossing of Pmin: the objective is linear-fractional and monotone
or constant within each prefix segment. This is an *upper bound*
for the integer problem. For macro SwissTrees take separate
family-wise maxima of P and R, a looser bound. Include even
the bound without any P guard. Verify via small enumeration
and independent rational inequalities (R639). No signal, family
or reference labels from the bound can enter the algorithm.
Upper checks only, ~1 GiB extra disk, free 412 GiB.

### R637..639, 02:57 UTC

R637 109424..6 eight of 195 pass point gates, highest of those
base-all +.00046526 (17,37,8 TP on Three, VGNC, TF, 0 FP).
twice-open +.01211474 loses P on OB, VGNC & TF; balanced-open
+334 TP/0 FP on Three but OB +683/1948, TF +1740/541. Reject.
R638 109427..9 and R639 109430..2. All 195 limited open
endpoint scores agree exactly. The no-op oracle test needed
rational inputs on *both* sides, avoiding float 18/56 vs 9/28.
For each scope/rule average the five bounds in R639_bounds.
Highest unrestricted-size P-constrained upper mean .84492628180
(peak); even with fractional choices and oracle knowledge never
.85. Highest limited .84220285034 peak. Remove precision *and*
size gates: best upper mean .85337076220 base (.88078180833
when ignoring FP). Neither bound is a prediction. All-unlimited
parsimony .8472731788 F1 mean, reaches TF .75381953 (+6519TP,
1639FP, 1815 TP in just one decision) at P .9165242 vs .9595651;
VGNC P .99554654, OB P .818506. This is a charge diagnostic
on raw CC, not an inference setting. 946 research tests passed.
R541B still active. Disk 412 GiB free.

    python clade_maps.py DS R635-DS
    python other_reports.py R635 census
    python closure_meet.py DS R636-DS
    python other_reports.py R636 capacity
    python meet_projection.py DS R637-DS
    python followup.py R637
    python component_cost.py DS R638-DS
    python other_reports.py R638 costs
    python component_bound.py DS R639-DS
    python other_reports.py R639 bounds

### R640..643 plan (2026-12-27 02:59 UTC)

The distinction between one partner per source and accepting an
entire transitive component matters: R628, R634 and R639 bound
those strategies separately. R638 base TF: one decision accounts
for 8554 TP and 6849 FP in the all-size analysis. Test robustness
to deleting individual uncertain bridges *before* applying closure,
rather than vetoing or accepting those huge effects as units. Do not
design a criterion around the identity, size or taxon of any case.

R640 on each of the nine sources R635: intersect completions under
deletion of (E) each single inter-atom link or (G) all optional
links anchored at any one gene. Existing clean R625 calls are
protected and all other calls remain in the predictions; single
gene deletion here means only new link incidence, not deleting
any gene, tree member or prior assertion. This is NOT support
from independent replicate data. Both E and G are closed
intersections; G subset of E subset of full. Re-evaluate at
EACH guide node, not just on the whole graph. Represent each
original gene x by original x and proxy p(x) linked permanently,
with the clean clade-restricted skeleton linking original
vertices, proposed matches linking proxies. In undirected DFS,
a proposed parent edge ending at v is a bridge if low[v]
exceeds the discovery time of its parent. Removing a proxy separates
a child subtree iff no vertex therein can reach a strict ancestor of
that proxy via a back edge. Thus in each case uniting across all
remaining DFS-tree edges gives exactly the robust equivalence
classes restricted back to original genes. Test against all
729 colourings of pairs by absent / prior / optional for four
genes, direct controls and random multicopy examples.

R641 check extra pairs, membership, costs and P/R potential;
replay original R635 as a nested control, no sampling of outputs.
Consider only G and E on each graph, not another Cartesian screen.
Limited as in R636 and unlimited if <=12M pairs/dataset. R642
if >=.002 mean TP-only ceiling, test all five R637 guards at
both resource levels where eligible. R169 gates. No training on
transfer sets; no additional public flags. R643 if needed diagnose
the difference and decide next steps. Estimate 1 GiB at 412 GiB
free. No new primary inference or timings during R541.

### 03:06 UTC checkpoint

R541 A/B verified R542-ob 109281 search, graph and all products
8/43824 files, including singleton counters, with 20 stage records.
Audit jobs can overlap later inference; no two fresh inference
commands overlap. R541C 109282 running. R542/615 records.tsv
already includes dataset; deployment_report.py validates those
fields instead of double-inserting them with other_reports.
Use "python deployment_report.py R542 --check ob" for read-only
one-cohort validation; without --check for the complete report
(R542 or R615) only after all scheduled cells. R640 Slurm
109433..5; before submission a randomized 3-level proxy chain
exposed incomplete path compression in the *new* experimental
code only; now assigns the actual root explicitly. All 729
four-gene graphs, twenty random multicopy examples at three
densities, comparator and dropout tests pass.

R644 (independent of R640..643). Characterize which kinds of
original omissions the frozen R138 procedure fixes in each
mode. Do not tune. Join R005 original positive observations to
R135 and verify R493 changes, R005 partition and R006 strata.
Measure gain, removed positives and separate FP addition/removal,
raw positive sensitivity, incidence in distant, sparse and
unequal-rate pairs. Repeat R006 length/entropy, Pfam annotations
and stratum definitions. Extend with prespecified guide-only
proxies: a tip is isolated if its nearest-neighbor distance is
in the upper third across sampled tips. Rate contrast is length
from immediate parent divided by median parent-to-sister-tip
distance (>=2; exclude zero denominators from comparisons).
These lengths are inferred from marker data; they are neither
measurements of true rates nor independent evolutionary truth.
R006 direct-search failures overlap the stage partition. Report
new vs lost calls separately. Counts for conditional strata are
not estimates of benchmark precision or a new benchmark. If
R642 opens new nomination, this control remains fixed.

### 03:15 UTC diagnostic checks

R644 109439..41 QfO failed validation: new descriptive strata did
not apply the R005 cross-taxon mask to pre/post refinement. Applying
eligible removes differences at 2 VGNC and 136 TreeFam positives
(0 SwissTrees) for both_survive_refinement. R644b 109445..7 now
passed Seq but failed on an empty SwissTrees new FP set (legacy
swiss_masks expects nonempty input). R644c 109448..50 uses the
entire fixed reference for macros then subsets the boolean masks.
All original n/misses and net accounting match, no inference or
accuracy changed. R642 running on 30 eligible x five guards.

R643: Pair each R642 policy to R637 when the same limited policy
exists; also directly compare edge and gene survival among common
arms in both scopes. Recheck counts, eligibility and precision
relative to the frozen reference. Report counts without pooling
benchmarks. Dropping links can admit different small components
or change a downstream veto, so reduced FP is NOT guaranteed.
Resources are research job totals, not standalone CLI times.

### 03:18 UTC. R640..644c decision

R640 109433..5, R641 109436..8, R642 109442..4, R643 local
paired audit. Jobs tables give /usr/bin/time -v incl imports;
R643 local log timed in child (inheritance can inflate maxRSS on
shell launch; use local-R643.log only). All 30 eligible graphs
passed their open-label check. Even rejecting every addition
depending on a single new link, unrestricted parsimony suggests
6,469 additional TF positives but 1,613 additional false calls
(marginal P .8004); P .917172, mean .846904, also 85 VGNC and
two OB false calls. Requiring independence of any one *gene* as
well reduces those TF counts to 889 and 196, P .95305. Size and
other vetoes can change both ways (not necessarily nested). Across
30 matched full pairs median gene minus edge mean F1 is -.001752;
45 limited pairs -.001059, four point passes each in the latter.
R643 verifies 825 matched endpoint comparisons. Overall 12/150
pass all point checks; best +.0004292 <.002 (base.edge.limited.all).
No transfer or deployment. Cost QfO R640..642 402+79+244 CPU s,
including validation and multiple alternatives; not standalone.
Reproduce using <script> <ds> <RNNN-ds> in frozen path, then
other_reports.collect R640 census, R641 capacity, followup.report
R642 and python dropout_contrast.py. Same for observed_rescue.py
R644c traits origins. R644 and R644b jobs and reasons retained.

R644c raw endpoint decompositions (not official estimators). Of
new TP, 2393/2449 VGNC and 1243/1696 TF were already together
pre-refinement and lost there. In contrast 193/240 OB, 49/76
SwissTrees and 356/676 Three were in separate clusters inside
a common graph component. Three also recovers 235 where a
missed candidate could have passed HMM. 9039 TF pre-refinement
misses still uncorrected plus 8056 co-component separations,
not including 82 previously true calls removed. Phy far-pair
raw recall gains OB .0186, Three .1213, Swiss .0028, TF .0245
vs near .0000, .0676, -.0063, .0578, respectively. VGNC distance
cutoffs collapse; no near positives. Rate >=2 empty on three
endpoints: no estimate there. Pfam changes Swiss +.0114 raw but
upper duplication -.0005. Overlapping descriptive strata,
not causal or an independent test. 979 campaign tests passed.

### Scientific selection closed

The precommitted R138 option remains the final biological method;
no subsequent policy earns replacement. The later development
screens do not grant new confirmations. Do not reuse holdouts or
open seeds 73261501..10 and 73261601..05. The reserved panel was
for a replacement *only*. Use R138 and R222 for publication and
validate the same procedure in R540, not a new method. Preserve
both modes and defaults. R645 update tradeoffs.run through R644;
R646 observed_limits on R645; R647 update status audit through
109450. Assess exclusions, paired estimates and generalization
risks; prepare reproducibility and reporting. R541C in progress;
use deployment_report after R542 and R615 not other_reports.

### 03:21 UTC. Cross-campaign records

Research SHA 2283c0be. 147 screens / 11940 method-arm entries
(R645); R646 covers 8554 Phy, 1969 Seq complete development
comparisons, plus 1417 conditional projections (QfO calls only).
Not independent tests. 6765, 1694 distinct complete performance
vectors. Maximum development-only Phy meeting the three sets of
point guards .82918751 (R338; failed R355). Max without guards
.84690421 (R642). Neither reaches .85. R647 1596 distinct logs
linked by numbered *_jobs.tsv through 109450; 23 nonzero exits
all identified as failed. Not a census of every Slurm execution.
R541..R615 are standalone CLI/audit plans, keep scope explicit.

R648: scientific lock for reporting. Use only compact records and
no access to final labels beyond reported summaries. Read back all
150 triples (three panels), all ranks and memberships, group and
pair coverage and production receipts, deltas, confidence limits,
point requirements and goal gaps; regenerate historical checkpoints
plus ten-method R138 rows. Do NOT overwrite historical Table_S4.
R649: accessible stage-to-final diagnostics with separate evidence,
membership, ancestry and report-product labels. Verify independent
accounting of every positive, omitted pair, change and channel.
Do not impute negative labels at unscored intermediate steps.

### 03:28 UTC. R648..649 and prespecified matched external comparator

final_scores.py checks three full ten-method panels, all published
triples, ranks and frontiers and R492 raw CLI scores against R135
and R222, plus R493 bootstrap fields and R134/135 identity; --write
adds the actual R138 comparison to the eleven historical checkpoint
tables (no mutation of older rows). R648_targets includes signed
margins vs section 3 goals. stage_ledger.py R649: balances before,
retained, gained and lost observations, raw negatives and scored
FP in their appropriate domains, all 55 R005 components with
R644c, persistent vs newly missed vs R135, R164 channel totals,
and new vs old membership or native products. Initial cluster gains
relative to edge-connected pairs; later counterfactuals compare
adjacent predictions, recovery compares its own mode only. R648
test for synthetic small dP first also erased the primary recall
gain; fixture now isolates dP. All 987 research tests passed.

R650..654. Additional post-selection comparison, NOT an optimization
or another independent set for OrthoHMM. R147/148 80 held-out cases
already have paired native CLI controls and recovery (R149..152).
Only R509 has OrthoFinder SequenceIDs in the campaign and no earlier
research records of the same OF seed panels. Add missing comparison
to OrthoFinder 3.1.5 for mechanistic generalization. Never reopen
selection on these data. No new simulation seeds. No result may
change a release decision or the five-way metric definition.

- R650 lock both manifest hashes from confirmation_design, all
  proteome IDs, source/truth digests, scores and OF package versus
  the archived comparator freeze. R651 Seq independent -og
  --no-fix-files; R652 Phy full default. Both -S diamond -t 4 -a 4.
  Fresh inputs identical incl names and record order. Same 4 CPUs
  as R149..152, 12 GiB per Slurm task, one CLI at a time per task,
  <=2 concurrent accuracy tasks separate from R541. Not eligible
  timing; collect resources but do not compare times. No pooling
  with the matched scaling panel. At 408 GiB free allocate 10 GiB
  precautionary (small 5-16 proteomes); stop if below 200 GiB.
- One run per case x mode (not an estimate of algorithm variance);
  use preassigned ordering and all cases. Do not change settings,
  omit failures, choose the best or substitute one product for
  another. On failed, unexpected or partial products, preserve
  evidence, investigate. Same-seed retry only for infrastructure
  or validation errors. Credit no unsupported score.
- R653 verify both orientations, gene and tree inventory, log
  proof of version and executed stages, MCL vs native. Score
  distinct true cross-species pairs with the original converter.
  Independent explicit relation checks using native group or
  reverse direction tables. Record repeated relations. Read
  matched R149..152 prediction and reference sets back from disk.
- R654 report each mode against same-mode comparator and Phy
  against OF Seq for context if needed, original and recovery;
  primary contrasts are same mode. Equal-condition means within
  seed; paired bootstrap 20000 seed resamples, RNG 61125 with
  R166 convention. Separate 7x10 and 2x5 panels and report each
  condition, coverage, precision, recall, F1 and count shifts.
  No simulation value enters principal rankings. A useful check
  on the competing precision/recall mechanisms after development,
  not a claim to beat another method in general.

### 03:31 UTC

R650 lock 109452 via sim_competitor.py lock in original e5c
environment, verified receipt 3f217eba6c2330238c598ee34381c4f89b4bad4a938c98e7668ab16ce0f37b67
and plan d81b19003347d1639f515d30632279421996453bb70fe2fbe738be7eea5fac88.
Call sim_competitor.py R651p0 <receipt_digest> etc. One scheduled
Slurm allocation per ten-case batch, -p all -w bizon --ntasks=1
--cpus-per-task=4 --hint=nomultithread --mem=12G, exec via
/usr/bin/time -v. R651 Seq 109453 / 109463..9 afterok,
R652 Phy 109454 / 109470..6 afterok. First 641-protein case
completed both modes; additional cases running. 990 tests passed.
No inference changes. R541C 109282 active; no new timed jobs.

### 03:39 UTC R653 checks and R655 scope

First rehearsal of R653 against R651/652p0 exposed reference
families with zero observed descendants (240 empty founder slots
across 80 simulated inputs, incl projected inputs; not 240 independent
extinction events). Allow only empty truth slots for concordance
with R149..152. Keep strict predicted and reference inventories for
observed genes. Use numeric seed keys for joins. Initial ten cases
in each mode verified exactly, including the three-way call patterns.
R653-all 109496 afterok 109469 and 109476. Unchanged inference.

R655 extend attempt accounting beyond the *_jobs receipt filter.
Tie scheduler results to retained REC/logs with digest and verify
every R647 row. Include known unlaunched dependencies and probes
with no retained log; do not equate Slurm completion with a
validated result. R541C and later releases, simulation comparison
batches and downstream changes will be audited when complete.
Keep scheduler elapsed distinct from benchmark wall, do not
substitute empty scheduler memory or zeros for process resources.
Repair obsolete draft resource references (R070 evidence only,
R520 R521 superseded by suffixed IDs, R535 excluded before scoring)
without changing archived trials. The numbered R647 snapshot refers
to the record at 2283c0be before R535 log extraction.

### 03:43 UTC. R655 results and R656 design

R655 snapshots published REC log digests through job 109450
except 109282 (active), plus known dependencies and two probes.
1863 distinct allocations: 1728 complete, 110 failed attempts,
24 cancellations (16 without start), one timeout. The latter
R218 QfO partial is not a completed runtime. All 1596 R647
statuses and digests agree; all 1844 named logs in scope have
a matching job name and project working directory. Jobs 108858
and 108859 (R490probe) failed, no named campaign log; cancelled
107436 also no named log. No use of probe output. No claim this
counts all shell processes (e.g. local table aggregations or
unobserved never-started dependencies).

R656 independent binding: publication inputs must have final
COMPLETED and 0:0 in Slurm. Check trace receipts, eligibility,
official QfO assessments, timing-plan receipts, all eight CLI
results, and selected simulation, stress, transfer and limiting
experiments against R655. Verify digests of the files named
in those top-level receipts, retaining a compact hash inventory.
This complements, not replaces, per-output scientific audits.
No recounting predictions or ranking on different cohorts.

### 03:47 UTC. R656 verified

R656 109540 183/183 publication jobs complete. 720 named
children, 2018566861 bytes rehashed. Includes all R139..146
recovery executions, 36 R179 timings, 21 trace jobs, confirmation
and transfer sources, R539 test logs, scheduled official and
analysis receipts. R175_identity.scoring_sha256 refers to the
*score table*, R175_scores.assessment to the *official receipt*;
the first crosswalk draft confused those two. Now verifies
both, plus audit hashes and pre-campaign qcan23 native control.
All twelve assessment scores match, mapping loss zero. Not a
fresh execution of the QfO server. Corrected R070, R520-521,
R535 and R222 table references. 998 campaign tests passed.

    python allocation_audit.py  # scheduler needed on original host
    python publication_receipts.py R656-all
    python other_reports.py R656 receipts --datasets all
    # After R653-all finishes use original e5c native environment:
    python -c 'import sim_compare_report as m; m.collect()'
    python sim_compare_report.py

Retain R655 initial attempts table. For final roll-up call
allocation_audit.run("R<new>", <max_job_id>) and status_audit
on the expanded tables. Do not rewrite earlier R647 or R536.
R650..2 must not be modified while active, nor R653 after queue.

### 03:58 UTC. R657/R658, independent installations

Scientific selection is closed. This is an engineering equivalence
test on the first already-used divergent and turnover R147 seeds
(8 taxa) and first turnover R148 seed (16). No new data and no
selection; these repeated cases do not add to independent n.
Prior R150/R152 outputs remain frozen. 376 GiB free at launch;
allow 2 GiB for the duplicate installations and short runs.

R657 109557 stopped *at probe* after the baseline wheel installed:
the ctypes wrappers return (lib, available). The diagnostic treated
this tuple as the library. No predictions. R657b 109558 explicitly
checked both flags, locations of all three loaded libraries and
the Leiden extension, and the compiled Viterbi AVX2 capability.
Independent unpacked git archives from f9409c9d; installed CPU wheels
without network, dependency resolution or cache; existing Python
dependencies and pinned Leiden/MAFFT/FastTree, no source checkout
on the CLI import path. 42 Python files identical; three baseline
kernels differ from native, native hashes equal R540. This is a
different ISA target on the same host, not a second architecture.
No JIT means Numba JIT disabled, NOT absence of the C kernels.
High sensitivity still requires a compiled pair alignment kernel.

    python wheel_build.py R657b-all  # 1 core
    python other_reports.py R657b builds --datasets all
    python wheel_replay.py R658-avx4    # 4 physical cores
    python wheel_replay.py R658-avx1    # 1
    python wheel_replay.py R658-scalar4 # 4
    python wheel_replay.py R658-scalar1nojit # 1
    python other_reports.py R658 replay --datasets avx4 scalar1nojit avx1 scalar4
    python wheel_check.py

Use /usr/bin/time -v in the same verified e5c environment as R653
to launch jobs; wheel_replay internally isolates the installed CLI.
R658 jobs 109562..109565. Compare HMM IDs/scores, graph, partition,
final groups, candidate records, alignment and raw tree inventory,
species tree, reconciliation events, confidence, recovery evidence,
HOGs, pair table and re-derived scored sets. Reference validation
comes from simulation_report.audit, not merely the printed F1. No
timing claim. 11 focused tests passed including digest substitutions,
backend identity, duplicate or incomplete runs and misreported scores.

### 04:03 UTC. R659-662, canonical expansion ablation

The earlier 2 x 2 x 2 table predates canonical search order. Its
SwissTrees expanded reconciled p1_c1_r1 F1 .833513 differs from
the canonical .831348. Never compare recovery directly against a
different run as an ablation of expansion. Retain that table intact.
Question for reporting only: holding the canonical HMM evidence,
profile refinement and tree pipeline fixed, where does conventional
candidate expansion help, and how does its effect differ from
optional recovery? Selection remains closed. This is neither a new
option nor a timing experiment. No further parameter fitting.

- R659: Reconstruct the original partition *exactly*, verify each
  archived expanded family is the recorded union of intact seeds.
  Verify canonical order, gene universes, species/input/edge hashes,
  ambiguous families requiring a tree and reusable raw tree identities.
- R660: For each input run native e5c Phy from the fixed Seq products
  WITHOUT satellite expansion. Reuse only verified raw unrooted
  trees from identical protein sets under the same sequence, aligner
  and model hash. Recompute all changed trees; rerun species inference
  and reconciliation. No constraints borrowed from expanded inference.
  Record a failure if the original groups cannot support a tree.
- R661: Positive controls with the expanded families and their original
  constraints must recover the full R002 native groups and pairs.
  No copied predictions, no supplied guide. R662: evaluate identical
  cohorts; report sequence membership, unexpanded reconciliation,
  provisional expanded closure (not orthology), expanded reconciliation
  and optional recovery separately. Marginal effects are descriptive
  and ordered, not independent gains. YGOB post-selection context only.
  Storage ~16 GiB allowed; free ~374 GiB; respect R541 priority.

### R659 result and conditional R663-666, 04:10 UTC

The first local dry check supplied short tool names instead of the
resolved native paths used in the raw-tree hashes; the actual
phylogeny config validator resolves both, no match relaxation. R659
jobs 109597..109600. All candidates are complete unions of the
recorded seeds with unchanged search and graph, every expanded raw
tree has a matching hash. Original vs expanded marker counts:
OB 200/200, Three 42/28, QfO 18/25 and YGOB 200/200. Even equal
counts represent different families. 4213,10411,14372,350 new
trees required respectively. R660 YGOB/Three/QfO 109609/614/613
and OB 109615 after Three. R661 YGOB 109608. Verify pilot before
adding further R661. Both methods call unmodified e5c inference
and replace only the read-only raw tree cache location; native
input hash matching remains active. No timing claims.

Prospective reporting extension before seeing *any* new scores:
R662 six outcomes: original or expanded sets before and after
reconciliation, recovery Seq and Phy. Pair changes, coverage and
uncertainty per R000. For successful R660/R661 comparisons, check
guide mediation with the two off-diagonal cells R663 (original
family trees under expanded guide), R664 (expanded family trees
under original guide). Use the identical raw trees and constraints
for both guide choices. No guide estimated from reference labels,
no speculative extension to a new production policy. Re-run
native reconciliation with the alternate supplied tree, verify
topology, branch provenance and output inventory, no realignment.
R665 decompose change by both orders (fixed guide vs fixed family
sets) and retain adverse interactions. R666 verify R660 QfO scores
against the pinned offline evaluator where equivalent. Crossed
products for mechanism only. New scratch budget <15 GiB in addition
to earlier 16 GiB (362 GiB free; original QfO Phy directory 2.9 GiB).
No influence on parameter selection, these are not new holdouts.

### 04:17 UTC. Installed package and ablation protocol

R658 three groups of six identical (109562,109564,109565).
No-JIT large case running. R651 completed. R652p7 running.
R659 reconstruction table and R660..R666 scripts recorded
prior to assessing any ablation. 1013 tests plus 6 focused offline
submission tests passed (first adversarial fixture corrected to
supply a change rather than a merged table record). Positive
control pilot and original YGOB under way. No presumption of
successful runs; use recorded receipts, not a queued design.

    python expansion_inputs.py R659-D
    python expansion_phy.py R660-D original
    python expansion_phy.py R661-D expanded
    python expansion_outcomes.py R662-D
    python expansion_guide.py R663-D original
    python expansion_guide.py R664-D expanded
    python expansion_cross.py R665-D
    python expansion_official.py R666

D = ob, three, qfo, ygob in original e5c environment. Collect
with other_reports using --datasets ob three qfo ygob, and
respectively sources, trees, trees, 'cells differences', guides,
guides, 'cells differences effects'. R666 is a separate QfO
official assessment under recall_20261225/official with one fresh
offline work directory. Keep Nextflow record and logs.

### 04:27 UTC. R653..654: simulation comparison

All 160 OrthoFinder 3.1.5 runs completed, exactly 80 in each
independent product. 109496 rederived reference and overlap counts
with both OrthoHMM2 arms for each case. The 20,000 paired
seed-block resamples preserve simulation-condition nesting. One
realization per tool per input, no claim of inter-run stability
or timing. Mean signed differences from the corresponding
OrthoFinder3 configuration (fractions; 95% percentile limits):

    70 cases                     control    recovery    OF      recovery - OF [interval]
    Seq F1                        .86830     .89340   .91263   -.019230 [-.029163,-.009890]
    Phy F1                        .91081     .92969   .93616   -.006467 [-.016724, .002551]
    Phy precision                            .99703   .99542    .001614 [ .000437, .002761]
    Phy recall                               .89607   .90591   -.009841 [-.026112, .004578]
    Separate 10 larger cases
    Seq F1                        .93053     .95108   .94017    .010910 [ .000461, .021827]
    Phy F1                        .99153     .99198   .99074    .001236 [-.008355, .015895]

The interval covering zero does not establish equivalence. Under
divergence alone Phy dF -.03682 [-.07059,-.00849]; missing20
+.00951 [+.00523,+.01386]. Seq divergence with turnover dF
-.06208 [-.09962,-.02875]. Do not tune on these effects. Of the
4,779 true pairs added across primary Phy cases 3,812 are in
OrthoFinder3, 967 absent; 62 original truths were lost. False pairs
+42, -35. Counts are sums across conditions, not weights in the
averages. The one-family concentration noted previously remains.
R661 YGOB 109608 verified exact including 533,892 native pairs
and 1,565 cached raw trees, fresh species guide. R661 serial
109662..664 in the order QfO, Three, OB.

### R667-670 prospective, no reselection

For the ten-way comparisons, the original score panel is verified,
but the R330 paired error decomposition covered only OrthoFinder.
Check all other retained calls directly. No new competitor
inference needed. R667 rehash all 24 raw sources including both
OrthoFinder3 products. R668 reproduce all 40 P/R/F1 triples before
using overlaps (R330 tolerance 1e-11, report the actual maximum
difference). Do not discard unassigned genes, change units, or
assume overlapping Broccoli groups form a partition. Preserve
official OB weights, within-marker Three, native submitted QfO pairs.
R669 paired uncertainty vs eight methods and frequencies of
frontier membership for *cluster-resampleable endpoints only*:
OB RefOGs, SwissTrees reference families and BUSCO groups; same
20,000 bootstrap draws and seed 61125 within each for all methods.
Conditional on predictions, not a general superiority test. No
interval from reweighting individual pairs, no VGNC/TreeFam-A
pseudo-replicates, no pooling with correlated QfO strata. R670
summarize jointly held and exclusive reference support among
recovered calls. Never use any external calls for inference.
~360 GiB free, estimate <2 GiB writes; keep 200 GiB reserve.

### 04:39 UTC. R658 and R660..665 YGOB verified

All 24 wheel checks pass, no missing cases, all repeated file
fingerprints, products, scores, pairs and reconciliation outputs
matched R150/R152. No attribution of CPU timing to JIT etc. as
the matrix changes more than one factor. No evidence about ARM.
R660..665 pilot YGOB 109609 109608 109679..109682: unexpanded
Phy F1 .916790, expanded .922337, recovery .925499. Unreconciled
closure after expansion worsens membership F1 .820386 to .814315.
Different marker sets, all 14 internal non-root species clades
shared. Guide swaps no effect. Expansion dP -.005672 [sum of
both order effects averaged], dR +.015529, +9272 net TP;
recovery further dP -.000684, dR +.006696 +3998 TP. Do NOT
conflate these increments or generalize from one lineage.
R667 109666: all 24 sources present. R668 109667/8 passed, 109672
still running. All 1026 campaign tests pass, including overlap,
multiplicity, score precision and resampling direction.

### R671/672 proposed: distinguish direct evidence loss from family separation

The R654 comparison identified divergent histories as the main
residual transfer problem. Post-selection explanation only.
Repeat the R003 exact directional trace on all 80 used cases,
R147..148 truth probes only, no new simulations or fitted
weights. Require identical initial HMM and graph files between
all four CLI results. Check the full native target background
and the first 100 candidates vs prefixes of 5000, exact hit
flags and scores. Also rescore outside the prefilter as a diagnostic,
not as an inferred call. Account for indirect graph connectivity.
For each true relationship and mode reproduce the R653 3-bit
membership pattern (control, recovery, OrthoFinder). Separate
the latest joint opportunity for lost relationships from marginal
stage overlaps. Report counts for all histories, not just improved
ones. Explore OF-only calls and joint omissions without allowing
comparator data into predictions or re-opening any acceptance gate.
Reserve <1 GiB, >350 GiB free.

### 04:46 UTC. R667..670 ten-way support

R668 109672 finished; 40 peer triples, absolute error at most
4.31e-12. R669 F1 difference vs OrthoFinder-Phy on OB +.01989
[-.03844, +.08603], SwissTrees -.01229 [-.06259, +.04080],
Three -.06085 [-.07859, -.04470]. Recovery Phy on the P/R
frontier for 99.34%, 93.42% and 0% of within-endpoint draws;
best or tied F1 for 69.365%, 27.595% and 0%. Only 18 SwissTrees
units. Family bootstrap estimates conditional on inputs and
analysis, not probabilities of a universally best method.
R670 every Phy positive added (240/2449/76/1696/676) also has
at least one peer; 13/20 OB and 85/91 TreeFam-A false additions
also have peer calls. Agreement alone is NOT validation. See
spectrum for calls lost or jointly absent too.
R671 109720 passed on the ten larger histories; 109731 final
set diagnostics in progress. Selection unchanged.

### 04:51 UTC. R671..672 post-selection diagnostic

109720, 109731 traced 284,492 true pairs including all eight
presence patterns for each mode per history. No lost states or
different early checkpoints. Pooled counts, not R654 case means.
Of 20,785 unreported Phy positives (70 cases), 12,847 would not
reach direct significance either way, 7,419 have significant
scores if forced but no reported direct hit, 519 have direct hits.
577 co-candidates. For 6,137 positives recovered by OrthoFinder-Phy
alone vs R138, 4,973 have unobserved direct significance, 4,886
of these outside the same component and same candidate. 488 are
co-candidates. In the ten larger cases 1,513 of 1,597 analogous
misses are already co-candidates. No causal attribution to either
step or claim for general biology. Counts refer to the primary
hit checkpoint (recovery has a separate, targeted search). R672
reports membership in saved graph, not the intermediate R005 graph.

### R673..677. Experimental limit of relaxing the primary filter

Can these direct hits actually help after downstream inference?
Use only development-exposed R099/R102/R108 73261101..105, 35
histories. No holdout runs, no searching settings or nominating
candidates. R673 inventory, pins and diagnostics. R674 fresh
R138 CLI instrumented with original prefilter. R675 append all
extra candidates of the one shared occurrence filter (same top
100 cap on the extra set, no eviction). R676 score every query
against every target with standard band, keeping R675 candidate
prefix. Deliberately retain both prefilters in the exhaustive
control to preserve order; this is NOT an efficient backend.
Full target calibration, both directions and self searches; do
not change the secondary search, graph, family recovery, tree or
reconciliation settings. 35 cases x two modes x three arms.
Require all R674 primary hits and scores identical to R102 and
preserved by broader arms; verify full coverage/exhaustiveness,
call sets, status, cost, marginal P/R and TP/FP movements. R677
summarize paired case means over jointly successful histories,
marker failure counts plus all-attempt summaries giving abstentions
zero recall and F1, not zero precision. No tuning on R137, R149,
R150, R151, R152, YGOB or fresh transfers. No change to release.
Cost: 38,824,318 directed evaluations in the exhaustive arm, likely
<5 GiB new storage with ~351 GiB free and >=180 GiB R541 reserve.
Pace to avoid flooding Slurm or concurrent inference oversubscription.
Tests and direct verification before code commit.

### 04:56 UTC. R673 inventory and argument handling

35 R102 histories, access limited to already explored cases. R671/2
tests, 1028 full suite, 7 more filter-specific. R674 109769 and
R675 109770 stopped before inference: R138 main(argv) ignores argv
and calls parse_args() on the process. Preserve these logs and
receipts, correct the invocation only and pin the new paired code
in R673b. Fresh R674b/R675b and R676.

### 04:59 UTC. R661 positive controls and R673b identity

R661 109608 109662..4. Expanded positive controls exact for all
four cohorts. QfO 5,953,050 accepted ortholog pairs; native
83ff64afcc8ee292ad6bddb7b2e25903d9dfcec7d9475f1d7651dfcf6c4893e7.
R660, R541 C both still running. R673b 109775 plan byte-identical,
corrected wrapper removes the experiment label before CLI parsing.
Eight filter-specific tests pass. R674b R675b R676 in two
afterok chains, 109777/109780 and 109783..795, 4 physical CPUs
10 GiB allocated per 7 cases. First base search 29,790 candidates
and 4,416 hits in both modes; R675b first Seq 251,826 candidates
and 4,416 hits. Cost inferences limited to within-panel diagnostics.

### 05:04 UTC R677 verification and R678..680 compact replay

R674b/5b first shards complete, R676 and later shards active.
R677 109801 afterok both tails. Cross-check numerical evidence
and sets from raw outputs, candidate counts and nested scores.
Report all attempts and paired complete cases, preserving failures.
Extra direct nominations not in the true set can include genuine
homologs; they are not necessarily false ortholog calls.

R678 regenerate R562-compatible contingency rows by scoring unit,
including weight divisors and macro priors. No family labels or
raw predictions. Include independent pre-refinement and R543
calibrated-network joins by iterated bipartite reachability. Require
exact recovery of R560b and R562 scores within 1e-13. R679
reconstruct bounds and thresholds from the counts alone; include
the numerical cost of crossing a fixed family boundary in the
pooled endpoints where it is identifiable. R680 verify the
central summaries and times with no raw paths, using only tracked
records, including a fresh export without the application tree.
Predictions and scientific decisions unchanged. <50 MiB new
research data with >345 GiB available.

### 05:13 UTC. Portable evidence R678..680

109810..109812 independent bipartite re-check passed. All 91 units,
80 scenarios and 16 aggregate summaries reproduced to 1e-13 from
compact counts. R680 two identical ZIPs (Python 3.10.13, NumPy
2.2.6, 103 files + SHA256SUMS, SHA256
4034d919b6bab3dd96c31afb36ba114901fe6721f677a4efb5a4d4b50ce7ddb4).
Extracted into a new folder, removed PYTHONPATH, pointed OH_ARCHIVE
to a nonexistent path, Python -B. No input directory or application
required. This is derived-table arithmetic, NOT replay of scientific
predictions. Includes the current BEST_CONFIG, so regenerate once
deployment and publication reporting are finalized. 1047 campaign
tests passed with R138, 4 warnings. R677 readback 42 observations
on first development shard, 42 pairwise contrasts (3 arms).
Keep launch 109801 after the last shards.

### R681..682. Reproducibility crosswalk

Audit first-parent Git history through the next recording commit:
the research column denotes the development base plus working
scripts, not necessarily a checkout of the committed script. Link
every registered experiment at a fixed snapshot to its original
entry, most recent edit, actual code introduction, output table
versions and any changes. Keep provenance and absent conditional
experiments explicit. Do not infer what exact source bytes ran
from a later tree. Prefer raw job receipt hashes wherever available.
Check both source and application histories. No new inference.

### 05:19 UTC. R681b verification and R682..685 provenance

R681 109818 failed: Git scoped the specified root tree to the
working subdirectory; the corrected --full-tree version passes
109819. Through 9d045900 there are 118 research commits plus base
and 17 application commits plus base; 778 experiments, 1,825
tracked result assets and 1,133 script versions. This distinguishes
the script in a committed snapshot from a receipt. Two placeholder
names without files refer only to 4 explicitly rejected conditional
runs (R362..364 and R451). Do not create code for skipped runs.

R682 link results/R*/verified.json through job 109775 to the
timed wrapper (where logged) and committed source SHA256s. Only
count an exact execution-script match when the receipt has the
hash of a version of that script, not just some other import.
For preliminary unknown code fields check application code too
(e.g. R322), unlike the initial R681b research-only index.

R683 replay screen_sparse.py OB/Three --source R042 (original
R043 archival script hashes absent for those two shards). R684
replay screen_risk.py OB/Three/QfO R113 under trial10 (R112b
dev-reader update documented). Use code at 9d045900. R685
require exact scientific cells including scores and event counts,
plus per-array identity of R043 data. No timing comparison.
R478 retained as a draft and rerun R478b, R560 likewise R560b;
R644/b are failed draft audits and R644c is the only reported
version. Never claim script identity for uncommitted drafts.
R683/684 <100 MiB vs 349 GiB free. Not for model development.

### 05:25 UTC. R682..686 evidence review and last gaps

109827 R682 top-level 1,360 exact out of 1,657 finished
results/R*/verified.json through 109775. R686 109836 checked
selected hash-bound children (including final simulations and
external synteny). +253 exact. For R507..509 the wrapper name is
from the registry, its digest from the recorded manifest. This
is not a completeness statistic for every execution, every script
import, all data, or the scientific record. 44 left: seven
versions with committed replays, four failed R644/R644b leftovers,
eight with no attested code, 25 with an import recorded.
R683 109822 109824 and R684 109823/825/826 complete. R685
109829: seven study comparisons (these five and R478b/R560b),
557 rows, 12,579 non-cost cells identical plus nine byte-identical
binary archives; 12/17 products byte-identical including all fields.

R687 check supplementary bindings for R033c guard, R100 pilot,
R233 verification_build, R349 binding and R538 GNU logs. Do not
repeat speed measurements; require the stated SHA or explicitly
report a gap. R184-three matches R184b; R195 is superseded by
R195b, NOT an equality claim. R688..692 separate fresh replays of
R002 native baseline, R022 parallel copy, R203 residual,
R366 context identity and R420 dual assignments where earlier
metadata alone is insufficient. Compare all scientific fields and
arrays to prior, including original raw counts, excluding times,
memory and job ID (R693). Two or three serial streams only, 1p,
no timing comparison, estimated <500 MiB, 348 GiB free.

### 05:35 UTC. R677 search intervention and R693 receipt adjudication

109801 verified 210 attempts in 35 previously exposed histories,
including identical primary controls and checks on broadened
prefixes. R674b/R675b/R676: 1,275,655 / 11,438,594 / 19,412,159
directed candidates per mode; 159,613 / 185,257 / 194,043 hits.
Seq complete 35/35: one versus base dP -0.015171, dR +0.035635,
dF +0.017562; all versus base -0.015796/+0.041409/+0.021133.
One adds 3,731 TP, 2,532 FP; turnover alone adds 97 TP and
1,396 FP. Phy 31/33/33 completions; 31 jointly completed one
versus base dP +0.000166, dR +0.027717, dF +0.018499 (two P
losses, four F losses); all +0.000002/+0.032197/+0.021238.
One adds 2,720 TP (1,171 newly significant directly, 1,518
without direct hit, 31 previously direct), 43 FP, removes 98 TP
and 54 FP. Across all attempts, Phy F1 with abstentions zero
0.846144/0.904276/0.906860; precision undefined on abstention.
The change is upstream, not solely a direct edge effect.
Among three paired divergent Phy outcomes one adds 1,139 TP
without adding FP, +0.130430 recall; median ratios candidates
9.728, hits 1.540, search CPU 2.050, total CPU 1.067, elapsed
1.103. For three paired divergent-turnover Phy outcomes, median
total CPU 1.125, dP +0.000462 averaged but one P decrease.
Overall paired Phy one/base median CPU 1.018 and elapsed 0.983;
Seq 1.169 and 1.043. These small, concurrent diagnostic runs
with instrumentation and two prefilters are NOT scaling timings.
The improvement in Phy on divergent histories is worth further
prospective validation outside the selected method. Not an
excuse to tune on confirmation cases or replace the release.

R687 109852: nine explicit bindings, four job logs, three R100
hashes present alongside results only. R688..692 109837..851,
R693 109867. Fifteen additional replays match all 27 products
including 28,521 noncost cells from 1,011 tabular rows, 12
binary files (including baseline pair keys) and three sets of
endpoint summaries.
R693_summary: of 1,657 results through job 109775, 1,360 top
level + 253 nested + 9 explicit + 4 job log links, 23 scientific
reproductions, 3 R100 co-located but not bound, 5 failed or
superseded (not evidence). A reproduction does not retrospectively
authenticate the original source. Includes no private credentials
or external job history. Seven focused tests and all 1,054
research tests passed against frozen01.

### R694..695. Conditional uncertainty of aggregate comparisons

R669 estimates individual endpoints, R273b covers weighting.
Does family composition change the relative conclusions on the
five-score, three-primary and dataset-balanced means or mean
rank? R694 regenerate e5c control and R138 counts per matched
unit from R492/222, verify recovery exactly against R668.
Do NOT resample individual pairs. Keep VGNC and pooled TreeFam-A
fixed; no inferred units and no synthetic uncertainties for them.
R695 20,000 independent multinomial resamples within OB, SwissTrees
and Three Kingdoms, same families across methods, modes and arms;
use distinct deterministic RNG streams via SeedSequence(61126).
Preserve weighting, half-errors, smoothing and SwissTrees eight
decimal reporting. Exact ties get average rank. Recompute all
scores and ranks in each ten-arm panel (never mix control and
recovery as competitors) and primary F1-vector dominance.
Report conditional central 95% ranges, changes vs control,
recovery versus each of eight peers, frequency of reaching
the five-score and mean-rank targets jointly. Also delete one
eligible scoring unit at a time; do not refit or infer score
robustness on unexamined inputs. Post hoc stability only, not
a population CI, noninferiority test or a selection rule.
R694 1p per dataset, expect <5 MiB new vs 340 GiB free.

### 05:42 UTC. Conditional comparison after selection

R694 jobs 109890..892 had the e5c environment, missing a
recovery_evidence import; stopped before scoring. R694b
109896..898 frozen01 present, unchanged raw calls. All 686
recovery unit counts match R668 and all 686 controls link to
the canonical panel. R695 20,000 paired draws condition on
unchanged VGNC and TreeFam-A. Interpret as descriptive stability
of these scores under varied OB, SwissTrees and BUSCO composition,
NOT a full uncertainty interval. Mean F1 vs control Phy
+0.031626 [0.027725,0.035799], Seq +0.053717 [0.048962,0.059027].
All 343 deletions individually retain positive mean F1 changes
and lower mean rank. Under resampling, lower rank in 99.79%
Phy and 100% Seq. Recovery Phy remains behind OrthoFinder-Phy
on five scores (-0.044861 [-0.061252,-0.027922]), primary mean
-0.006893 [-0.033431,+0.020918]. Zero joint target hits for
either recovered mode. These contrasts are conditional on the
fixed difficult endpoints as well as all prior model selection;
not a basis for promotion, tuning or p-values.

### R696..698. Independently usable reconstruction checks

The compact audit proves reported arithmetic but cannot verify
new inputs or outputs. Document a standalone standard-library
check for orthogroup, graph, direct search, seed, tree and native
pair file identity. R696 record exact input digests and product
rollups for both modes and control/recovery across the nested
4/8/12 OrthoBench designs, QfO, Three and YGOB. Cover nested 4/8
using timing block A, full biological cases using canonical e5c
and frozen R139..146. Hash all scientific products, with a
separate hash for recovery evidence when applicable. Cross-check
against prior validation when available. R697 compare compact
references with independent ledgers and confirm contributor
revisions and common inputs explicitly. R698 verify every nested
block B/C, with the exported check; no new inference. Tests cover
missing/extra inputs and changed or mismatched scientific files.
No timing comparison. Read-only access to subtrees of the archive;
no writes to scientific directories and no reference data exports.
Allow <30 MiB new, 330 GiB free. Single-core post hoc audit.

### 05:56 UTC. R696..698, software and expansion update

R695 standalone passed, full test collection detected a name
collision with speed_campaign/panel_stability.py. Renamed this
new analysis to aggregate_stability.py; full table replay identical
and 1,058 tests passed. With R696..698 tests: 1,066 passed,
4 warnings. Portable offline replay with raw paths disabled passed
including R695 and R697. Verification-only standalone command on
R179A02-ob4-seq passed. The control/optional and Seq/Phy labels
are checked in each script. R696 operations 109938..43, 24
settings and 130 per-design proteome entries (nested overlap).
644,446 scientific file instances, plus direct recovery evidence
where applicable, and exactly one primary search and edge hash
per design. R697 compared references against all 36 R179 receipts,
8 R222 and 24 score rows. R698 109957..959 24 commands (all
B/C inputs, independent product check) 400,184 files, separate
evidence, all matched. Not counts of unique biological experiments.

R660-three 109614 and R662..665-three 109692..695 complete.
Original 5,141 TP, expanded 5,685 (+576/-32), recovered 6,361.
No observed BUSCO FP. Of +544 TP, changing families adds 528
or 529 and changing guide adds 15 or 16. Four differing clades.
Do not conflate weighted contributions with physical pair counts.
OB 109615, QfO 109613 in progress. R541C search step reached
100% but not end-to-end completion. Free 326 GiB. No deletions.

### R699..701. What does medium confidence mean?

Post-selection, descriptive only. Report evidence composition
and raw TP/FP counts among high and medium native calls and,
separately, medium cross-source joins (hmm_complement and
hmm_island). A high native call can include a bypass and need not
denote a particular tree event. The recovery table lists support
for a FAMILY assignment, not an independent score on each pair.
Test whether direct primary HMM coverage distinguishes the
mechanisms. Count significant primary directions (0, 1, 2), not
reciprocal best hits, excluding the secondary stage. Do not change
the calls or choose a new operating point. Account for retained,
added and lost native pairs from the matched control and recovery
arms. Validate row-by-row confidence alignment and gene ownership,
and reconcile scores and the recorded cross-family count before
reporting. In particular, no inference of negatives from absent
QfO annotations. Do not count within-source calls in joined
families as cross-source evidence.

R699 use all 80 previously scored simulation histories (70 final,
10 16-taxon) checking every call against R653. R700 use all three
QfO references and native tables, against R492 and R696. No new
score for YGOB or Three; those are group endpoints. R701 report
descriptive raw counts and proportions, with family labels and
simulated seeds not interpreted as independent pair observations.
For pooled simulation proportions resample 20,000 seeds synchronously
across conditions within phase (seed 61127); report defined draws.
QfO raw counts are not official macro P or estimated population
error. No optimization on this comparison or on confirmation seeds.
Allow <100 MiB, 325 GiB available; 1p/shard. No CLI rerun.

### 06:07 UTC. R699..701 readback, R702 broad stress design

R699 109986/987 and R700 109988. R701 all 80 cases agree with
R653 transitions and QfO with R493. Of 4,821 new final calls
4,779 are TP and 42 FP (pooled PPV .99129 [.97823,.99929]).
4,744 from HMM complements, of which 4,618 have no primary hit in
either direction. All 42 added errors are complements, 33 divergent
and nine divergent-turnover. 99 additional-large calls, all TP.
Neither simulation phase uses hmm_island. QfO 6,852,974 reported
Phy pairs (5,953,050 before), 1,073,749 additions. Of those,
842,743 complement (788,666 no direct), 142,657 isolated copies
(134,115 with two directions), all medium confidence. VGNC evaluates
only 2,449 additions (2,393 isolated), SwissTrees 76, TreeFam-A
1,787 (1,696 positives; 17/91 false additions complement, 72
island, 2 native). Do not interpret these small subsets as genome-
wide rates. R484 and R180 address isolated-copy transfer separately.
No cutoffs changed; no unlabelled calls counted as errors.

See BROAD_PROTOCOL.md before data generation. Estimate <16 GiB,
320 GiB free, 180+ GiB reserve. R702 register 8 new histories, R703
generation, R704 frozen production arms, R705 OF v3.1.5, R706
audit and R707 paired reporting. No retuning. No data generated yet.

R702 110008 locked 192 attempts and driver hashes, receipt
fcf474ed7b3a2e8478386910e1d18e85c318e10be9270734da789f9b342d4df7.
Roster, order and hash tests passed. Commit and push before data.

### 06:31 UTC. Deployment retry and R703..709

77b5780c published before R703. R703 110009 and 110014..20 made 8
histories and verified nesting; 480 loci, 40,455 genes and 993,970
positive pairs across the 48-taxon projections, 42,851 genes and
1,118,241 positives across the full inputs. See BROAD_PROTOCOL.md.
R704a/705a 110012/110013 stopped on a missing Python binding for
pin_cores before any inference, creating no trial output. Preserve both
logs. Broad_launch supplies that one binding temporarily (the original
module object, identity asserted; test_broad_launch.py), calls the
unchanged locked driver. No scientific argument or trial order changed.
All 192 fresh executions use the original R702 plan. Two OrthoHMM
queues and one OF3, afterany on previous seed within queue; R706
requires the signed inputs and all 24 attempts on the same seed.

    # S is the R702_jobs.tsv sha256; i runs from 0 to 7.
    # python -u under /usr/bin/time -v in Slurm; frozen01 FIRST,
    # then head35/new, research, campaign. Physical cores, 7/12 GiB.
    broad_panel.py R703-p$i $i $S   # 1 CPU
    broad_launch.py R704-p$i $i $S  # 4 CPU (110023/25,110036..41)
    broad_launch.py R705-p$i $i $S  # 4 CPU (110024,110042..48)
    broad_audit.py R706-p$i $i $S   # 1 CPU
    # collect each stage before broad_report.py

Record the controller receipt and scripts, not the data, in Git. Use
the native pair calls for Phy. The sensitivity denominators in the
paired report are distinct from mean positive fraction among active
histories (or pooled counts). R705 group structure uses the original
OF partition even for Phy, not a claimed root-HOG comparison.

R541C 109282 failed exit -11, 11,671.74 s wall, 144,282.15 CPU s,
no OOM or affinity violations. Production retained under
production/failed_109282_R541C-qfo-seq. Never treat as a timing.
Retry 110010 new folder with PYTHONFAULTHANDLER=1, same frozen
recipe as 109282, no re-use. Changed only our pending 109283
dependency to afterok:110010. No changes to the pinned runner.
109281 R542-ob was successful. The enhanced reporting variable is
outside the manifest's fixed list; this is not a timing comparison.

R708 110027 one-core recovery_replay.py R708-qfo verifies primary
scores, names, taxa and 90,687,327 hits vs the R144/R222 receipt,
the exact 25,589,894-edge weighted graph and assignment of every
gene to 391,680 groups vs R001. Release f9409c9d (release01 first).
The last persisted scientific artifact precedes recovery. No Python
trace for 109282, so do not infer the precise cause. R709 commands:

    recovery_replay.py R709-c12 $P
    recovery_replay.py R709-c32 $P

P = R708_jobs.tsv sha256. Use respective physical cores, 18 GiB,
OMP_NUM_THREADS=NUMBA_NUM_THREADS=4 as in production, fault traces
enabled. Outputs go to a new diagnostic directory. 110028 verified
all eight counters and the 310,151-group file on 12 cores; 110069
depends on the start of 109283 to give priority to fresh inference.
Reused inputs make these component tests only.

### 06:35 UTC. R706 scheduled; R710b partial reference attribution

R706 110088..92 and 110094..96 afterok on R704 and R705 by seed.
Trial readbacks: complete high-density synthetic native outputs can
still lose precision (seed 73265301, 48 taxa, .98177 -> .95372,
F1 .87362 -> .92641; seed 73265302, 49 taxa, .98509 -> .98464).
These are interim checks, NOT compared across seeds or used for
optimization. Summarize all seeds with R707. One vote per seed.

R710 110080/81 stopped without scores (annotation uses integer,
tier_report.states checks for the serialized support class). R710b
formats the column and rechecks both transfers from raw outputs
and reference mappings, 110084/85, frozen01 env, one CPU, 5 GiB,
transfer_channels.py {plant,fish}. No parameter or inference change.
High-confidence within-pillar additions (TP/FP as defined by R510):
AtAlpha 154/7, TGD 350/13. All 20 added disagreements in complementary
joins without significant primary hit in either direction (151 and
339 agreements respectively in the same class). Six more agreements
from one-direction joins. Eight TGD agreements are changes to native
within-source calls. One high-confidence AtAlpha FP removed.
No isolated-copy cross joins in either panel. Of the 189 plant joins
28 lack a high-confidence label; of the 865 TGD joins 510 lack one.
In all pillars complementary additions are 178/11 and 816/47. Not a
reason to discard the entire channel, nor to treat unlabelled pairs
as correct. Conditional on provider's sampled duplicated loci.

### 06:46 UTC. R711..713 measured work vs timing comparability

No new predictions. R711 110113 trace_cost.py 1 CPU, 4 GiB.
R696 binds 16 complete CLI records for R002/e5c44d89 and R138
on all 4 full panels. Transfer checks also retained per-process
trace files from six of these (instrumented controls QfO, Three,
YGOB, both modes). Read and aggregate them afresh with the pinned
profile_cli.summarize, validate profile.json, the scientific file
rollup, all raw hits, scores and all four Leiden pass fingerprints.
R711_passes.groups and weights are hashes, edges a count.
No raw OB worker trace in this panel. Never substitute these times
for formal paired benchmarks. Report R711 kernels as *inclusive*
instrumented durations; expand_profiles has children, and a process
timer misses its spawned workers. Max_width is compiled capacity,
not actual lane occupancy. Extra profile calibration is not counted
as prefilter candidates (630,895 additional scores in QfO).

R712 stage_costs.py. For each of 165 evidence/membership rows use
a reference to the broad timer only; the same timer can appear on
multiple rows and endpoints. Includes the two recovery-only stages
(separate in R711); not the cost of individual edges or of a gain.
Evidence other than decisions is not scored as a call. Connected is
an analysis of the graph, no production timer. First two Leiden calls
inside clustering, last two inside profile_expansion. Species,
alignment, root, event and reconciliation timings in R711_kernels;
no change to prediction sets until the readback of reconciled output.
The four named per-family step durations are summed, not elapsed:
alignment 85.64%, tree inference 14.14%, rooting and reconciliation
0.22% combined in QfO-Phy. The rooting call count includes one
species tree in these traces. Phy alignment 82.71% on Three and
83.18% YGOB. CPU process timer fractions use seven primary kernel
categories including parsing, not CLI CPU. Control primary prefilter
and Viterbi combined 95.2-97.7% in those categories. Recovery-only
stages in single R222 CLI runs 1.74-2.93% Seq and 0.19-0.73% Phy;
CPU shares reported separately. No causal overhead estimate from
stage fractions or any comparison of unpaired profiles.

R713 campaign_drift.py. The same baseline at 32 physical cores has
identical products in all 3+3 repeats, but all six later windows
strictly separated for wall time (median ratios 1.648-2.705), and
for other occupied core equivalents (1.178-1.542); CPU ranges overlap
(1.232-1.458). Compute medians separately, not as paired ratios.
Differences in host activity preclude an unqualified R138 vs OF3
speed statement. Neither divide by load nor multiply speed ratios.
R178b counts as matched control vs OF3, R179 as matched recovery
vs control. All available in AUDIT.md, no new default.

### 06:50 UTC. R714..716 portable simulation replay design

Can a clean research checkout independently regenerate the 80
evaluated R147/148 cases and verify predictions without access
to absolute archive paths? Precompute checksums from the signed
generation receipts, then run exactly the same selected histories
in fresh, otherwise empty locations. Do NOT access any replacement
seed, use any results for selection, or substitute a changed environment
without documenting it. Verify original FASTA and truth checksums,
then compare portable hashes of the entire truth after canonical JSON
serialization and replacing the family-length location by its relative
name only after checking its digest and size. Never mask any
biological field, list order, sequence, label or digest. Fresh raw
artifact budget <1 GiB on 324 GiB free. Separate readback requires
no original input labels beyond generated truth. No new timing claims.

### 07:12 UTC. R714..718b tests of independent reproduction

R714 simulation_targets.run() verified R147/148 checkouts, original
digests, case roster and raw file inventories before replacing only
the verified family-length file location in the 50 direct documents
(no such field in the 30 derivatives). R715a export SHA-256
29c7fc3728a0c2feccc8cb4d4da351c8c2e3c8ec71947e909bd8014406e845fa
passed in isolation. From that extraction ran simulate_check.py
per AUDIT.md on Slurm (2 cores, 4 GiB per phase, pinned Zombi
checkout and zombi_env_v1 Python, no PYTHONPATH or access via
OH_ARCHIVE). 110170 and 110171 used new paths under results/R715-
{final,additional_large} and reproduced **all** 666 FASTA files
and 80 canonical truth documents: 66,496 gene records, 284,492
positives counted across conditions, NOT independent observations.

R716 (110193) first joint-spectrum check stopped: a sparse Counter
did not equal a dict including explicit zeros. Verified its three
nonzero entries (1777, 8, 61) against R653. R716b (110197)
regenerated_readback.py R716b-all now checks each of 15 keys and
rejects unexpected keys. Separate parsers read the original 480
inferences, using the new labels and FASTA only. Both OF native
directions must agree; Phy is never replaced with a group projection.
All 160 joint error spectra and all 480 scores and structural measures
verified. R716b_counts records portable pair-set digests. The two
orthology modes, three arms and repeated conditions are paired,
not 480 independent datasets.

R717 synthetic_smoke.py R717-all (110195) exercised the installed
R657b native R540 wheel on the regenerated divergent_turnover_73261205
case, chosen as a combined-stress case outside R658, neither new
seeds nor a new sample for estimating accuracy. Four CPU cores,
new directories per mode. Byte identity with R150 on hit fingerprints,
edges, groups, and where applicable, candidate files, alignments,
raw trees, rooted species tree, pair and reconciliation products.
TP/FP/FN 1391/146/1591 Seq, 1527/0/1455 Phy. R718 first export
failed a tuple vs string key comparison in the new evidence link,
before the product check. R718b with corrected keys passes 155-file
archive audit SHA-256
804c3d8f595df085ba373dd22e246deaa81cd16919ee37f68cf2a2e3e5981e4b.
Both independent output checks using the extracted synthetic_pairs.py
and absent archive passed. No claim of speed from these checks.
1090 full campaign tests passed (suite started before the last new
link test); 9 focused including the extra link test passed.

### 07:16 UTC. R719..721 reporting plan (scientific selection closed)

R719 combine existing full-precision contrasts for the two R138
modes versus e5c44d89. Do not refit anything or pool studies.
Cross-check matched scores from R492/135, R150/152/166/716b,
R158, R510/511, R466 native recovery vs control (not the additional
candidate), R487 recovery vs control. Show added and lost label
counts separately from native score estimands. Use the original
paired interval for each context; no pairwise intervals for pooled
TreeFam-A or linked VGNC. Include all relevant conditions and
explicit pooled-by-seed summaries, scopes and independent units;
count no overlapping points as independent evidence. Do not
promote any change because an interval includes zero. R720 audit
procedures for interpreting transfer and precision costs; no
averaging of development and stress conditions. R721 verify
separate official functional metrics/coverage composition R175,
no substitution for a benchmark F1. R702..707 due later separately;
never allow one difficult or unfinished benchmark to disappear
silently. No publication edits before validation. Compact records
only; negligible storage (<10 MiB) vs ~318 GiB free.

### 07:26 UTC. R719..722 label movements, functional coverage

R719 validation_register.run(): 54 same-mode contrasts at the R138
freeze. These are not independent observations: condition means and
seed-cluster averages use the same runs; order tests share genes,
scopes and seeds. Transcription verified using R716b and the raw
movement and interval tables. R720a raw re-read: family_movements.py
R720a-{ob,three,qfo}, jobs 110208..210 in series (1 CPU, 6 GiB),
matched R694b and R668 family-wise. 70 + 255 + 18 units x 2 modes.
R720b precision_balance.run(): for each eligible ratio T/S,
P1-P0 = [(1-P0)(TP_added - TP_lost) - P0(FP_added - FP_removed)]/S1.
Use weighted counts for OB, pseudocounts for tree references, and
average at the native level before official rounding. Recall terms
use the corresponding reference size. Union columns are the score
of retaining control labels in addition to all new calls, not a
consistent tree or tested method. Matched development Phy marginal
OB precision raw 240/260=.92308 vs weighted .88444. Phy TreeFam-A
P .95933142 -> .95956510; a union would score only .9585122.
Also Zombi_70 Phy union P .9967345 below control .9969240 even
though actual P .9970307. Removal of prior calls matters.

R721 functional_balance.run(): checked evaluation receipts via
R175_identity, R175_scores, R175_composition and R492; reconstruct
raw averages from unique and retained means and verify within
1.01e-8 of reported scores. GO/EC both-scored counts Seq
139018/185160, Phy 82194/115979, values unchanged. GO changes
+.000139/-.003109 and EC -.006666/-.009344 arise from composition
rather than differences in scores of pairs present in both sets.
FAS score differences -.017809/-.017558 are unmatched: only 117
and 2359 common scored pairs. No test of functional noninferiority.

R722 clean export 176 files passed with NumPy and no raw data
(4f89bc9c3b9a587fc5360b332d8151d384f4706b53b9ce3fdcc7cf540eca5f25).
R645_envelopes/examples/sources included to preserve empirical
tradeoffs; R719,720b,721 regenerate directly. 10 focused tests passed.

### 07:32 UTC. R723..726 clean-reader portability, not method selection

R715 operated with the original environment; R658/717 used a
locally optimized Leiden library in the installed application.
Check whether clean separate virtual environments, the six named
simulator dependencies, and a stock Leiden installation can also
reproduce results. Never alter the active environment. R723 and
R724 confined to new directories, Python 3.10.13, no user packages
or PYTHONPATH, isolated package setup, pip check, inventory,
source and native probes. R724 use a git archive of f9409c9d.
R725 run the two previously scored R715 panels from the R722
extraction with only simulation dependencies. Reuse no scientific
outputs in those generations. R726 exercise stock application
on divergent and turnover 73261201, turnover 73261301 and combined
divergent_turnover 73261205 (union of R658 and R717 cases) x
both recovery modes, compare the scientific outputs to R150/152.
No biological or speed claims from these repeats. Do not regenerate
or infer on any other case, use the new data for tuning, update
a published baseline or disturb priority work. Jobs via Slurm;
<=2 cores for regeneration, 4 for the small CLI runs, allow 3 GiB
new artifacts on 317 GiB free. Keep logs and all failed attempts.

### 07:52 UTC. R723..728 installation evidence and first research synthesis

- 110236 reader_env.py R723-all simulation: pip install succeeded but
  ETE3 could not import six before pip check. Kept failure and setup log. R723b-all
  simulation (110238) added six==1.16.0, no other change; pip and
  import checks passed. R724-all application (110237) passed with
  the f9409c9d source tree from git archive, native kernel probe
  and stock Leiden wheel. R723 and R724 driver SHA-256
  7562f48599392e18862da451a96109cf17e3e7416eaabff8ef81c85a3d7199a1:
  removing the single literal `"six==1.16.0", ` from the SIM tuple
  reproduces it. No change to the application installation recipe.
- R725: 110240/110241 R722 extracted simulate_check.py in R723b's
  venv, additional_large and final with --generate (pinned Zombi)
  --workers 2. R725_cases and R715_cases match byte for byte.
  110242 stock_replay.py R726-all used the R724 executable and
  regenerated R725 inputs with the pinned external aligner/tree
  builder. 8/8 exact: scientific products, sorted pairs and scores
  against R150/152 and R716b. Not evidence of cross-host agreement.
- R727: python report_cards.py verified all seven embedded tables.
  REPORT.md is the interim research synthesis, not the article.
  R728: audit_bundle.py in a new directory, extract and run
  sha256sum -c SHA256SUMS --quiet then python -B portable_audit.py
  with no PYTHONPATH, no user packages and a nonexistent archive.
  185 payload files passed. ZIP SHA-256
  b4df24da92a357d2124212cfc97806d1900ba595ee0e7b8200d3d3feba5da84e.
  This checks retained evidence. It does not run new inference.

07:55 UTC. Focused tests 16 passed. Full frozen01 research suite
1,112 passed, four warnings. R541C retry and R660-QfO still active;
supplementary stress test running. No change to the R138 decision.

### 08:00 UTC. R729..730 source of the same-mode Phy recall gap

Prespecified descriptive synthesis. R330/331/595/644c/670 count raw
events. Raw label counts need not give the order or size of effects
on the displayed recall scale. No use of outcomes in development.
R729 join R005 traces and R644c terminal loss masks to frozen R222
and full OrthoFinder 3.1.5 calls through R668 readers. For each
positive, keep the control's last support category or "control_hit",
independent of the later calls. Record same-mode Phy intersection,
OrthoHMM2-only, OrthoFinder-only and common misses per category and
unit. QfO native pairs, OrthoBench and BUSCO membership; all positives
stay in the denominator. No new predictions. One Slurm core per
input, 12 GiB limits, <0.1 GiB additional space on 316 GiB free.

R730: decompose both recovery minus original and recovery minus
OrthoFinder in pp of reported recall, using fixed official weights
or smoothed family denominators (constant cancels in differences).
R644c causes exclusive; no causality implied. Collapse by control
hit, ineligible, within candidate, earlier partition only, connected
only, direct significant but disconnected, missed potentially
significant and residual weak direct evidence. Include both directions
of disagreement, not only comparator-exclusive positives. R000
paired resampling for OB, Swiss and Three (20,000, 61125, as R669).
Require agreement with full scores and existing uncertainty where
available. No family intervals for pooled TreeFam-A or VGNC. Do not
turn descriptive post-selection intervals into adjustment for
method selection. Keep original P and F1 beside the recall contrast.

### 08:12 UTC. R729..731 weighted attribution

110296/7/8 ('recall_origins.py R729-D' for ob/three/qfo with
frozen01) read back R668 sources, R005 traces and both modes of
Phy output (without and with recovery). 758 nonempty intersections.
python recall_points.py, full positive contingency verification vs
R644c / R670, family totals vs R720a / R668, and R719 / R669 total
intervals matched. R730 sign = recovery minus other. Conditional
intervals in pp, no intervals for pooled/dependent data:
- OB: 4 OH-only vs 5254 OF-only in the connected but never clustered
  class, -10.09 [-16.63,-5.09] of -12.17 total. P higher by 15.79.
- TreeFam-A: 35 vs 5446, -12.43 due to earlier co-clustering without
  a shared candidate, of -20.21. VGNC this class is -2.83 of -5.86.
- Swiss: -3.28 total [-11.04,5.26]; 47 vs 202 in connected only
  (-2.56). Nine lost control positives cost .58 pp.
- Three: 0 vs 339, -4.61 [-6.19,-3.17] from missed passing direct
  comparisons outside the connected components of the original
  graph, of -11.22 total. This does not identify safe added calls.
R731 fresh export as in R728. 188 payload files, SHA-256
4277973a520b2138ceeb0842f0ec01f86960794913630a2c36732c76e91e7eeb.
26 focused and 1122 full frozen01 tests passed (4 full-suite
warnings). No change in scientific decisions, seeds or the live
manuscript. Active R541C and R660, broad correctness jobs ongoing.

### 08:17 UTC. R732/733 validate unchanged example selection

Before reusing any family example, check the ID linkage against
fresh scientific products. These are the three examples used in
the existing text, selected before this campaign. Treat as
illustrations, not sampling or optimization. Preliminary R142/R145
readback suggests that the two parts of RefOG049 now form one
group. R732 check RefOG025 and RefOG049 against membership, source
protein headers and the recovery evidence table, and Family0022538
against root groups, calls, event labels and the earlier supplement
inventory. Record actual source identifiers. R733 recompute all
70 family-specific effects, exact signs and all weighted single-
family omissions from the R668 and R694b counts, including the old
control. No special cases in inference. No change to the manuscript
before final independent validation. One 8 GiB core for product
audit, <0.05 GiB on 314 GiB free.

### 08:27 UTC. R734..735 QfO coverage and conditional similarity

Existing plots used historical pair pools. Check 10 matched pair
sets in the panel with R138 replacing the two historical OrthoHMM2
rows. R734 read the frozen R154/R155 conversions linked to the CLI
by R175, and R667/R668 comparator conversions. Validate cross-species
support per input proteome vs R696, the eight external counts vs the
pre-existing qfo_pair_coverage.json, and the two application counts
vs R492. Check submitted, eligible/assessed and actually scored pair
counts separately. Recover raw functional samples from the original
files and compare each scored set with R138-Phy; no pooling, testing
or assumptions of independent pairs. Check direct hashes where
available, distinguish retrospective bindings. If a sample is unavailable
or does not reproduce, document rather than substitute. No unseeded FAS
reruns. R735 arithmetic recheck using counts alone. No new inference.
One 20 GiB Slurm scorer; <0.1 GiB new data on 312 GiB free.

### 08:43 UTC. R732..736 family and function results

- R732 (110344, case_check.py R732-ob) confirms 13 RefOG025
  members (including human TRAF4) in all three groups. OrthoFinder
  also groups 48 others with them, 624 FP. For RefOG049 (human
  FTCD) two intact families (8,2) joined as Recovery0000962,
  29 to 45 TP without FP. The 16 additions are medium-confidence
  links, not evaluated on a single new gene tree. Family0022538
  remains a distinct example (R732_events). R733 unweighted exact
  wins/ties/losses 23/10/37 to 26/10/34 vs full OF3. Worst single
  deletion of 70 remains RefOG025, -0.504 to +0.121 pp. Not a
  resolved population ranking (R669).
- R734 (110370, function_panel.py R734-qfo) checks 269,751,549
  submitted pair records and 9,914,869 scored records over 30 raw
  samples. FAS actual sample count differs substantially from the
  eligible count, even for 2,744,946 ProteinOrtho scored pairs.
  No re-sampling. All 780 proteome counts available. These are
  records, not counts of independent or distinct pairs across tools.
- R735 local arithmetic: in a preflight the self-overlap GO row
  had remainder 7.28e-12 in a sum of 47,478.86 (one binary64 ulp,
  reordered summation); handle up to eight ulps in an EMPTY subset
  only. No change to scores, thresholds or precision criteria. All
  raw means reproduce at the scoring file precision. OrthoHMM2-Phy
  with recovery covered 616,121 of 984,137 proteins. GO/EC means
  higher than OF3-Phy despite *identical* scores on shared pairs;
  only 262 common FAS pairs. See R735_overlap; ratios vs recovery
  Phy are conditional on both related samples. Score files with
  later hash or retrospective binding identified in R734_scores.
- R736 isolated ZIP SHA-256
  640b711440c59a52801f18c19937f1fbb1b050bf3218cbd67460dc2a8fa025fa.
  200 files verified, nine report tables exact, no archive or
  network access required. Local timed calls reference_influence.run
  and function_summary.run, then audit_bundle.build, sha256sum -c
  and portable_audit.py. Authored against 57579e00. Manuscript
  unchanged pending independent validation.

R732..736 research suite against frozen01: 1,140 passed, four warnings.
R541C and R660 still running, broad studies continuing. No production
changes. Filesystem 312 GiB free.

### 08:47 UTC. R737..739 matched descriptive analyses (post-selection)

Do the unadjusted protein contrasts in TRACE_strata and R162
persist *within* a reference label or the same unordered species
pair? Association only. No refitting, confidence intervals, testing
or rank changes. R737 read the R729 native Phy panel against
R005, plus R003 lengths and composition. Retain all raw positives
for reconciliation, including within-species, and separately
analyze only cross-species positives on every endpoint (not the
official metric). Use the existing thresholds in R006 and R162,
and the following specified contrasts. Focus on length imbalance
and missing primary direct evidence (particularly TreeFam-A and
Three); show all contrasts regardless of direction.

- At least one length <150 or >=1000 vs both 150..999 (separate
  comparisons); shorter/longer <0.5 vs >=0.8; at least one low
  entropy (<3.5 bits) vs neither, unknown residues vs none; QfO
  UniProt "(Fragment)" or "(Fragments)" in at least one input
  description vs neither (unflagged does not imply complete).
- Species path length upper vs lower thirds as in R006. Additional
  proxies: max of the two nearest-other-tip distances (sampling
  isolation), max of two terminal relative excesses (tip branch
  minus mean parent-to-sister-tip path divided by their sum).
  Upper vs lower thirds among cross-species positives, same
  strict lower bound and inclusive upper group as R006. Empty
  groups reported. Not dates, known rates or random sampling.
- SwissTrees differing ordered Pfam annotations, multiple entries,
  upper reference duplication stratum vs their complements.
  Large vs small pre-refinement families (>=150 vs <20); either
  member with no incident primary edge vs minimum degree >=3;
  either Seq singleton vs neither; no direct significant HMM hit
  vs a hit. These last four properties use the control pipeline,
  not independent biological features.
- R738 compare positive retention of control, recovery and
  OrthoFinder-Phy in each group. Also contrast within labels
  (no family adjustment in pooled TreeFam-A; VGNC nomenclature
  labels are NOT independent families) and within unordered
  taxon pairs, separately. Equal weight to each unit represented
  on both sides. Report denominators, lost and gained positives
  and unmatched groups explicitly; no comparison without overlap.
  This changes the estimand; do not treat it as official recall.
  No causal interpretation. R739 independent header and arithmetic
  checks plus audit packet. Reuse frozen products; one core per
  readback, sequential, <=8 GiB RAM, <0.2 GiB new disk on 312
  GiB free. No new learner or default, no unexamined seeds.

### 08:54 UTC. R739 readback, R740 extreme-length opportunities

R737 110376..8 and R738 local: the length imbalance deficit was
present even within labels. R739 validate headers, flags and lengths
using a second parser on the R138 inputs verified in R696, then
read the original trace and native calls as in R729. Partition
R729 by positive lengths, direct evidence and cross-species
eligibility. R740 reconcile those cells to R678 units, R730 scopes
and R737 strata. Keep all false positives and predictions. For
cross-species pairs only, report optimistic effects on official
F1 of adding (i) all missing positives with min length <150,
(ii) shorter/longer <0.5, (iii) either condition, (iv) lacking
a direct significant hit, (v) either length criterion or lacking
a hit, (vi) the complementary cross-species cases and (vii) all
cross-species cases. Also restrict to positives recovered by
OrthoFinder-Phy as a separate indicator of overlap. No method
selection: these calculations use labels, ignore transitivity/
compatibility, introduce zero errors by construction and are not
attainable results. No precision inference. Decompose (ii) by
original evidence to distinguish alignment opportunities from
clustering for the short/long pairs. Earlier censoring and terminal
placement (R302..313) remain the actual experiments. No inference
rerun, temporary files or >0.1 GiB new data, one Slurm core with
8 GiB per sequential reader. R741 combine all diagnostics in a
new isolated audit export.

### 09:03 UTC. R737..741 descriptive evidence

- R737 matched_risks.py R737-d (110376..8), R738 risk_balance.run.
  Across 66 contrasts, retain units having both exposure categories,
  count others explicitly. 185 summaries incl empty comparisons.
  Each matched row has denominator per contributing unit (R737)
  vs total (R738). Equal weight across units, not opportunities.
  OrthoBench distant minus near changes from +8.71 pp pooled to
  -15.53 pp averaged over 66 overlapping families. SwissTrees
  mismatching Pfam vs same, -17.11 pp pooled and -25.63 pp
  within 14 overlapping labels. Upper duplication informative
  between families only; VGNC tertile ties, do not infer equivalence.
  Not directly the R644c sampling cut (median sister and quantile
  over taxa there, mean sister and cross-pair quantile here).
- R739 length_cells.py R739-d (110387..9): second parser matches
  1,678,732 proteins / 768,594,479 residues across 102 proteomes
  and all fragment labels. None of 22 tagged QfO proteins appears
  in a positive example. No inferred annotation-error prevalence.
  R740 length_budget.run: extreme length ratio misses despite
  graph connectivity (no common earlier partition) account for
  3,246/6,144 and 1,994/2,706 cross-species unresolved unequal pairs
  on OB and TreeFam-A. The optimistic all-error-free mean adding
  only <0.5 ratio missing positives is 85.996%; restricted to those
  that full OF3 did call gives 83.766%. Neither is achievable by
  simply changing a length gate (R310). R304 divergent perturbation
  among affected pairs dR -20.99 pp, 9/10 completed Phy contrasts.
- R741 new audit_bundle.build readback with portable_audit.py and
  checksums; archive disabled. 216 files, 10 tables. Local preflight
  corrected R310 bookkeeping assumption: raw unrecovered includes
  within-species QfO positives, eligible excludes these. Checked
  both totals. No rescoring. Digest
  00ab01bade39280756be6afe7538efe8ac751ad24a50cf511a75a6c641f65225.
  Research base e590a0cb. Fresh release runs and larger stresses
  remain independent of these descriptive analyses.

R737..741 full research suite 1,162 passed, 4 warnings in frozen01.
18 individual checks before archiving, 4 more corruption checks
included in full run. Disk 311 GiB free. R541C advancing.

### 09:09 UTC. R742..744 large-panel installation check, implementation only

The R540 package has five exact/accounting differences from R138;
the stock wheel's Leiden binary differs again from the one used for
timing. R726 tested young simulated datasets, not graphs with many
millions of edges. Is the isolated R724 pip build reproducible on
the real graphs? This is NOT a fresh CLI measurement, a public
restart mechanism or a replacement for R541/542. Use a research
runner which injects only (1) canonical high-sensitivity primary
hit arrays at the collection boundary with their original search
counters; and (2) for Phy, the unrooted gene-tree cache reader with
the R138 source directory (membership and input revalidated by
native code as in R661). No reuse of groups, inferred species
trees, rooted trees, annotations, reconciliation or pairs. Keep
replay receipts/logs apart from production. R138 remains the source
for performance claims. Do not include replay stage times or
counters as observations of the primary search or MAFFT runs.

R742 pilot: R179 block A, four taxa, both modes, one Slurm core.
R743: both modes on OB, Three, YGOB and QfO, up to four physical
cores per task, one study at a time. Only if the pilot works.
First verify the frozen stock executable via stock_replay.environment
and the historical run via R696. Check the four Leiden outputs
against R001 for OB, Three and QfO; all study arms must reproduce
the R138 graph hash, singleton count, original counters except
for cache hits and previously corrected singleton telemetry, final
membership, and where applicable candidate files, recovery evidence,
marker alignments and tree, events, pair files incl confidence, and
rooted and reconciled tree bytes. Cache input artifacts are not new
scientific outputs. Any change is reported, not selected against.
R744 readback and cross-check. Allow 20 GiB incremental data on
311 GiB free, require >=220 GiB at launch. Slurm slots as available;
leave the existing timing lock and R541 schedule untouched.

### 09:14 UTC. R742 preflight

Pilot 110413 stopped before graph construction: stock_graph.py
f9a6a0c52213926f8b3fd0c49b36ddeee5df0bb08ada3de15ae837ba8d22d402
omitted mkdir of the requested output directory. The CLI printed
"Output directory does not exist" and exited, worker check caught
the absent search. Preserve all files. R742b repeats in a fresh
directory, unchanged stock_worker.py
1296eb85e5a0e9a3fe3e290fee25b752d0b07bc17c94f14b1f179e3c278dc2fc.
Changing only the parent mkdir to also create out/.

### 09:26 UTC. R742b receipt and R742c replication

110417 (stock_graph.py
03b477d416c10a0a5a73a58df2e0bbc9fb56cd415bf66831f85a928f6006e59d)
finished both per-mode checks and wrote both tables, then failed at
stock path lookup writing verified.json: "APP/" in Python code was
inadvertently expanded as though it was a path in a patch header.
Failed attempt retained; never count as a verified job. A new test
exercising the receipt writer failed on that expression. Change only
that lookup to stock.APP, worker unchanged; prospectively repeat the
entire pilot as R742c, driver
0228de2292964b675fabad95d00ece600d8045771366596a84e098801a32b2ac.
Both pilot issues are specific to research infrastructure.

### 09:28 UTC. R744..746 packaging checks (no selection)

R744 will read the stock tables against R696, R222, R726 and the
available edge counts in R711. Distinguish the archived input
pairs, rewritten search arrays, reused raw trees, and the newly
computed marker/rooting/reconciliation work. R745 will verify the
two cumulative file-level line coverage inventories against their
biological and deployment source freezes. Tests under a different
backend may repeat test cases; count test invocations by suite and
report the extra Python lines visible without JIT separately. R746
will check a portable audit including R745; include R744 after the
last replay finishes. No change to the benchmarks or candidates.

### 09:35 UTC. R742c and R745..746 passed; R743 submitted

110448 verified both arms on four proteomes, 73,266 genes.
Both table SHA256 values identical to R742b before its writer
failure. 33,780 Seq and 34,503 Phy groups. Of 20,174 files for
Phy, 7,902 refer to original FASTAs and alignments, 3,951 raw
gene tree checkpoints were supplied, 7,902 rooted/reconciled
trees generated. The 200 marker alignments and guide were rebuilt.
All four graph partitions matched across modes. These are checks
of installation, not new biological predictions or speed tests.

    python stock_graph.py R742c-ob4
    python other_reports.py R742c replay layers --datasets ob4
    python stock_graph.py R743-D

D = ob three ygob qfo respectively 110452..455, afterany to
preserve independence of the sites, one job at a time, 4 cores
14 GiB (32 GiB QfO). Free 307 GiB at submission. Use the frozen01
parent environment. stock_replay.environment verifies the distinct
stock R724 environment and the application in the isolated worker.

R745 package_coverage.py verified cumulative statement counts
against all 42 source digests of each build, adding 265 lines
(139 in recovery_evidence.py) in targeted no-JIT tests after unit
and integration in the R540 package. 557/572 lines for the five
recovery modules. Two unit skips were the CUDA and archive-only
cases, latter checked separately (R539). R746 222-file audit:
0c08b493d2a6188f532c16f338c1f266a11521fd84f81f8b58cde99e5690bb66.
All 1,174 research tests passed (four warnings).

### 09:38 UTC. Close R659..666 against full-precision evidence

The QfO original-candidate job is still running. R747 will rehash
the R666 official assessment against a historical positive control
(R155/R175), and bind each native F1, precision and recall plus
retained pair count to the R662 original branch, not the expanded
or recovery branch. The official input key-array hash is not the
hash of the text file. Verify each separately. Re-read existing
assessments; do not generate additional Nextflow work. R748 will
cross-check every productive and experimental cell against the
actual trees, receipts, software mode, four combinations of guide
and family input and the 6 requested primary and transfer labels.
Retain paired bounds where estimable (none for VGNC, TreeFam-A).
R749: add independent portable checks. Existing datasets only.
No new estimation choices, no selection; cost is dominated by
R660 and R666, already submitted. New scratch <10 MiB.

### 09:40 UTC. Additional R747 pair conversion check

Preflight of the historical anchor: the first offline console lacked
the archive as expected; in the research environment corrected a
draft comparison of R175_identity.scoring_sha256 to the receipt,
not the scoring table. The assessment receipt itself is linked
from R175_scores.assessment instead. All historical score checks
passed (705 identities, seven references, 18 SwissTrees). No
rerun or change of QfO predictions. R747a/b additionally regenerate
the unordered pairs from native IDs and from the submitted accession
files with an independent reader (no inference), bind to packed
int64 hashes and verify against R155 and R666 respectively before
collecting the assessment. Slurm 1 core 4 GiB, outputs ~5 KiB
each. Free 307 GiB. Release and timing studies unaffected.

### 09:47 UTC. R747a complete; R747b pending official QfO

110465 re-read 6,852,974 pairs, raw Phy and accessions independently
matched the packed candidate file. No discarded or duplicated
pairs. R747b 110466 afterok 109704. Three-study dry run reading the
per-study R662..5 results through expansion_summary.study matched
OrthoBench, YGOB and Three Kingdoms. Family / guide F1 contributions
in percentage points: +0.795/0, +0.555/0, +4.771/+0.140. No QfO
result inferred. Do not export until every receipt is present.

    python expansion_mapping.py R747a-qfo
    python expansion_mapping.py R747b-qfo
    python other_reports.py R747a pairs --datasets qfo
    python other_reports.py R747b pairs --datasets qfo
    python expansion_receipt.py   # also R666_jobs.tsv
    python expansion_summary.py

R750..754: support reproducibility of the supplemental boundary
test (R702..707) without the archive. New isolated simulator, same
versions as R723b plus pinned DendroPy. Generate all eight R703
histories in that environment (not additional histories) with
independent construction of the two-founder lineage design, the
recorded WAG model and unmodified burst_panel and order_panel.
Require identical truth SHA-256 including FASTA hashes, history,
species tree and nested sample. Rescore the raw outputs against
this regenerated truth; both native submitted directions required
for OrthoFinder-Phy. Check all 32 input sets and both full and
shared scopes. No new inference, selection or exposure of reserve
data. One CPU for setup, at most two single-core generators or
readers. ~306 GiB free, require 200 GiB, estimate <3 GiB total.
Publish scripts and compact readbacks only.

R747/748 development checks: 15 targeted tests passed, including
negative fixtures for wrong native and membership units, accession
duplicates, nonmatching predictions, pooled intervals and crossed
effects. Research suite: 1,179 tests passed with four warnings.

### 09:58 UTC. R750..752 independent test reader

R750: 110475, isolated R723b dependencies + DendroPy 5.0.8 with
matching installed package identities. R751: one CPU 4 GiB, p0
110484, p1..p7 110490..496. R752: one CPU 6 GiB; p0 110497,
p1..p7 110499..505. Two serial chains. First request for R752-p1
with an old completed dependency rejected by scheduler without a
job. Confirmed 110089/90, 110490 and 110497 complete before
resubmission (p1 direct; p2 depends on 110491; p3..7 depend on the
corresponding R706/R751 jobs; p2..7 also afterany previous R752).
P0 regeneration and independent readback passed: four nested
truth files matched by checksum, all 24 outputs, full and fixed-48
scores and ordered pair-set hashes equal. No updates to pinned
sources or to exposure. Use other_reports R751 cases, R752 counts
over p0 through p7 only when each panel is complete.

R753: bind both reconstructed counts and membership checks to
R706 and R703 in portable evidence; R754 isolated ZIP with
regeneration and scoring instructions. R755: implement mechanism
breakdown already specified in BROAD_PROTOCOL.md, after R707.
Report pooled counts alongside equally weighted history-level
rates with synchronous seed resampling as in R707. For added native
Phy calls, split unrelated founders, opposite founders of the
same locus (short vs long stem), and within-founder errors, and
mixed vs pure source groups under the generating histories. Use
the full-input definition of mixed even on shared48, exactly as
in R706. Report counts where a false-positive fraction is undefined,
not zero precision. Histories 0..2 seen before implementing the
summary. This is descriptive: no test-based model changes.
No inference that pure founder origin guarantees correct grouping.

### 10:06 UTC. R751 reproduced all eight nested blocks

32/32 matched per-case checksum, including input hashes on 1,584
FASTA instances over nested subsets. At n=48/49/50/51 the 8
histories have 40455/41278/42133/42851 genes, with respectively
993970/1035517/1078906/1118241 true pairs. Do not add across
sizes to estimate independent sample size. R752 p0..2 passed;
independent dense_inventory.block readbacks over 72 predictions
and 144 scores using unmerged tables agreed. R755 partial
diagnostics with three histories are not final estimates.
Targeted tests using the default research import path initially
failed at collection (wrong local package); another location
check failed before locating files. Re-run with the application
preloaded from frozen01 and absolute test filenames: 19 targeted
tests passed, 1,188 passed with four warnings in full suite.
Do not install the research branch as OrthoHMM.

    python broad_environment.py R750-all
    python dense_generate.py R751-p0
    python dense_readback.py R752-p0
    python other_reports.py R751 cases --datasets p0 p1 p2 p3 p4 p5 p6 p7

R751 and R752 one job per p0..7. Use R702..707 for the original
experimental design, not the regenerated panel as a second sample.

### 10:18 UTC. Original-family evaluation: root membership is not a native pair rule

R660 completed all four. R662 reproduced both control and recovery
arms in the six-state design. Original families yielded 5,111,949
QfO calls; 181,650 span final root groups (6,645 OB, 7,171 Three,
8,509 YGOB). R666 109704 stopped *before submission*: the driver
expected no such pairs. This invariant holds when the production
satellite constraint pass filters pair calls, but does not hold
without it. Under the overlap root rule, a duplication beneath a
mapping conflict can split root groups even when a pair at the
ancestor is called with medium confidence. The historical ablation
therefore bundles multiple changes. Do not alter any native pair.

R666b 110527 uses the verified input family boundary instead in
the serialization check (independently check the number crossing
final roots against R662). Same pair file, exact same pinned
official_recall.py including serialize, filter, scoring and
agreement; 5,111,949 submitted. 16 focused tests passed. Preserve
failed R666 destination. R747b dependency corrected before start.
Reproduce with expansion_official.py R666b. No output deletion.

Before reconstructing the missing policy controls: R756..759 are
post hoc sensitivity analyses, not a search for a preferred arm.
R756 replay node decisions from the four raw R660/663/664/661
reconciliation tables and verify the resulting pairs and roots
against the delivered files. Show raw, root-only (no detachment)
and delivered. R757 define A,B,C,D in the R665 order; a,b,c,d
are their common root-filter counterparts. Decompose the actual
D-A difference into a-A, half-sum family and guide contributions
on a,b,c,d, and D-d. Report both orders including adverse effects.
Do not infer a pure family effect from the native contrast.

R758/R759 use common family counts on OB, SwissTrees, Three and
YGOB, with the published estimator for each. No family intervals
for pooled TreeFam-A or VGNC. Joint 100,000 paired family draws,
PCG64 61130 per endpoint. Descriptive central 95% and Bonferroni
percentile limits for 48 quantities per endpoint (not simultaneous
across datasets or adaptive discovery). For precision/recall/F1:
A-Seq, D-Join, (D-Join)-(A-Seq), Join-Seq, D-A, RP-D, RS-Seq, RP-RS,
RP-OFPhy, RS-OFSeq, native family and guide, matched family and
guide, a-A and D-d. Join is provisional expanded closure, RS/RP are
the frozen opt-in arms. Existing estimates remain available. These
uncertainties describe reference sampling, not benchmark selection.
Do not train or change candidates, thresholds, or official metrics.

### 10:23 UTC. First independent replay and species guide contrast

R663 passed all four. With original-family raw trees held fixed,
the guide swaps retain 10/10 internal nonroot clades on OB and
14/14 on YGOB. Only 8/10 and 39/76 are shared on Three and QfO;
measure the score effect rather than inferring it from distances.
R756 reads one family at a time, verifies child sets and species
overlap, enumerates the non-overlap sibling calls and bypass pairs,
and reconstructs maximal subtrees without a nested root overlap.
It requires all cross-root events to be uncertain, medium and mapped
conflicts; exact sorted native calls; and, for the expanded arms,
root refinements and agreement with the membership audit. All four
cells passed on OB and Three with c768adb3da94cb83d974397215f47be90196c0fd2d94682584c25ebf9a81050d.
R756a YGOB 110531 reached scoring but its group names were integers.
Preserve failed log and empty directory. R756 QfO queued after 109702.
Separate data collection from R757 analysis.
Tests: 1,189 passed before R756/757; 26/26 focused including 10
new policy tests passed. Wrapper: expansion_layers.py R756-ob;
collect policy scores from all four, keep units.npz in scratch.
R666b still running at Nextflow; do not yet count as validated.

### 10:30 UTC. Marker follow-up design before alignments and unrooted splits

R760/761 prompted by the R663 rooted comparison, not prespecified.
Recover original and expanded single-copy markers, validate each
supermatrix, count shared marker sets by exact genes rather than
family index and compare inherited guides ignoring the root.
Retain the full comparison and report the induced trees after
requiring at least two or at least four selected markers on each
side for each taxon. Use identical intersections, collapse duplicate
splits, omit trivial splits, give denominators. These are not
new guides, a support probability or a topology gold standard.
No new searches or models. Current free 300 GiB; <5 MiB persisted.
R758a, job 110538, TypeError before data access (driver SHA
5a9ff40022a948644a2bdce76634deea8d5f1389f3131004e72b23c681e2d950,
missing sys.argv[1] in __main__). Retry 110540 passed. A preview
requested Three shortly before its receipt; repeat after completion
verified 48 effects each on OB, Three and YGOB. R756a failed
empty destination moved to results/failed_110531_R756-ygob.
R756 driver revision changes only data[str(g)] rather than data[g]
for YGOB; now bd49c4d89ef56226529a8dccb951ea697c129b9fb8e63850741c71d9c028e451.
Text-label regression and 33 targeted tests passed. Jobs 110535
YGOB, 110541/542 OB and Three paired counts complete. QfO pending.

### 10:36 UTC. What changed when the species guides differed?

Both R665 swaps complete. All 16 policy replays in R756 agree
exactly with emitted calls. R757 reconciles the native differences.
R760/761: on QfO, 39/75 unrooted splits shared, 37/54 when requiring
two markers in both arms, 40/42 requiring four. Selected markers:
18 vs 25 (3 identical); tips on a single marker 3 vs 19. This does
not estimate topology accuracy and could reflect a different
sampling of taxa. Follow-up R762/763 retrospective census on the
two panels with different species trees. Attribute changed
reference decisions and native calls to the lesser number of
markers covering either tip in either guide (1, 2-3, >=4 and
unmapped). A->B, C->D matched swaps; joint expansion and both
opt-in contrasts as controls. Retain missing relationships and
all reference denominators; raw counts never replace SwissTrees
or TreeFam-A estimators. No retuning. Expected <2 MiB output.

### 10:39 UTC. R664..665, R756..761 results and reproducibility

R664+665 collected, all four datasets passed. R756 events,
root-only and delivered layers verified. Input populations and
reference conventions unchanged: group scores for OB, Three,
YGOB, native pairs for QfO. Under equal root filtering, the
two-order family and guide terms (percentage points F1) were
-0.697 and zero OB (+1.492 satellite), +4.867 and +0.114 Three
(-0.069 satellite), +0.454 and zero YGOB (+0.101 satellite).
On QfO, the corresponding pairs of terms were +0.396 and +0.001
VGNC, +3.366 and +1.276 SwissTrees, +1.629 and +0.705 TreeFam-A.
Root containment alone reduces original TreeFam-A F1 0.656 pp.
No interpretations of unmatched effects as a single operation.

R758 pools exact identical sufficient-statistic rows with multiplicity,
not similarly sized families. R759 applies multinomial sampling on
their integer frequencies; all 14 point estimates per endpoint
checked before intervals. 100,000 draws per endpoint. Only Three
and YGOB recovery Phy F1 gains have positive Bonferroni lower bounds
among the four family-resolved endpoints. Yeast Phy precision
change -0.0684 pp (adjusted -0.1136 to -0.0350). Not an argument
for default promotion. Guide variation, especially with sparse
membership, does not establish topology correctness. Use R761
denominators. 1,209 tests passed with four warnings before R762;
three targeted checks of binning and contrasts passed separately.

    python expansion_layers.py R756-ob
    python other_reports.py R756 policy scores --datasets ob three qfo ygob
    python expansion_policy.py
    python expansion_counts.py R758-ob
    python other_reports.py R758 proof units --datasets ob three qfo ygob
    python expansion_intervals.py
    python expansion_markers.py R760-ob
    python other_reports.py R760 sources markers topology --datasets ob three qfo ygob
    python expansion_marker_support.py
    python guide_strata.py R762-three

One job per dataset (R762 only three and qfo). For original
receipt identity use R756 96b81240 only for ob and three, text
labels revision for qfo and ygob. Regeneration on new job IDs
changes execution receipts. Full source paths in the local logs.
R760 on e5c44d89 standard campaign path. 110547/553..555. R758
110540..543. Guide contrast runs 110556 and 110557.

### 10:46 UTC. R704 complete. Precision floors on artificial histories

128/128 OrthoHMM attempts succeeded. Preliminary full-input mean
Phy precision at 50 taxa 99.16 to 97.98 percent, 7/8 histories
negative, recall 73.01 to 84.44. Shared-48 confirmation with controls
is pending. Added R765/R766 as follow-ups, not original hypotheses.
For each seed, given original TP=t and FP=f and recovered T,F,
a precision change has sign T*f-F*t. At fixed T at least
max(0,F-floor(T*f/t)) false calls must disappear to restore
baseline point precision. At fixed F at least ceil(F*t/f) total
true calls are needed (unattainable if f=0 and F>0). Check against
available positives. R766 after R706: attribute native precision
deltas to added and removed calls by channel and error origin,
not model ablations. For a signed change x,y in TP and FP, use
(x*f-y*t)/((t+f)*(T+F)). Sum exactly, resample by history as
before. No threshold calibration or claims these oracle repairs
are available in production. Both analyses use compact tables.

R763 verified 80 strata; no changed SwissTrees positives in the
4+ stratum for either guide swap, versus all changed positives
in 4+ for the recovery contrast. Raw counts, not macro scores.
R764 isolated export 266 files, 13 tables; 113.37 s. ZIP
3dace02b7e5839683ba0dc0b431d6e2d8a77d188c93cefe61130d59fa34e4574.
R666b still running, not included in this draft.

R765 done using all 128 R704 attempts. At 50 taxa Phy loses
precision in 7/8 histories: remove at least 11,623 FP summed
over histories at current TP; even with no FN, 10,375 must go
in six histories. At 51 taxa: 13,524 and 12,339, both in seven
histories. Integer oracle bounds, not proposed production rules.
R766 calculations checked on completed histories 0..2 only;
still waiting on controls and independent R752 readback.

2026-12-27 10:51 UTC. R541C retry 110010 exited 1 at 16409.75 s
(144712.42 CPU s), no OOM or affinity violations. Recovery stopped
on inconsistent repeated HMM score, after counts through 569944
additional significant hits matched. No accepted result. Preserved
production/failed_110010_R541C-qfo-seq. Previously queued 110069
isolated c32 moved to afterany 110010. D-H and R614 remain held.
Manual SHA readback: both failures agree on primary arrays and
labels through refinement. Need an independent overlap check, not
a tolerance change. Full campaign tests: 1215 passed.

R709 c12 and c32 (110028 and 110069) independently reproduced
all eight recovery counters and R144 final partition SHA db6c8edf
from the 109282 checkpoint. This does not explain the two failures.

### 11:07 UTC | R767..772. Full QfO release diagnosis

Use Slurm, release01 first on PYTHONPATH, native runtime, no GPU.
These checks never supply end-to-end timings. R767 110588 verified
both failed full launches through identical refined groups and the
three recorded supplementary counters vs R144 for 110010. No score
vectors retained from the interrupted supplementary step. Neither
failure produced an accepted deployment.

    retry_readback.py R767-qfo
    downstream_probe.py R768c-qfo
    overlap_probe.py R769b-qfo component
    scalar_secondary.py R770-qfo R769b-qfo
    leader_probe.py R771-qfo R769b-qfo

Move NUMBA_CACHE_DIR outside the diagnostic directory, a new path
per replay. OMP and Numba initially 4 for 110595 (12p) and 110596
(32p). Keep primary arrays writable as in CLI; compare raw hashes
before ranking, test all directed overlaps even among losing targets.
R768c uses the R767 checkpoint in place of the primary search;
its counters for cached work are not timings. R769b 110595 all
99,044 repeated hits exactly equal, among 569,944 supplemental and
90,687,327 primary. 470,900 new significant hits. All eight
recovery counters and final groups equal the original R144.

R770 110597 (4p), all 88,884 queries with positive additional hits:
regroup in blocks of 2,048 profiles, rescore individual pairs via
scalar int32 with no X-drop and via multipair SIMD. Maximum raw
score 17,587; zero integer discrepancies or normalized deviations.
Not a test of saturating 16-bit arithmetic on this data. R771
110599 (1p, NUMBA_BOUNDSCHECK=1): compare to independent stable
NumPy sort by decreasing HMM score within (query, subject species)
after exact duplicate check. All 15,528,610 top and runner-up rows,
66,723 ties and 99,044 repeats agree; read-only and in-memory agree.

R541C 110603 dependency afterok:110596. Same release01 command,
resources and PYTHONFAULTHANDLER=1 as 110010. New empty directory
and no scientific reuse. 319 GiB free, min 180. 109283 moved to
afterok:110603; no concurrent matched runs. This attempt is only
warranted on success of the integrated replay plus R709, R769b,
R770, R771, not by dropping the guard. Do not claim a diagnosed
cause or a fix on the basis of a successful retry. R772 links these
receipts after 110596. R705 p4 and R743 QfO still running.

11:10 UTC correction to R768c launch above: 110596 diagnostic
spawn failed (see REJECTED_EXPERIMENTS). Use spawn_probe.py
preflight then spawn_probe.py R768d-qfo with release01 and a
separate NUMBA_CACHE_DIR. 110607 preflight confirmed correct
parent/child app. Moved 110603 to afterok:110607 before sending
SIGINT to the stalled failed diagnostic. No changes to any other
jobs. Follow with R772 using R768d rather than R768c.

R767..771 and R772 diagnostic unit tests: 1,221 research
tests passed in frozen01 (four warnings); six focused tests
passed after launcher correction; R768d running, R772 pending.

### 11:16 UTC | R666b and R747..749

110527 original-family QfO Nextflow assessment complete, then
110466 accession verification. All 5,111,949 submitted pairs
retained and exactly matched. 181,650 cross-root pairs kept, no
change to inference or reference. R747_native matches the three
independent scored axes, e.g. SwissTrees precision 0.94905141,
recall 0.67130257. R748 verifies actual policy contrasts from all
six endpoints, and the R756..757 matched-policy analysis should
be used to disentangle the family term. Commands:

    python other_reports.py R747b pairs --datasets qfo
    python expansion_receipt.py
    python expansion_summary.py
    python audit_bundle.py PATH   # see AUDIT.md for isolated audit

R749 isolated ZIP with 272 entries plus checksum list, SHA256
c1f75de58a1314df1a661a5df5b7ba1ffece33045c48cc00774e5246ffdf96fe
passed all checks including 13 report tables in 105.10 s. 17
focused tests passed including negative changes to submission,
assessment and native score values.

### R773..775 | Functional sources after family expansion

Post hoc. The aggregate functional means are known. A = R660,
D = R002 canonical Phy, R = R139 recovery. Use actual native
pair union and archived raw scores, never regenerate FAS. Test
whether lower GO or EC means arise mostly from indirectly
supported complementary links or also from other additions.
Partition by within- versus cross-root in A, D and R confidence
and provenance tiers (R700), and number of significant primary
directions. Also record the scored subset membership across
three submissions for each endpoint. Check all shared scores,
including unchanged calls. For each A-to-D and D-to-R difference,
write u for the mean of scored pairs also submitted by the
other run. Each exclusive bin contributes n*(bin_mean-u)/N
for a run with N scored observations; negate for the removed
bins. Add the difference of u as a separate term. This yields
the change in raw score means, not the rounded official
difference, and is descriptive, not an independent accuracy
test. For FAS u varies by sample; do not interpret a sample
shift as a change in pair score or coverage. Do not use these
results for selecting a new rule.

R773 110613 one evaluator, /usr/bin/time 253.45 s and 3,294,408
KiB peak process. All nine combinations of raw scores rechecked.
R774 81 channel rows and six contrasts. No shared scored pair
changed its value. A-D GO -.000395, EC -.002241; D-R -.003109,
-.009344. Of 788,666 complementary additions with no direct
significant primary hit, 8,273 were scored for GO and 5,110 for
EC; contributions -.003726 and -.009628. R700 also finds 65
SwissTrees positives here, so this would not be a cost-free
exclusion. Do not use it to tune a filter. The three FAS pair
overlaps are only 6747, 3073 and 2359; unpaired subsamples.

    python functional_sources.py R773-qfo
    python other_reports.py R773 union scores cells common --datasets qfo
    python functional_channels.py

### R776..778 | Direct support at the end of both searches

Provenance question, not changing inference. R700 only measured
primary directions. Bind R053 novel alignments through R327 to
the writable R769b vectors using exact score and directed-key
comparisons. Use the pre-phylogeny partition with the same
representatives in both CLI modes. Match R139 counters and source
through R222. Re-bin native QfO Phy calls and scored subsets by
the number of additional direct directions (0,1,2). Reconstruct
R700 and R774 summaries by marginalization. Report new positives
with no direct hit after both searches separately from those
with direct supplementary support. No rescoring of references
and no inference of causal benefit from support presence alone.

R775 isolated ZIP 279 files, a79e10055173b5d9647702cfd6050c7bddbd0c26001209becd2095975ee74d04.
Independent recomputation of R774, 13 report tables, full packet
passed (107.64 s). R776 110616 one CPU, 14 GiB, e5c runtime,
both_searches.py R776-qfo. No product is changed.

### 2026-12-27 11:34 UTC: paired replay and evidence accounting

R768d (110607) re-ran all stages starting *after* primary search,
using 32 physical CPUs with writable arrays. All 90,687,327
primary and 569,944 secondary directed hits matched R769b; 99,044
overlap scores identical. R772 checked the product against all
eight R696 outputs, R709, both replay variants, R770 and R771.
Exact, including 15,528,610 rankings and 66,723 ties. This did not
reproduce either R541C failure. Do not treat this as a fix, an
identified cause or a complete CLI test. The same release and
unrelaxed repeated-hit check are in R541C attempt 3, 110603,
fresh inputs at 11:32:50 UTC after R768d. Retain both failed runs.

R776 (110616) bound 470,900 nonoverlapping directed hits to R053,
R327 and R769b with identical scores. R777 reassembled the added
QfO Phy calls and functional strata with versus without direct
supplementary hits, matching R700 and R774. Of 842,743 additions
from paired families, 54,077 had a primary hit, 27,910 had only a
supplementary hit, 760,756 neither. In the last stratum 65 SwissTrees
positives would be lost by requiring a direct hit. TreeFam-A
has 279 new positives and 16 new negatives there. The GO and EC
changes mostly arise in this class. Not a model-selection exercise
or a demonstration that every unlabelled call is valid.

R778 isolated ZIP SHA256 c9618d77f61a2463f1f96f7ab5f752e8f11ae6fc2c0c668865417d47b89a69bc
(289 files), all digests, R777 and 13 report tables passed.
Research tests with frozen01, 1,235 passed, 4 warnings (150.36 s).

### 2026-12-27 11:38 UTC: R779 score handoff protocol

One difference between the full CLI and R768d is that the latter
did not assemble species-pair search results from workers. R779
will reconstruct the local indices from FASTA and R767 surviving
hits. For each pair require an exact raw integer reconstruction
and re-normalization, and check the strict E gate using the
corresponding proteome's actual length. Exercise the actual
collector on sorted and reversed pair batches and after shuffled
delivery through a process pool. Require bit-identical primary
vectors, identical leader/runners across R771 with R768d extras,
including ties. No changing order inside any one species pair.
This does not repeat primary scoring, restore unknown pre-filter
candidates, reproduce historical worker arrival order, or replace
a full retrial. Free 315 GiB, ~343 GiB available RAM. Four CPU
allocation, one thread per process, <1 GiB additional files.

R779 (110620) four physical CPU allocation, one numerical thread,
handoff.py R779-qfo. All 6,084 pair batches, 90,687,327 hits,
15,528,610 ranks, 66,723 ties identical across all three observed
arrival permutations. Two targeted tests passed. This does not explain
either previous CLI failure or validate an unobserved part of a failed
run.

### 2026-12-27 11:44 UTC: R780 lock before perturbation tests

See REPRESENTATION_PROTOCOL.md. The simulated gene names include
family IDs. Merely sorting identifiers could alter order-dependent
choices without explicitly using that information. Test this and other
representation changes without changing the biological input, scoring
or method. All evaluated, no new confirmation cases or tuning.
Reserve 12 GiB for logs, fresh CLI results and summaries on 315 GiB
free; 8 physical CPUs maximum across two concurrent Slurm jobs.
R726 on four cases averaged ~1.6 MiB/run. Keep timing separate.

### 2026-12-27 11:51 UTC: R781-782

Protocol pushed at e3e1df05. R781 110622, representations.py R781-all
(one CPU, 3 GiB). All 666 input FASTA files matched the two-line
encoding. R725 regeneration checked; every record remapped to the
original identifier, species, sequence and order after inverting
each operation. Three changed and two identical inputs per case.
R782 110623..632 p0..p9, afterok on p(i-2) where i>=2. Shared host,
four physical CPUs/8 GiB per job, 315 GiB free before submission.
No use of DGX or external precomputed predictions as application inputs.

    python representation_runs.py R782-p0 f23eda55d3d6725f63a0846b15f6f700cea0b0a3f47187a6cf4779482e45c3b3

Repeat with p1..p9; the signature checks input receipts and scripts.
R724 isolated stock installation, per-job JIT cache, explicit taskset
per trial, /usr/bin/time. Refuse new trials below 200 GiB. Preserve
BEST_CONFIG.json, R781_inputs.tsv and driver dependencies until all
trials and R783 readbacks finish. Seven input transformation tests,
nine runner tests passed locally. A control omits the family_recovery
field and both associated stages.

### 2026-12-27 11:58 UTC. Restored-name checks R783

R783 p0..9 110662..671, one CPU, 5 GiB each after R782 in the
same two chains (p0 after p8, p1 after p9). R782 driver verified on
remote 3b365cb8. No changes to signatures until readback finishes.

    python representation_scores.py R783-p0 R782-p0 f23eda55d3d6725f63a0846b15f6f700cea0b0a3f47187a6cf4779482e45c3b3

For intact outputs, R783 maps all identifiers back, checks species
ownership and compares a separate directed, score-preserving primary
digest and undirected edge digest before assessing final membership
and native calls. Additional comparisons for Phy: candidate membership,
rooted species tree topology, alignment contents, unrooted splits,
rooted gene tree topology, event, pair event and event confidence by
descendant set. These structural comparisons ignore branch lengths;
the byte comparison includes trees, primary arrays, memberships, native
calls, confidence, marker products and recovery evidence (if present).
R783 requires reference comparisons to check the working partition
against group_sha256, not the printed orthogroup file; output_sha256
refers to the public orthogroup file (Seq) or native pair file (Phy).
The 20 focused tests and two full 20-run missing20 case readbacks
passed before scheduling. Preserve all remaining results regardless
of the initial observations.

### 2026-12-27 12:05 UTC: R785 fixed-graph protocol

The R702 production analysis has a design limitation at 49 to 50
taxa: sampling and refinement mode change at the same step. R704
and R706 p0..4 were seen. Decompose variation of the two partitions
on the exact same graphs (REFINEMENT_DIAGNOSTIC.md). Not a new
validation study, not a fitted rule, no new Phy claims and no use
of the reserve seeds. First verify the default branch and satellite
candidate sets against both CLI modes. Budget below 1 GiB, one CPU.

R783 focused readbacks now include an uneven-sampling case. 1,257
tests and 4 warnings in 153.50s with frozen01 before R784, then 23
targeted representation tests including three new summary tests.

### 2026-12-27 12:11 UTC. R786 and next diagnostic questions

Protocol at 187734f8. R786 job 110674, branch_replay.py R786-all,
one core 6 GiB. All 32 inputs: default path exact Seq partition,
Phy candidate, seed and merge trace bytes. No differences in primary
hits, edges or provisional candidate files across original arms.
Matching forced path also exact in all 32. First 20 R706 shared
comparisons exact; defer R787_summary until R706 complete. Preliminary
R787 decomposition: retention of positive pairs falls 5.40 pp in
the candidate sets, including -5.39 pp at fixed graphs and -0.01 pp
sampling. Large-copy split comparison -10.95 pp, other changes +5.57.
These are candidate partitions, not changes to Phy accuracy.

R788..790 follow-up (post hoc; no candidate promotion or new model).
R788: restrict to 50 and 51, compare actual Phy and Seq calls with
positive/other co-memberships under default, and under deletion of
the large-copy guard, projected to shared 48; count what is actually
recovered. R789: in QfO, where the broad branch is used, replay
the observed refinement and satellite_v2 expansion and independently
remove the large split, medium split, or both, keeping everything
else intact. Require the production path to reproduce R001 and
the e5c stored candidate, seed and merge trace. Classify native
R002/R138 and OrthoFinder-Phy label intersections by the four
partitions. Negatives strictly as defined by each reference: do
not impute negatives among unlabelled pairs. Conditional eligibility
does not establish a gain after tree inference. No tuning on held
out data; these QfO development probes are not independent tests.
Free 311 GiB, projected total new files <2 GiB. One CPU per probe,
20 GiB or less RAM requested for QfO.

### 2026-12-27 12:25 UTC. Conditional eligibility, R788b and R791

    branch_rescue.py R788b-all
    copy_observations.py R789-qfo  # e5c
    copy_observations.py R789b-qfo R789-qfo  # R138 scorer

R788 110680 stopped at argv parsing, recorded in the rejection log.
R788b 110681 re-read all 16 paired datasets. At 50 tips, 113,424
positive and 163,153 other pairs on the 48 shared taxa would become
eligible in Phy without the large-copy split. Actual opt-in native
calls cover 11,479 and 0 of these respectively. At 51: 11,473
and 0. No losses of eligibility on these simulated samples.
These are pooled counts, not seed-weighted or final rates after
changing candidate input. R790 checked the first five histories'
counts against R706. The QfO graph replay passed the original
partition plus candidate, seed and merge byte checks. Its readback
is separate because the R668 helper imports recovery_evidence,
which does not exist in the e5c control (local import preflight).
R791 records a downstream check of one component before execution.
No post-validation retuning. Storage 309 GiB available. Test suite:
1,270 passed (frozen01), including CLI argument and overlap tests.

R789 110679 complete. In R789_layers the untouched observed
branch has no instrumentation, so its first four trace counts are
placeholders, not zeros observed in the algorithm. The no_medium
trace shows 252 large-copy eligibilities with 82,415 genes; no_large
shows 218 medium with 23,254 genes. Check eligibility support
against R649 only after R789b (110687). Removing the large split
raises the QfO maximum candidate family size from 234 to 3,399;
cross-species co-memberships 11,721,661 to 36,108,281.

### 2026-12-27 12:38 UTC. R789b and R791-794

R789b (110687) passed. R790 preflight matched all original layer
counts, native TP/FP/FN and three-way positive overlap (R649,
R668, R729). Removing the large-copy operation alone exposes 3,197
additional VGNC positives but 110,318 labelled negatives for
joint processing. R138 Phy already calls 2,393 and 0 of these.
Corresponding TreeFam-A numbers 10,073 and 8,754 vs 1,231 and 72;
no SwissTrees changes in the new region of this ablation.
Medium-only removal instead adds 48 SwissTrees positives (zero
labelled negatives), none called by R138, all called by OF-Phy.
These are not predictions after an altered tree analysis.

R791 post hoc protocol 94a3f9fe locked before native alterations.
Preflight loaded application's e5c and Leiden before legacy imports
(prior helper probe inserted a conflicting research path). Reserve
309 GiB free. R792 Slurm 4p 12 GiB, 110688 and 110697..703 in one
chain, R793-p0 1p 6 GiB 110706 after the first. Commands for i=0..7:

    copy_native.py R792-p$i dc5442dfa1c17ae9f04a5b14e27b6a1dd390996958d4dd56ca553a4b5c483802
    copy_outcomes.py R793-p$i R792

R792 50-tip seed 73265301 intact at both states in both modes
reproduced every R704 scientific product in standalone_check.products,
including both species guides, events, pairs, alignments and gene
trees in Phy; only primary hits supplied. R704 control Phy guide
contains 46/48 nontrivial reference clades in that case. Clade sets
are restricted to sampled tips and deduplicated, excluding trivial
and complete sets. This is not a no-reuse timing experiment.

### 2026-12-27 12:43 UTC. R795-796 QfO tree resource audit

    copy_demand.py R795-qfo

R795 110714, 1p 18 GiB. Both sets of stored trees matched model,
input sequence and raw Newick hashes. R660: 14,372 new alignments,
166 million residues. Compared to that diagnostic, R797 needs
499 (17.71M residues), R798 2,423 (79.66M), including 163 larger
than the observed maximum candidate family size (234). All 25
marker slots remain occupied; membership changes in the large and
combined interventions only. R796 fixes a research-only e5c
factorial before any of the three new QfO tree jobs. 307 GiB free.
1,277 campaign tests passed; the separate new R795 test also passed.

### 2026-12-27 12:55 UTC. R797-R805 implementation and launch

R796 protocol 423f9b62. Four-core R792 intact and altered p0
finished; R793 110706 exact first 32 scores (both sizes, arms,
modes, scopes and policies), with no exposed large families here.
Six of eight histories show an active large-copy trace at 50 tips.
R792 p1..7 chained, R793 p1..7 110718..724 after each history.

R797 110717 12p48GiB: R795 expected 23,478 reuse and 499 new;
all model and family pins verified before rebuilding the guide.
R798 110729 after R797. R799 requires the other two to have
been collected into jobs tables first. No retuning. The baseline
R800 110728 reproduced 5,953,050 pairs, R756 event traces, R789b
intersections, R668 scores and per-family SwissTrees balance. R800
110730 and 110731 after the two component runs, one physical core,
22 GiB. R801 effects are ablation minus intact. For 18 SwissTrees
families use 100,000 matched multinomial draws, default_rng 61801,
central descriptive 95% limits, scores on unrounded draws and point
contrasts at official scoring precision. Retain pooled TreeFam-A and
VGNC point comparisons without family intervals.

    copy_phy.py R797-qfo R797
    copy_phy.py R798-qfo R798
    copy_phy.py R799-qfo R799 R797 R798
    copy_calls.py R800-observed R661 R661
    copy_calls.py R800-no_medium R797 R797
    copy_calls.py R800-no_large R798 R798
    copy_calls.py R800-neither R799 R799
    copy_official.py R802 R802 R800
    copy_official.py R803 R803 R800
    copy_official.py R804 R804 R800

R802 110732 and R803 110733 queued after local count checks.
Separate offline scoring chain, R666b resources (8p80GiB, at most
one at a time), not an inference run. Require native QfO submissions
without pair drops and unchanged reference, accession, checkpoint
and environment identities. R804 after R799 readback and R803.
Additional scoring storage estimate <10 GiB total. 306 GiB free,
220 GiB staging floor. Do not start an incomplete tree submission.
Final local R805 uses copy_official.collect() after R800 tables.
R780 representation pass p0 completed all 180, not yet read back.
1,282 campaign tests passed (4 warnings).

### 2026-12-27 13:03 UTC. R806. Sensitivity to screen coverage

A retrospective question: how many distinct five-endpoint vectors
would pass the *point* guards if one endpoint, all QfO, or both
supporting F1 endpoints were missing? Count separately for the
R002 + historical and the stronger also-vs-selected comparisons.
Require no loss on any visible endpoint in either precision or F1.
Describe both all passes and the subset with maximal visible
unweighted mean F1. Use all ties, never a missing score to break
them. Count unique full P/R vectors and disclose how many would be
distinguishable given visible P/R alone. Include the 10,523 complete
entries from R645 only, deduplicate exact P/R and verify F1,
replicate R646 any/initial_point/all_point unique counts. No other
gates or reweighting. Loss on P and F1 may refer to different
omitted endpoints. This is *not* out-of-sample performance. Even
the omitted outcomes may have shaped the rules, and the pooled
rule set includes ineligible diagnostics. No recommendations or
tuning based on these counts. Fixed rules, no new labels or runs.

    python -B screen_omissions.py

Ten focused tests passed before analysis.

R806 verified all R646 counts. Of 6,765 complete distinct Phy
vectors, 2,239 pass the initial precision and F1 guard without
TreeFam-A. The extra 672 all fail on its precision alone (minimum
TreeFam-A F1 difference still +2.13 pp). Without QfO 2,711/4,278
fail when restored. Without OrthoBench the top visible-mean Phy
profile fails on precision (-0.416 pp) and the top Seq profile
on F1 (-9.235 pp). Omitting Three Kingdoms alone lost no initial
rejections. All these omissions are sensitivities, not proposed
new endpoint weights or new production rules.

R807 standard-library independent readback of every "pass" row of
R806, 28 checks, then collapse by exact visible P/R. For the original
guard omitting TreeFam-A, 40/1736 Phy visible vectors give mixed
outcomes on restoration (55 rejected, 81 eligible); for all QfO
174/924 (1646 and 1074). The R807 readback does not rerank maxima.
All source files are tracked. From the full research branch run
python -B screen_omissions.py then python -B screen_collisions.py.
R806 needs Python and numpy; R807 standard library only, 3.10+.
12 checks passed before R807. All changes descriptive only.

### 2026-12-27 13:14 UTC. R743a, R808 and R809-810

110455 failed after 8,875 s. Installed stock postsearch QfO Seq
returned successfully but Phy stopped on signal 11. The worker
trace in results/failed_110455_R743-qfo/phy/replay.log shows GC
during read_index_clusters at recovery_pipeline.py:47, after the
secondary search and before ranking. No completed paired result.
Different observations at failure from R541C. Do not attribute a
cause or count intact Seq as a paired pass. Kept the entire attempt
(moved from results/R743-qfo). R808 will audit the failed boundary.
R743 second QfO attempt 110740 from 13:12 UTC with identical 4p,
32 GiB, 6.5 h and the same two-mode launcher in a new directory.
305 GiB free then, 6.2 GiB in the preserved attempt; estimate <12
GiB additional. No changes to the R724 package or workers.

R809. Test if secondary numerical results, including nonsignificant
hits, depend on the scoring or positional proposal implementation.
R770 checked the 569,944 significant hits; here materialize every
proposal and raw score, E-value and normalized score, including
17,173,639 - 569,944 nonsignificant proposals. Use the R709 frozen
secondary component on the preserved R708 refined partition. Compare
production C proposal + native vectorized path with Numba proposal
+ scalar int32 xdrop=0. The index builder, profile construction,
E-value function and inputs are shared, not independently validated
through this contrast. Check at each stage, no tolerance and no
silent fallback to other kernels. Verify all recovery counts and
final Seq partition. This diagnostic cannot reconstruct unretained
failed process memory. R810 independent comparison after both.
4 physical cores 12 GiB, native then scalar, up to 90 min and 5h
respectively. Release01 environment, separate Numba caches.
302 GiB free, estimate under 2 GiB including numerical vectors.
10 targeted tests passed. Neither timings nor new model selection.

    python secondary_matrix.py R809-native
    python secondary_matrix.py R809-scalar

R808 (replay_failure.py R808-qfo, 110747, frozen01 parent, one
core) independently rechecked the surviving files. Exact vs R144
all 8 Seq files. Matches for the four passes in each arm vs R001;
Phy primary arrays vs R139, final edges and all three expansion
files (including the identical active clustered file). No completed
Phy inference. Prior 109282 cache inventory shows secondary JIT
entries including multiple_database_evalues, but no _query_index.
That is not a stack trace or proof that these failures are related.

R809 110741, 110742; R810 110751 on both successes. Twenty-two
targeted checks passed. R809 keeps binary vectors locally only;
R810 compares their payloads directly, checks layout, E-value
equality cases, score populations, thresholded counts, source,
ordering and final recovery concordance. At 13:17 the native arm
has recorded its first 3,722,466 proposals. Do not refer to this as
backend equivalence until both complete and the readback passes.

    python other_reports.py R808 boundary layers --datasets qfo
    python other_reports.py R809 blocks checks choices --datasets native scalar
    python secondary_parity.py R810-qfo
    python other_reports.py R810 parity blocks --datasets qfo

### 13:22 UTC. R811 recovery interaction plan

Three post hoc R793 histories have complete readbacks. It is
possible here for altered copy splitting to improve downstream
recall with little cost to precision but earlier eligibility counts
alone did not show this. R797 on QfO is still computing gene
trees. Lock COPY_RECOVERY.md before outcome readback. R811
validates four inputs against R795, R789 and R139/R144 before
direct matched recovery; 5 checks passed. No tuning or extrapolation
from the artificial sampling design. Estimate disk from R661;
4 new runs cost up to ~20 GiB, each planned at 4p32GiB <=3h.
Use R812 for positive control and only proceed on success. Defer
the altered cases until there is a complete R796 response; no
simultaneous intervention inference.

    python copy_design.py

Protocol 3a35c644dd0f16d2aade11ae1794ed3a302e16433736bc1781e8f58242e90e1e.

R811b. 13:25 UTC. Important pre-execution correction. Comparing
the verified R139 and R661 controls, the prior assumption of
pair invariance is wrong for the whole mode. The constrained
roots can agree as groups while pair counts change (as already
shown in REPORT.md). Do not enforce or assert this false null.
COPY_RECOVERY_ROOTS.md is a binding addendum before any R812-817
inference or new QfO scores. R797 still active, no new QfO outcome
yet. Keep the other R811 requirements. Within-tree invariance
applies to the join step at fixed rooting. Prove both comparisons
as in R530 (masks 0, 8, 7, 15). Six focused tests passed. Pair
inventories for the four stages in R811b_roots.tsv are from
copy_design.reference(), not new inferences. No changes to R138,
the precision gates, the four interventions or the development
classification. R809-native 110741 passed all five numerical
blocks; R809-scalar 110742 under way. No parity claim yet.

R811c..R817. 13:36 UTC. 300 GiB available. R811c recomputes the
existing contrast from archived products and checks old joins
against the intact candidates. R812 queued on 4 physical cores
after R809-scalar. Only run altered recovery jobs after control
checks; preserve R811b equality gates. All 86 focused copy,
guide and recovery factorial tests passed, including identity,
paired denominators, interaction arithmetic and malformed input
rejection. R796 and R811 are post-selection diagnostic studies.
Do not treat their outputs as held-out confirmation or timings.
R793 p0..4 readbacks verified to date, not a completed panel.

2026-12-27 13:42 UTC. R818 protocol and R819 guide input control.
R797 still running, R798 not started; no altered QfO scores seen.
The inferred guides, candidate groups and the interactions of
the two can all affect native predictions. Compare reciprocal
swaps within medium-split setting at fixed unrooted trees and
satellite constraints, after R799 and only if guides differ.
This test is on the exposed QfO data and does not change the
method, locked criteria or mode. Eight targeted tests passed.
297 GiB free. R819 110782 submitted, at most 2h and 32 GiB,
two cores. Control hashes must match, not just output counts.

    python -c 'import copy_guides as g; g.table(g.HERE/"R818_plan.tsv",g.design())'
    python copy_guides.py R819-qfo
    python other_reports.py R819 guides --datasets qfo

2026-12-27 13:48 UTC. R797 110717 completed at 13:46:28 UTC;
6,053,886 calls, +100,836 net versus R661 without recovery,
499 fresh alignments and gene trees, all 23,977 trees verified.
Identical species-tree bytes. This is not a score. R798 110729
and R800-no_medium 110730 started. R819 control 110782 running.
R811c 110777 independently counted 985,400 cross-family calls
from 56,397 whole sources. R530 inventories matched exactly, all
R668 scores and R800 observed delivered scores verified. 2,437
VGNC, 76 SwissTrees and 1,583 TreeFam-A added positives from
the joins alone, alongside 0, 0 and 89 scored negatives. Rooting
is a separate contrast. The R817 reader accepted these 12 anchor
rows with the previously recorded R811b pair totals, including
all paired draws. This is a test of the scorer, not R812.
All 103 focused tests passed. Protocol-only records R780, R785,
R791 and R796 now show NA resource fields rather than references
to nonexistent jobs. Their measured components have individual IDs.

    python other_reports.py R797 trees --datasets qfo
    python other_reports.py R811c scores changes overlap units --datasets qfo

R824..825 research readers ready. Evaluate complete matched
products only; R796 native outcomes retain their own independent
readback. No adjustment for the as-yet unseen guide changes.

R800 no_medium local readback 110730 completed 13:48. One-cell
arithmetic vs original: VGNC +5/-8 TP, +0/-0 FP; 13 FP remain.
Full precision decreases 0.00000010063 because of three net lost
TP, despite equal P after rounding. Four TP were lost with
candidate eligibility and four in the common eligibility set.
SwissTrees +64/-0 TP, +0/-0 FP. TreeFam-A +257/-23 TP and +16/-16
FP. These are not the completed factorial, official readback, or
results under recovery. R800 tables to be collected jointly.

2026-12-27 13:59 UTC. R819 (110782) positive control successful,
2p and 32 GiB allocated. After all 24,295 cached unrooted gene
trees, the supplied intact guide restored identical outputs in all
six required files, including 5,953,050 pairs. R798 guide is
present, shared nested clades 42/76, provisional until all trees
and checks complete. Do not use a partial reconstruction.

R826..829 (RAW_CHECK.md). Extend publication reproducibility with
independent direct scoring; checks not new scientific samples.
R826 inventory 87 public input reference files (294 GiB free at
specification). No redistribution. Python 3.10 / NumPy 2.2.6 in
the R750 venv, -B -I; the eight-file R827 packet contains neither
the previous scores nor campaign reference or scoring modules.
110794/5/6/7 ob/three/ygob/qfo on one core each, 6 GiB (16
for QfO). The first 28 complete comparisons had exact counts,
maximum 2.23e-16 absolute metric discrepancy. R828 110798 one
core 8 GiB; exact agreement for 23,934 VGNC positive edges and
the 10,765 SwissTrees and 79,320 TreeFam-A labelled pairs using
R002 reference hashes; last-label VGNC names checked separately.
This use of older scored data for comparison is only in R828.
The R827 reader starts from the ordered VGNC annotations and
Darwin reference tables. All 34 initial tests and 31 focused
tests including the additional R828 checks passed before jobs.

    python other_reports.py R819 guides --datasets qfo
    python raw_sources.py
    python raw_rerun.py R827-D
    python raw_universe.py R828-qfo
    python other_reports.py R828 labels --datasets qfo

2026-12-27 14:05 UTC. R792 and R793. All 68 attempts complete,
including 4 intact controls and 64 new interventions. R793: 256
score rows, 128 transitions, 64 tree records, 512 channel records.
Shared 48 on input size 50, recovery arm, Phy: 100,263 added
true, 163 added false, 391 lost true, zero removed false; 387 of
the lost positives from 73265302, the other 4 from 73265307. For
Seq, 85,740 added true, 161,966 added false, no lost pairs. No
guide clade differences. This count is summed, unlike the
preregistered per-history analysis in R794, which awaits complete
R706 readbacks and R790. The large-copy switch is diagnostic and
cannot be adopted as a result of these observations. R705 p6 done.

    python other_reports.py R792 attempts --datasets p0 p1 p2 p3 p4 p5 p6 p7
    python other_reports.py R793 scores changes channels trees --datasets p0 p1 p2 p3 p4 p5 p6 p7

R827/829 complete: 40 products (16 OrthoHMM2, 24 external),
all 64 scores match TP, FP, FN exactly. Max absolute discrepancy
2.22045e-16 vs original full raw scoring, 4.30384e-12 vs historical
external rates. All 4,116 unit vectors including weight identical,
R668/R694b. R830 local isolated ZIP started. No reduction in gates.
46 focused tests including packet and report passed.

    python other_reports.py R827 scores --datasets ob three ygob qfo
    python -c 'import raw_compare; raw_compare.run()'

R830. Isolated execution, 65.63 wall seconds, 63.31 CPU seconds.
301 files plus SHA256SUMS, orthohmm2-evidence-direct.zip SHA256
a2e29984238c0a85cd2025560863b19481e1489350d30312330e4447ba7dca77.
All individual hashes verified, portable replay succeeded including
R829 and 13 report tables with no archive and no project PYTHONPATH.
This ZIP contains enough to check the R827 readbacks and direct
reader instructions. Real inputs are required to regenerate them.
It supersedes R778 for use until the next complete packet.

### 14:14 UTC. R831 interim attempt and status audit

1376 research tests passed at 5d03db55. Nine tests for R831 and
prior scheduler/status components passed. Rechecked the original
1596 R647 command records and 1863 R655 Slurm allocations without
editing their snapshots. Four extracted verification jobs have
their own exact working directories. The ordinary logs map to
1851 checked wrapper exits. R768c's explicit signal 2 overrides
the timer's status 0. For fresh monitored runs, verify the inner
exit and hashes against archived outputs; an unsuccessful child
and its wrapper can report different statuses (109282).
Through 110798, 1960 completed, 136 failed, 24 cancelled and one
timeout reconciled. At this snapshot 31 more completed jobs await
collection and eight were in flight; these are excluded. The
preview count changes as jobs finish or are collected, so no
partial output table is a final audit. Eligibility for scientific
analysis is a separate check, not inferred from a scheduler state.

    python close_attempts.py 110798
    # Final after collection: python close_attempts.py LAST --label NEW

The strict invocation rejects unclassified attempts. Combine the
new extension by job ID with R655; use R647 for its original
command status subset. Never sum the two row counts (an older
attempt may have a new independent status or launch binding).

### 14:19 UTC. R832-R834 follow-up to R776 and R809

Hypothesis: among reference positives not directly supported by
either search, absence of an eligible representative or missing
target taxon, and not simply the one-proposal limit, prevents a
direct hit. Measure, do not change, the frozen rules. Use every
positive row and the union of observed FP identities of control
and R138, both modes and all five endpoints (R493). Identify
available directions before ranking, nomination of that partner
or another target, and the forced HMM pass of each direction in
R003, not just either-direction score. Partition the residual
FN by the furthest direct secondary stage attained across both
directions. Keep novel and repeated evidence distinct and retain
the within-species exclusions. Check raw pair counts separately
from weighted F1. Not being a direct hit is not proof of a causal
loss; recovery can be indirect and pairs compete for the same
proposal slot. No optimization or new biological test set.

R832: replay missing_taxa only for OB and Three; use the R809
native arrays after R810 on QfO. Compare all significant novel
scores and per-taxon counts against R053, R327, and R712. Keep
the numeric matrices outside git. R833: intersect with reference
rows and CLI results. R834: close against R493 and R777 plus the
primary trace. Storage 290 GiB available. Expected <0.5 GiB
additional; 2 cores, 12 GiB for R832, one core for R833. Keep
experiments disjoint from the matched end-to-end comparisons.

R809/R810. Jobs 110741 (native) and 110742 (scalar reference)
verified all 78 choices and 5 blocks. 110751 secondary_parity.py
R810-qfo compared 416,783,732 bytes: 17,206,692 representative
requests -> 17,173,639 proposals -> 569,944 significant; no
difference even for 16,603,695 nonsignificant results. Maximum raw
17,587, none saturated or on the E-value cutoff. Identical final
partition and 8 counters. Component replay only, not fresh timings,
not a diagnosis of R541C or R743a. R812 110774 after scalar.
R832 preflight 9 focused tests including high taxon indexes and
exact threshold. Starts 110808..810 ob, three, qfo (release01,
2 cores, 12 GiB, separate NUMBA_CACHE_DIR). Commands per study:

    python second_opportunities.py R832-STUDY

14:26 UTC. R832 110808..110810 matched exactly including
all 609,972 novel directed hit scores. R833 110811 and 110813
verified OB and QfO on d4c4262c + second_flows.py SHA256
af9dcbd931944e29fa74a210b3af67d5b66d67f983b285bfe01cdb228bc1232e.
Three 110812 failed export (no FP rows in either mode). Store
header without adding observations. R743b failed 110740; do
NOT pool it as a complete installed replay. R835 will validate
its matched and mismatched fields. 23 focused readback tests passed.

R833 Three 110814 passed after accepting a zero-row errors
file with column labels; six focused checks passed. No other
changes, OB and QfO use abaabc76. R835 stock_difference on the
incomplete 110740 Seq worker. Nine stock tests passed.
R836 diagnostic plan: observe the unchanged stock worker with
a read-only wrapper at the boundary of each missing_taxa block,
not a new application. Preserve all proposals, input order, scores
and decisions even on an unsuccessful later stage. Compare against
R809 and R832 before trusting the new result. Keep the original
R743 criteria, donor checkpoint and 4p 32 GiB. 288 GiB free, plan
under 10 GiB total incremental. Use Slurm. Not a timing run,
not selecting thresholds. R837 secondary readback required.

14:33 UTC. R834b scope from R005, then accounting in run().
R493 raw pair transitions verified for all 10 arms; all 3 observed
provenance classes in R777 verified by support category and
endpoint for both added positives and errors. R834b_room contains
the raw FN denominators after recovery, not imputed accuracies.
A passing available direction means a representative's query
scheduled the partner species and R003 forced that directed HMM
score below threshold; do not infer the effect of changing top-k.
See REPORT.md. R835 110816 via frozen01 parent, R836 110817 with
the same parent and the installed R724 child. 38 tests passed.

    python second_flows.py R833-STUDY
    python second_balance.py
    python stock_difference.py R835-qfo
    python stock_observed.py R836-qfo

### R837-R840. Direct search capacity and numerical margins (Dec 27, 14:51 UTC)

No selection. Preserve R138. R837 checks installed replay by protein
identity, including permutation of database and queries, against
R809 in both modes. Pending R836; 110817 is instrumented. Independent
log-domain classification in R838 agreed on all 17,173,639 R809
decisions, including 1,692 numerical zeroes (accepted). The smallest
absolute log(E/0.0001) was 0.000202128. One integer raw score point
would change 4,037 passes or 4,120 rejections. This does not test
a different raw input or explain failed runs.

R839-R840 are conditional diagnostics, not prediction methods.
Both directions compete for one recovery of the same reference pair.
A scheduled query has one nomination per absent species. Check a
maximum bipartite matching against an equal-size cover separately for
each score unit, keeping noneligible positives in denominators. Compare
unlimited capacity at that schedule, with all members, also singletons,
then any cross-species passing direction; keep FP unchanged. The second
set of rows adds perfect utilization of all existing direct evidence.
This ignores cross-family competition, lost calls and transitive links.
See REPORT.md. The Phy 83.40% limit for direct-only retargeting is
below the 85% objective even under these favorable assumptions.

One release01 CPU; from the campaign directory in the documented
environment, where STUDY is ob/three/qfo. The last script runs
on compact portable tables. 24 focused tests passed.

    python second_margin.py R838-qfo
    python second_slots.py R839-STUDY
    python second_limits.py

R541C 110603 finished (~11,766 s, shared host). Preflight via
release_check.verify_run using R540 and R222 verified all eight
files and nine stage records vs R144. This does not resolve the
other two attempts or constitute a timing replicate. 109283
is the separate 32-CPU fresh QfO phylogenetic CLI.

### R841-844. Direct-contact discrimination (15:04 UTC Dec 27)

Protocol 283bfdd0 after R840. Evidence from both significant-hit passes,
no label-based tie breaking, Phy only. Keep the entire reference for
denominators and prior calls. For membership methods count incidences
without completing a partition; for VGNC count negatives only where
both symbols occur in both species. SwissTrees includes all 18 units;
TreeFam-A remains pooled. Inputs verified via R003, R053, R832, R222,
R492, R668, R678, R834b and R839. release01, 1 CPU 12 GiB, then compact
readback locally:

    python direct_contacts.py R842-STUDY
    python other_reports.py R842 inventory
    python direct_prefix.py R843-all
    python other_reports.py R843 choice units --datasets all
    python direct_bound.py

R842a-b (110834-35): wrong run identifier for group benchmarks, because
R668 links each physical Phy run by its pair file, not partition. QfO
R842c 110836 valid. Draft SHA256 bfad038ed83f63ecceb09c279734e347a3f892700fe6cbb5ee15f4aa5cfc1690.
R842d-f 110837..39 shadowed bind, no usable results (draft SHA256
eaaac138c2a9321b75a83d5ff54c939923208d93d689ef845868bfcb2027ba0b).
Test reproduced, fixed. R842 110842..44 verify both products against
R492 and recheck R668 identity with pairs; R842c archived separately,
all four QfO data files identical after rerun. R843 110847: threshold
vectors and every prefix retained locally, 250785 thresholds including
the no-op for the shared, whole absolute_any test. Only two retain
recovery precision on every endpoint. Rechecked 200 reported rows
from compact counts. R844 44 summaries. See REPORT.md. 19 tests passed.
No effect on promotion. Scripts read score labels only for diagnosis.

R812 110774 passed strict R139 identity using R661 unrooted trees,
including species guide, raw inputs, final native products and counts.
R816 observed 110846 reproduced the original factorial (36 effect
summaries checked against R530 and R800). Joint cases after R799.

## 2026-12-27 15:25 UTC | R702 density experiment: checks complete

R704, R705, R706 and R752 completed: all 192 method x mode x input
attempts yielded predictions. The R750 reader compared each product with
the independently regenerated truth, both full and fixed 48 taxa. All
384 score inventories and the planned trial keys passed R753. Run
broad_report.run(), dense_inventory.run(), dense_errors.run(),
broad_contributions.run(), branch_summary.run(), copy_account.run(),
copy_effects.run() in their experiment contexts; see R707, R753, R755,
R766, R787, R790 and R794. Scripts and attempt IDs in EXPERIMENTS.tsv.

At 50 taxa on shared tips, Phy recovery gained 11.60 pp recall but lost
1.21 pp precision relative to the control. All 11,954 added errors
were on complementary sources; 10,881 in short-stem histories. In the
fixed 49->50 contrast, the inferred branch change accounts for -5.386
of the -5.395 pp change in candidate retention. Post hoc suppression
of large-copy splitting at 50 taxa improved Phy (+0.119 pp precision,
+9.785 pp recall, +5.554 pp F1) but was unsafe for Seq (-5.915 pp
precision, -0.527 pp F1). This intervention is not a selected method.
See REPORT.md for scope and competitors. R754 rebuilt 366 files plus
SHA256SUMS, extracted and independently checked the package in an
environment with no local archive path or PYTHONPATH. All 15 derived
tables passed. SHA256 6df220f4cbfc05cc5e650228ea9de967ee1415d3fc4979728589db9fee653b06.
61 focused checks passed. R138 remains frozen.

## 2026-12-27 15:25 UTC | R845..847 numeric controls

All 17,173,639 raw integer scores matched in both permutations.
Packed 78-taxon scoring (110855) matched throughout. Reverse 17-taxon
layout 110854 stopped on an inversion check. No-scoring transport
110857 was exact. Repeat 110859 had 20 E-value differences in the last
block versus its in-process reference. No interpretation of apparent
hit differences without a fresh readback. R847 (110862) stopped by
design on 34 changed scale values, although a fresh calculation after
the call matched the recorded initial hash and the archived R846 input
exactly. Raw integers, normalized scores and E-values agreed throughout
this first block. Preserve both failures, the NPZ and the comparison
receipts. Investigate stability before claiming package equivalence.

## 2026-12-27 15:36 UTC | R848..852 functional HMM checks

R848 110875 compared every disputed R845 E-value with the R809
integers and reference E-values **from disk in a new interpreter**.
All 20 measured results agreed exactly (minimum E 1267.0956);
zero were significant. The apparent threshold changes in R845
therefore reflected a comparison inconsistency, not lost predictions.
R849 110873 (1575 stage observations) no observed change. R850a
and R850b, two exact unmodified repeats of the failed R847 test:
110876 all five blocks exact, 110877 stopped after the first,
with 64 E-value discrepancies, 52 apparent lost, yet identical raw
and normalized scores and 119726 hits just like R846/R809. Do not
use these 52 as lost predictions; R850b did not preserve each
observed E-value. R851 (reduced allocation observer) 110878 failed
by signal 11 during a Viterbi call; retain the command failure even
though GNU time prints exit 0.

R852a..e first reversed block, three repeats or stop on any
discrepancy. No replacements: packaged 4 CPU, same source without
batch32, same source without VBMI, modest compiler optimization,
packaged 1 CPU. Compare all 3,720,187 scores in 52 slices to R809
and check held reference vectors throughout. Two streams, 13 GiB
allocation each. Not a speed comparison. Scripts are diagnostic
only. Do not replace the compiled or frozen product or attribute
this finding to a particular source without further evidence.

### 15:44 UTC. R852a..d and R853a

R852a release 4p was exact in all three passes. R852b (no batch32,
110880), R852c (no VBMI, 110881) and R852d (O2, 110882) stopped
on the first changed reference, each BEFORE a score call (respectively
rep/step zero-based 0/15, 1/18, 1/7; norm, E, scale). These small
counts cannot estimate the relative error rates of the builds.
R853a repeated three times with integers supplied by the reference
at each scoring call. All 1248 checkpoints agreed; the normalized
and E-value hashes agreed exactly with the packaged live R852a. This
tests preparation, ordering and calibration, not Viterbi correctness.
R853b brackets live scoring in the small build. R854 compares complete
emission matrices from balanced trials. 19 harness and 13 emission
unit tests passed. A failure signal with a printed status of zero now
requires explicit declaration and agreement with Slurm, as for R768c.

R854 110887 profiles.tsv. Each of three passes compared all
107,574,094 query positions (29,840 unrecognized letters), 52 chunks.
Emission hashes exact for stock and two alternative calculations.
R854 is a microcheck only; stock includes construction of other
profile arrays and alternatives do not. A fairer full profile trial
is necessary; the 256-row indexed version took longer than stock.
No software change from this comparison.

### 2026-12-27 15:55 UTC | first observed live nomination difference

R852e 110883 packaged 1 core and R853b 110885 profiled 4 core
narrow replay both finished all three exact passes. Do not treat the
latter as invalidating R852b. R855 110888 and R857 used 52 QfO
chunks in six alternating orders, matched complete arrays for every
profile build. Median time 1.131 vs 0.680 s for all 107.57 M residues;
median wall ratio .6024. This is not a CLI speed comparison. R856a
110889 packaged scorer, candidate lookup, three passes all exact.
R856b..e follow serially. Candidate is a research overlay only.

R837a 110900 after the observed R836 Seq hits were written by
110817. Same order of representatives and database, 17,173,635
common proposals, all normalized scores and E-values exact, all
569,944 significant hits identical. Four rejected proposals changed
in the final block. R858 110901 constructed a dictionary of six-letter
words directly from nine-class sequences and replayed both production
selectors. All chose R809 for the four discordant comparisons, all
for one 475-residue representative; none of the alternatives were tied
for best. For these eight pairs, full scalar HMM scoring reproduced
each reported score and E-value. Smallest E 7.113; none close to 1e-4.
There is a real discrepancy in rejected candidates, not just a rounding
issue. It does not establish the cause of R743b or R541C.
R859 replays from R708 with before/after checks on encoded material.
No cached result used as a performance comparison. 29 focused tests passed.

R831 preview after extension through 110904: first preview stopped
because the new interrupted-job reader tried to read historical
R515 job 108940 as a new failure. Preserve previous binding:
R655 already checks every field, scheduler state, and log hash.
Second check verified 2195 (2020 completed, 150 failed, 24
cancelled, one timeout); 7 in flight, 14 awaiting collection.
Includes separate signal records 110596 and 110878. Not final
closure. 37 targeted tests passed after the adjustment.

R860 preregistration. Paired order and all tests fixed before
R861. R856a was already known; R856b subsequently completed,
all 156 slices exact; those observations, R852-855 and R859
are outside this paired experiment. No new scoring labels or
changes to selection. See PROFILE_STABILITY.md. Require 220 GiB
free before each run. 274 GiB free at 16:00 UTC. Use one
consecutive 4-CPU, 12 GiB, 60 min series (afterany, no dropping
failed runs). No replacement of genuine disagreements.

### 2026-12-27 16:13 UTC | Numerical controls and inventory

R743 collected for OB, Three Kingdoms and YGOB. The QfO attempts
remain separate; R836 with the nomination trace is still in progress.
R856c (110891) and d (110892) matched all three complete passes
after changing batch assembly in the research process. R859 stock
110903 matched all 17,173,639 nominations including the four R837a
exceptions, scores, hits, and 1,206 full/reduced encoding checks.
Final partition matched (310,151 groups). Alternative in progress.

R863 110925 permuted the independent scalar results and passed
on all 52 R852a raw integer slices plus the significant and scaled
scores; R862 verified the first two completed R861 processes,
104 slices each. All sixteen job numbers fixed in R861_plan.
R864 110930 is checking all 11 matrices across four full studies;
R865 checks the file identities and order. R711 CPU for the batch
setup was 0.087 to 0.815% of control CPU across the six profiled
runs, not an estimate of speedup. 34 focused tests passed.

### 2026-12-27 16:19 UTC | Both full secondary replays, R866

R856e serial 110893 passed all 156 slices. The five R856 processes
were unpaired pilots. R861c 110911 also passed both paired slices
(104 blocks); continue all trials. R859 stock and sentinel 110903,
110904 matched all 78 species, 17,173,639 proposals and HMM scores,
569,944 hits and 310,151 final groups. All 1,206 checks in each
stream were concordant. No cause assigned for previous mismatches.
R744 preview reconciled eight arms and 164,639 files, including
65,310 source sequence/alignment files and 32,655 reused raw gene
trees. Verified failure logs for 110455 and 110740 and R837a counts.
16 stock check tests passed. Full R836 and R837 required for R744.

R866: predefine disjoint group constraints on QfO in
GROUP_CONSTRAINTS.md. Measure the contribution of the output
representation independently of algorithm. Not a new set of
production rules or adjustment to R138 selection. Observed 274 GiB
free; allow <2 GiB for witnesses.

### 2026-12-27 16:31 UTC | R864/R865 and representation limits

R864 110930 compared all five returned batch arrays on 1,298
file-matrix combinations in 4,939 matched blocks. Identical, including
all 158,840 unknown positions out of 810,047,805 across 1,762,136
sequence records per matrix. Setup elapsed sums 208.47 vs 186.40 s.
A single CPU, one pair per block, real inputs; not end-to-end timings.
Stock ran first on 2,467 blocks. No correction for order or host load.
R865 ties the six instrumentation shares to same-job control CPU.
R861d 110912 exact; R861e 110913 stopped before np.take during
profile construction of part 3 (zero-based, pass 0). Saved normalized
references differ in eight entries of one row from R809 scalar,
none significant in the reference (preliminary; R873 after R862).
Do not misinterpret this as observing differences in returned values.
No substitution for the failed job or change to the paired schedule.

R867 110934 compared official QfO identities. R870 110938 verified
all 134,153 certificates across 260 capacity profiles by independently
counting connected components and checking path incidence in R002
raw labels. At full eligible recall 4, 3,219 and 13,164 negative
labels are forced for VGNC, SwissTrees and TreeFam-A. Each of the
three counts is a necessary condition, not a measurement of a
particular inference engine. In the 1:1 packing the lower bounds on
FP plus missed eligible positives are 4, 582 and 5,115.

R869. For a specified number of lost eligible positives, maximize
the required FP over the 13 integer capacity inequalities and zero.
If none are lost use exact within-component costs. Discard dominated
axis pairs only. Permit each SwissTrees unit its own partition. For
any t in [0,1], F1 <= 2 (t^2 P + (1-t)^2 R); maximize each unit's
linear contribution before averaging. At P >= c use the upper
envelope of R + w(P-c), w >= 0. Minimize over sampled multipliers
only; each inequality remains valid by itself. Add 5.01e-9 outward
for 8-place scorer rounding per axis. Directly enumerate TP counts
for the two pooled references. The disjoint F1 upper limits are
99.9875%, 92.0508%, 93.4686%. These are not achieved scores.
R872 registers a post hoc, label-only feasibility check on a single
simultaneous disjoint assignment, not a change to an inference rule.

R871 first fixture used an incorrect hand-scored axis. For TP/FP/FN
of 6/2/2 with tree smoothing use (6+2)/(6+2+4); unsmoothed would be
6/8. The test now also rejects substitution of the unsmoothed rate.
No change to the official scorer. All 45 focused checks passed.

R868 110936 and R871: all 12 panels read back, 228 tree units.
In the recovery Seq assignment, 934/1,337 SwissTrees and
2,906/5,641 TreeFam-A incorrect calls are forced if all its true
calls must be retained under disjoint reporting. Recovery Phy
omits 1,513 and 1,729 negatives respectively that *would* be
implied by disjoint closure of its true positives. The predictions
differ, so the latter is not a causal decomposition of the Seq to
Phy change. Eight of 12 arms gave at least one explicit witness on
each tree reference. Absence of a witness is not proof of disjointness.

### 2026-12-27 16:47 UTC | Joint witnesses and isolation plan

R874 110954. A connected-component assignment on the union of
71,195 eligible positive observations, 71,148 distinct pairs,
necessarily induces 20,067 scored negatives if all are retained.
No sign conflict on the same positive pair. VGNC alone implies
4 negatives; all three references imply 3,684 VGNC negatives.
R875 verified 120 unit records for the six examples and every
upper bound. At fixed retention of all known true Seq calls,
the clean protected example reaches 98.07/80.01/73.80 F1 (%).
These calculations use true labels as inputs. No predictions
were supplied to an external scorer and no method was selected.

R876 110959 compared the 12 matched outputs at fixed TP and
negative eligibility. R877 reconciled 960 unit x reference-set
combinations and monotonically increasing constraints. Under
disjoint reporting only 2 VGNC errors are implied by the VGNC
true calls of recovery Seq, 46 including SwissTrees, 831 including
TreeFam-A, 873 including both. Orthology pairs are not in general
the set induced by a partition. 84 tests passed, one warning.
The five new portable readers passed a direct check after adding
R877. 16 report cards verified. A new ZIP replay is due.

R861f/g/h exact on independent scalar reference. R861i 110917
stopped before profile lookup with changed norm at part 20,
first repetition. R861j 110918 completed. Preserve observed
order and outcomes. R878 fixed before R879, four alternating
triplets with archived integers replacing every live Viterbi
call. R873 after R862 for paired changes. Do not infer causation.

R881. The extracted evidence packet (SHA256
cbeb8834ee7d0c53e9366ffe316ea67bd3446a4ee59abf861574e90909ae3d33)
passed outside the archive, 391 files, 16 report cards. R861k
and l independently matched both passes. R879 110977 is the
fixed twelve-process archived-score cohort; its first six
finished exactly. Do not interpret unfinished results as a fix.

R882 110999 compared three products on the same QfO data. Checked
the original manifests for both OrthoFinder score inputs against
all five group files including N0.ids.tsv. Reconstructed 18
registered endpoints, 180 unit scores including the intermediate
product, 420 paths. No native pair outside the official final
groups. R883: 27 contrasts. For recovery, using native calls
instead of all pairs within full-run groups removes 17,403/17,416
VGNC and 2,074/2,075 Swiss false positives, alongside 476 and
115 correct calls. It removes 3,007/24,363 TreeFam-A true calls.
F1 changes +25.36, +13.98 and -1.07 pp, respectively. 89 tests
passed. R884: after R883, same-label intersections (PRODUCT_PATHS).
R885 contrasts native calls, not intermediate memberships as a
substitute for native accuracy.

R884 111009. The 420 marginals match R882 for positives and
eligible called negatives. R885: of 1487, 469 and 9557 exclusive
OrthoFinder native TP on VGNC, SwissTrees and TreeFam-A, 1139,
422 and 8057 are outside any shared OrthoHMM2 recovery Phy group.
The reverse includes 85, 156 and 756 true calls exclusive to
OrthoHMM2. See R885_losses for raw positives, errors, paired
Swiss intervals and recall mass. Final-group selection alone
cannot recover all of the gap; final group edges are not
equivalent to native ortholog predictions. R861m passed.
A new portable extraction audit is due after adding the readers.

R886 and R887. Post-selection definition check, no change to scores.
Compare the root HOG file and reported group file as complete
partitions, using the same OrthoHMM2 and OrthoFinder inputs as
R882. For OrthoFinder, confirm reported counts against the archived
group-stage audit, require exact matching of every restored
identifier, add singleton rows only to complete the internal
N0.ids.tsv, and compare with the reported native pair inventory.
Check official count hashes on OB, Three, and membership controls
from R883 for QfO. Report the five contrasts per arm with weights
unchanged. No claims regarding the accuracy of native pairs are
to use group cliques instead. Three one-CPU jobs, 12 GiB each,
calculation read-only on prior products, expect <10 MiB written,
272 GiB free before launch.

R886 and R887 passed. OrthoHMM2 root memberships equal all six
full-run products. OrthoFinder later root groups, including
singleton padding, split 21, 32 and 252 groups for OB, Three and
QfO; 16,109 of 14,215,382 native calls span such a later split,
including five TreeFam-A positives. No OB or Three benchmark unit
changed. The QfO group clique diagnostic changed by less than
.016 pp (largest absolute F1 change). No substitution in ranks.
R888 will verify each fingerprint contrast and assign a descriptive
earliest difference by field order; no claim of causal dependence.

R879 job 110977 completed all 12 with archived integer scores.
R880 reconciled parent, each process receipt, log, stage order and
scalar block summaries. 416/416 complete block comparisons for
each of stock, direct and sentinel. Negative results do not
distinguish causes. R861n verified (14/16 attempts available).

### 27 December, 17:35 UTC. Inputs, implementation and repetition

* R782 R783 R784 R888: all 1,600 clean CLI calls and 2,080
  contrasts accounted for. All 320 matched four-CPU checks
  reproduced archived biological products. The 320 one-CPU
  comparisons agreed byte for byte. On the main 70 histories
  by condition (ten independent histories), renaming genes
  changed the pair sets of 1/70 Seq control, 19/70 Seq recovery,
  16/70 Phy control and 27/70 Phy recovery despite unchanged
  search sets. Mean paired Phy recovery F1 gain remained positive,
  but its small mean precision contrast changed sign. No tuning.
* R862 R873: 16/16 processes registered; 6/8 stock and 8/8
  alternative passed. Two nonrelease stock builds changed 8 or
  6 comparison norms, none significant in the archived reference.
  Both release pairs passed. R879 R880 without live scoring
  passed all 12. These observations do not identify a cause.
* R836, R837b, R889b, R890b: Seq complete but Phy stopped
  in _leaders. Among 17,173,639 comparisons 99 observed Phy
  integers differ (63 lower), all involving ten query rows
  in 170670..170727. No changed Phy hit identity. Six accepted
  scores differ including a single contradiction with the
  99,044 repeated primary hits. All 99 fresh scalar results match
  R809, not this trace. Original files, starts, partitions, seed
  products, score tables and failures retained. R744 excludes all
  three stock QfO attempts, reports only four completed inputs,
  and labels both R837a+b traces as partial evidence.
* R891 recorded prospectively for the long postsearch contrast.
  Stock R724 interpreter, modified research worker, no relaxation
  of input or product gates and no extrapolation to accuracy.

R894 verifies 448 isolated files and 17 numeric report cards.
R892 111052 uses the preregistered replacement table and input
checks, under the stock interpreter. Retain both observations.

R895 after inspecting R888. The main gene rename first differed
at raw topology in three recovery Phy comparisons (three changed
pair sets), rooted topology in ten (nine changed) and reported
partition in 15 (15 changed). No switch examined in this study
is a proposal for a new default. The reciprocal tie experiment
is diagnostic only. R895a/b are excluded deployment preflights.
A four-leaf tree with three duplications, zero losses for every
root, and reversed names verifies that the split can change with
constant minimum duplication/loss score.

## Main manuscript plates after independent validation

Prepared source masters in manuscript/orthohmm2_recovery only after
R492/R493, R716b, R732 and R827. R138 stays fixed. Independent PDF
readback verified the ten rows, 57 points including the seven-point
VGNC enlargement, and 54 paired changes, with 90 displayed example
pairs (two views of 45). All four Iris screens had no flagged fixes.
Numerical inputs, not raster snapshots, are the versioned evidence.
No inference or manuscript result uses the R895 tie probes.

R896 and R897 were queued as ten separate parts in order,
111086..111095 and 111096..111105 respectively. Preserve all pinned
dependencies through collection. R892 and both large QfO jobs
remain in progress. No template or live document was overwritten.

## 2026-12-27, 18:34 UTC: component checks, not new selection

R798 110729 finished. The no-large intervention yielded 7,515,383
native pairs (control 5,953,050) and 24,178 reconciled families, 2,423
new and 21,755 with matched raw trees. Do not infer precision or
recall from call counts. R799 111161 queued after the R797/R798
receipts with 264 GiB free; allow about 3 GiB. R800 no_large 110731,
neither 111162; R804 111163 after R803 and final native readback.

The manuscript proof checks cover four main plates, S1-S9 and an
original graphical abstract. Evidence and scripts are separated
from generated files and the original journal submission. Iris,
including grayscale and color vision outputs, reports no automated
fixes. The PDF readback verifies 216 resource points in addition
to the analytical and historical numbers. Running with --proofs now
always emits a master. All numbers reflect the locked method, not
the exposed ablations or engineering experiments.

### 2026-12-27 18:50 UTC | Report and supplemental evidence

Documented input representation (R780..4, R888), raw CPU checks
and the incomplete QfO deployments, including discordance between
unchanged accepted hit identities and the scores. The matched
controls are named explicitly. R708 and R767 receipts now ship
with the small evidence bundle. No inference or new selection.
70 focused tests passed; all 18 report tables verified. Checked all
452 portable text files and local evidence links.

Compiled 12 supplementary tables (25 parts, 2,599 data rows).
Every one of 47,142 worksheet data cells matched the corresponding
TSV on readback. Cross-table accounting passed, as did a second
build with identical workbook and ZIP bytes. As of this build:
xlsx f28db39f733baccb1aa669385038a7cb0863e7b2d228abfaa579449495903dff
zip 32414e56eb07b7560035674fb0372ce07aa5b9bd1e19e6e723f722778f9f3e3f.
See manuscript/orthohmm2_recovery README. Proof only, no Google
Doc write or replacement of the historical tables.

R799 started ~18:39 UTC: 23,602 reusable raw trees, 258 new trees
and 25 markers. Both scoring chains active. Current storage
headroom ~262 GiB; no deletion or change to frozen inputs.

### R899. How sensitive are final calls to a single unit? 18:56 UTC

R838 identified near-cutoff nominations. R889b identified larger
differences in one failed trace. The full score stress is a diagnostic
of *sensitivity*, not designed to reproduce or excuse the trace. See
SCORE_STRESS.md. R900 uses the frozen01 interpreter for both modes.
Control gate and shift must match R530 mask 15 on group labels,
native keys, scores and counts. Changed and unchanged passers use
the same nominations, same inferred trees and same primary evidence.
Verify all R832 nominations before any projection. Includes cases
away from the current threshold. Eight tests passed. 261 GiB free.

    python score_stress.py R900-STUDY
    python other_reports.py R900 checks scores

### R902. Product and figure audit, 19:10 UTC

The archival contrast table R719 called the Phy YGOB endpoint native.
The underlying R158 score, the R662 membership cells and the four
independent R827 reads match on all counts, rates and group totals.
R902 corrects a single string (row 13 including header), not a score,
interval, denominator, input or acceptance decision. Use R902 for S6a
and for the figures. The earlier SHA-bound R719 is retained.
Nineteen targeted tests including negative controls passed. A test
fixture first looked for the capitalized endpoint in a lowercase
study field; it now mutates the filtered rows directly.

    python transfer_products.py
    python report_cards.py

S10 shows the four shared-48-species analyses, with two fixed
refinement controls. The independent PDF reader checked 24 means,
36 contrasts and 36 paired limits. All 15 PDF proofs passed Iris.
Re-export and readback passed 25 parts, 2,599 rows and 47,142 cells.
See manuscript/orthohmm2_recovery for commands. No new hypothesis,
choice of default, or live document write.

### Publication proofs, 19:23 UTC

Ten supplementary figures assembled as vector pages after independent
verification of plated results. Read the PDF content and links back,
checked the table counts from each machine-readable part, confirmed
the exact same PDF instructions and measured at most 7/255 edge
interpolation differences after rendering at 144 dpi. The first
reader did not normalize an Arial alias for semicolon; use Unicode
canonical equivalence and the alias for the displayed hyphen. Two
builds on this host had SHA256
e41ae1426c0d8bc411e3f77dcc49a68a42632618bb7ab05f1f16ebdd3da6dbc4.
See manuscript/orthohmm2_recovery/README.md. No publication edit
or change to frozen benchmarks. R799 active, R803 active, R900-ob
111204 pending; R541D search at 89.6%, R892 Phy active.

### R903, 19:31 UTC. Earlier search control

An HMM-centered paper needs the underlying numbers for the earlier
DIAMOND comparison. The two arms already have verified scores and
stage totals. Test whether their discordant predictions require a
search-specific raw hit in the observed multipass graph, with direct
support counted separately. The same directional search recall or
direct pair count need not imply the same connectivity. See
SEARCH_PATHS.md for prospective reporting constraints on this
retrospective analysis. Historical scientific code 7f3a9e40,
build overlay 6fd6df19. These were development simulations. Four
fixed test cases passed. Less than 0.5 GiB expected; 256 GiB free.

### R906..908, 19:49 UTC. Price of preserving precision on the observed screens

Retrospective, no re-selection. The R645 minimum-precision frontier
separates screen cohorts and conditions on not losing F1 versus
R138. That is different from R646's unrestricted maximum. To see
whether the original no-loss constraint alone explained the shortfall,
combined the 136 complete screens. No use of 11 conditional panels.
See PRECISION_PRICE.md. R907 via precision_price.run; R908 via
price_check.run in a second process; resource receipts in both jobs
tables. One CPU, no new scientific runs.

Strict on both original controls: best observed mean F1 82.981% Phy
and 77.139% Seq. Keep F1 guards but permit lower precision: 84.690%
Phy (4.216 pp loss on TreeFam-A), same Seq ceiling. Omitting the
entire R642 screen reduces 84.690 to 83.986%. R908 reproduced all
168 coordinates, 186 tied/unique leaders, 2784 screen omissions,
32 summaries including all applicable R646/R807 checks. Five tests,
including 729 exhaustive dominance checks. Reader replay matched
without overwriting evidence. 598 portable files, 30,390,193 bytes
uncompressed before these notes. Added full score sources to this
check, retaining the original scope of R645 and R646.

Official R803 done (7,515,383 pairs, VGNC P .996346 R .945600,
SwissTrees P .954764 R .737323, TreeFam-A P .938862 R .545194).
Retain the other policies for R805 and guide controls. R799 111161
and R892 111052 active. R900 ob 111204 success, 111230/111231 and
R904 111225 queued. R541D 96% primary search; floor held (255 GiB).

## R904-R905. Earlier search comparison and QfO R799-R801

2026-12-27 20:22 UTC. R904-history 111225 verified all 70 search
cases in both arms and 560 downstream graph counts. Collected paths,
counts, stages and grid with other_reports.collect. R905 path_prior.run
checked paired contributions against both the new table and the original
archive (20,000 PCG64 draws, all eight adjusted F1 contrasts). Replaying
path_balance with the final table writer replaced exactly recovered
R905. At the reporting threshold +3.06 of +3.09 pp in orthology F1 came
from pairs for which paths of hit-supported edges in one graph required a
search-specific hit. Of the 4,282 HMM-only true calls, 2,571 lacked direct
support in either search. No selection, new labels or threshold changes.

R799 111161 complete with 258 new trees and 23,602 reused. R800-neither
111162 passed. Collected all four, copy_factorial.run R801 verified:
neither vs observed TreeFam-A +9.53 pp R, -1.89 pp P, before recovery.
No recommendation to change defaults. R803 passed; wait for R804 and
then R805. R813 111270, R820-823 111271-274 queued after success and
249 GiB free. 34 tests passed: path_balance, search_paths, audit_bundle,
portable_audit, copy_factorial, report_cards. No end-to-end timing
estimates from any of these runs.

## R899-R901 stress readback

2026-12-27 20:27 UTC. R900 ob 111204, three 111230, qfo 111231
all passed the unchanged controls; other_reports.collect scores/checks.
R901 score_balance.run reproduced all 54 products' bookkeeping and 120
factorial effects, including the QfO R838 margins. Not end-to-end.
Worst QfO symmetric pair differences were 8,378 Seq and 5,459 Phy.
Only one official score set moved: TreeFam-A Seq lost 14 positives
and no false positives for all three +1 ranking cells. Over all five
scores the Phy summaries remained identical while calls changed.
No support for relaxing exact inference tests or repeating the R138
selection. See REPORT and SCORE_STRESS. 18 tests passed (score_balance,
score_stress, portable_audit, audit_bundle, second_balance). Write-free
replay of R901 passed. Free space 248 GiB.

## Manuscript evidence after R905 and R901

2026-12-27 20:34 UTC. Four main figures, supplementary figures
S1-S12 and graphical abstract. S11 HMM vs DIAMOND separates
homology, orthology, and qualifying paths. S12 displays empirical
precision constraints without interpolation. All 17 plates passed
Iris. verify_supplement checked, among other marks, 12 search
results, 8 paired intervals, 30 path cells, 42 frontier positions
and 20 printed amounts. Workbook readback (45 parts, 4,539 rows,
67,833 cells) includes R669 marginal intervals separately from R759
expansion intervals, bacterial timings and R901 score stress.
verify_book checked all 12 vector pages, bookmarks, placements,
captions, alternative text and table census. Regenerate these
checks after any changes. narrative.py matched 206 quantities from
the exported TSV file to 21 manuscript blocks; eight unit tests
including deliberate faults passed. The MCL parameter is an
OrthoFinder 3.1.5 constant, verified in orthofinder/__init__.py
and run/process_args.py. All 45 DOI titles matched, with consortium
and issue years checked separately. The private proof has 17 pages.
Google edits not yet applied. No archived product or setting changed.

## R909-R912. Are agreement classes sufficient?

20:37 UTC: SPLIT_AGREEMENT.md locked at SHA256
9583b92b6145616ed1b0e51dacde82fa754a88af19c2e728b03819508e55b33f.
R813-815 not run. R800-801 known. R909 design rows are the two
actual pair outputs per policy, bit 1 << zero-based row index.
R910 requires all R816 and the joint contrasts; R911 and R912
follow. Limits and six agreement tests only, no optimization on a
confirmation panel. Preserve the pre-existing R169 guard and R138
frozen outputs and all unexamined seeds.

## R892-R893. Final lookup challenge

2026-12-27 20:46 UTC. R892 job 111052 completed both modes using
the modified lookup, with postsearch replay of primary results and
cached raw trees. This was one pair of sequential processes, not a
time trial. R893 111300 confirms all five blocks, all 17,173,639
proposals per mode, 569,944 passing hits (including
repeats), and 52 profile builds per block. No changed nomination,
score or E-value against R809; all profile signatures and pre/post
sequence states passed. That includes the 99 scores that differed in
the stock Phy replay (R889b). No change to the three R744 exclusions
or to the production build. No attribution of failure to the lookup.

Postsearch checks applied to R892 separately with stock_summary.check
and observer; portable_audit.lookup_control also checks the per-pass
R893 records. Initial packaging test rejected a duplicate reference
to LOOKUP_CHALLENGE.md; removed the repeated path and retested.
All 19 focused tests passed including R910 synthetic table tests.
R820 111271 observed families with no_large guide completed and
collected, 24,295 reused trees, 5,937,088 pairs. R813 now running.

## R910-R912 methods and verification before readout

2026-12-27 20:48 UTC. R813 active, R814-815 not submitted.
The design was locked in 2ba6e733 before R813. R910 verifies
the 8 original pair sets and retained, added and lost counts.
R911 uses array algebra, R912 scalar resummation in a different
order. The protocol's 14 nonempty support/corroboration classes
give 16,384 decision functions including the unchanged result.
The maximum over those functions is not a method. The tests
exercise all 255 observed membership combinations, missing
positives, VGNC exclusions, macro smoothing, ties, duplicate
functions and tampered summary rejection. 23 tests passed:
test_split_limit.py, test_split_support.py, test_copy_responses.py,
test_copy_joint.py. Require complete R817 before the real read.

## R913. Precommitment to family-level exchange

2026-12-27 20:57 UTC. R813 active; R814 and R815 not submitted.
R800 showed higher raw recovery potential across the large split in
the unmodified control, but with extra errors. A new whole-component
strategy tests whether the downstream products can be combined while
protecting old calls and all existing groups. Require vacant species
slots in the original pair calls for all additions. The two fixed
alternative guards expose the cost of this assumption. This is not
selecting one of the overlap policies in R909. Stress histories and
QfO are exposed. Do not treat them as confirmation. R138 and R540
remain locked. No changes to the agreement protocol.

No change to the deployment profile lookup: R865 measured 0.21%
of Phy CPU and 0.66% of Seq CPU in the QfO controls for the entire
batch-profile setup. R893 does not establish a causal effect on
repeatability. Retain the comparison scripts and scientific caveat
instead of changing deployed numerics for an unverified benefit.

## R914 to R916. Implementation and controls

2026-12-27 21:06 UTC. R915 111310 pending, single CPU and
10 GiB limit, <250 MiB new (239 GiB available at submission).
R814 not yet submitted. R821 111272 guide swap complete. Use
R914 only after R817. Preserve the previously specified R916
fixed comparisons and keep the upper limits separate.

family_exchange.route has no access to any reference data. It
constructs connected components of a gene-by-family incidence
graph. Full-set replacement must exactly reproduce the original
calls plus selected additions; old groups cannot be split even
without losses of called pairs. Species occupancy uses *all*
calls and both directions. 80 random inputs checked against a
separate set-based algorithm. A focused test exposed a duplicate
keyword for largest block and largest final group in the QfO
inventory; renamed the latter before any QfO scoring. All 25
tests of the router, summary checks, input and outcome readers
passed (test_family_exchange.py, test_exchange_summary.py,
test_copy_responses.py, test_copy_outcomes.py).

## R917-R918. Verify one allocation census at close

2026-12-27 21:16 UTC. Provisional cross-check through job 111310,
without an extension export. The 2,276 reconciled allocations were
2,096 complete, 155 failed, 24 cancelled and one timeout. Of 24
cancellations 16 did not launch. Three later bindings overlap the
historical 1,863; union by ID, never concatenate. This preview
skips unfinished jobs, completed tasks awaiting receipt collection
and queued jobs without a log. It is *not* the final census.
The second implementation reproduced the same totals. Fifteen
status tests passed (test_allocation*.py, test_close_attempts.py
and test_status_audit.py). Final R917 requires all exportable
receipts; R918 also checks distinct R542 and R615 launch records
plus two separately documented failures of R541C. No accuracy,
runtime or general failure-rate estimates from the census.

R821 111272 verified no_medium native families and the guide from
neither, 23,977 unchanged raw gene trees and 6,030,505 resulting
pairs. The R801 factorial is now checked by portable_audit.py,
including the 100,000 paired draws; direct replay passed. The 14
bundle and copy-factorial tests passed. No change to the existing
study or treatment of missing observations.

21:18 UTC. R822 111273 completed. Same 24,178 raw gene trees, 7,564,288 calls versus 7,515,383 before supplying the other guide. R824-active 111317 submitted with 233 GiB free. R823 111274 awaiting a two-core allocation. Preserve earlier assessments and sources.

## Publication assets. 2026-12-27 21:22 UTC

Four main figures, S1-S12 and graphical abstract: the first archive
builder check passed. PDF text characters agree with the editable SVGs
(12,628 non-spaces); 1,903 graphical paths agree between editable
and outlined versions. All 17 PNGs at 600 dpi. Gross rendering
discrepancy maxima .09176 SVG and .07355 PNG, both below .13 (ink
relative absolute deviation at 1.5 pt scale). All 11 package and
narrative tests passed. See the figure README for commands, tests
and criteria. Retain PDF masters. Rebuild after supplemental updates;
no raw data or text review directories are included in the asset ZIP.
No Google Doc edits yet.

## R813 and the fixed-prediction taxon study, 2026-12-27 21:30 UTC

R813 passed, 111270. Without the medium split, 90,226 more native
pairs than R812. Counts do not establish recall. R816-no_medium
111321 and R814 111322 submitted with 230 GiB available. Taxon
study R919/R920 motivated by R162, specified in TAXON_INFLUENCE.md
before two-taxon tests. Fifteen new unit tests passed including
literal label-deletion checks on all five formulas. R668 native
predictions only. No inference reruns or tuning on these deletions.

## R823, R919 and R921, 2026-12-27 21:36 UTC

R823 111274 passed. With neither split, changing only the guide added
50,039 net pairs. R824 inactive 111331 queued after R823 with 227 GiB
available. R919 111323/4/5 queued, code 7befb877. R921 is a separate
post-selection experiment (ANCESTRAL_BRIDGES.md, 3e57eb5bc2a621a7f4b59eb49c45f7156e1f974e4fc1bf00d23bb3e0acdb6394).
Test one primary local-graft criterion on the unchanged species tree;
no evidence from R814, R824, R910 or R914. Rejection leaves R138
unchanged. No new inference or deployment branch.

## R805 offline checks, 2026-12-27 21:53 UTC

R802 110732, R803 110733, R804 111163 all succeeded. R805
copy_official.collect() bound the archived input and native QfO
assessment identities and verified all 3 x 3 endpoint results.
No lost rows (21,175,750 total, not unique calls). All 27 values
exact at file precision. Disabled large split alone: +9.18 pp
recall and -2.05 pp precision on TreeFam-A. See REPORT and
REJECTED_EXPERIMENTS. Portable audit verifies the receipts, exact
counts and every metric, including four mutation tests. 146 focused
tests and 9 packet/official tests passed. Added REPRODUCE sections
8 and 9. R922 submitted as 111337; arithmetic and precision recovery
price tested independently of pending results. No tuning or relabeling.

## 2026-12-27 21:56 UTC. Readers and synthetic whole-block exchange

R915 111310 passed, all 16 cases, six arms each. Tested primary
candidate/vacant rule fixed before these observations. In 50 species:
95,181 extra true and 152 extra false calls. Mean dP +0.108 pp,
dR +8.562, dF1 +4.880 across 8 histories (paired 95% range +2.26 to
+7.58 pp for F1). No history lost precision. Similar in 51 species,
not independent samples. This is the exposed stress test. Do not
select from it. R914 still required after R817; use control reader.
R824-active and R816-no_medium passed. R814 active.

R919a 111323..5 wrong imports before any data; all three logged.
Identical reruns R919 111354..6 with frozen01 (R729 order). A local
preflight detected an incompatible package check in bridge_read:
the R138 reader requires the R138 package; common.verify requires
the older control. Withdrew our pending allocation 111337 before
it started. R922 111358 uses copy_frozen.setup and the original
control and transfer file identities. Verified in the actual
worker environment before launch. 28 focused tests passed. No
change to the scoring or event rules.

R925 protocol 73bc19c4 fixed before R922 and R914. R927 111364:
one-guide candidate substitution on 16 exposed histories; 1 physical
core 10 GiB 2h. R926 requires R922 data first. The QfO package,
tree-inventory and constants preflight passed. Fifty focused tests
passed including 240 random routing problems and strict endpoint
gates. The prescreen must not lose an eligible block; skip neither
rooting checks nor accounting of the 507 raw trees available only
in the research archive. No deployment decisions from projections.
R814 secondary_search 609.67s; 24,178 raw trees loaded; reconciliation
in progress. 226+ GiB available. R541D active.

R929. R844: a single cutoff added just one VGNC TP at all prior
precisions. Test whether common reciprocal partners of two endpoint
proteins form a complete clique at *different* attachments of the
guide path. Prior R235 and R236 treated third-species votes for a
different set of choices. Keep this independent of the large-copy
split and the R914/922/926 outcomes. No changes to the frozen option.

R824 and R825: both guide settings complete 111317/111331.
Exchanging guides with intact medium split changed 163,600 calls
on the original families without affecting VGNC or SwissTrees
labels. Average TreeFam-A F1 points +7.49830 due to families and
-0.09466 due to the guide (+7.40364 combined). No change to the
native benchmark or any inference setting.
R930 submitted 111372..4 after 26 tests and preflight on all
three species trees. 225 GiB free, projected under 2 GiB. R931
requires completed R930 jobs and collection first.

R825 matched through the portable reader; 19 report table checks,
83 tests of quartet construction, effect readback, copy-guide and
report checks, then 43 focused tests including report and guard
checks passed. R930..932 methodology recorded before the graph jobs
left the queue. R932 Three Kingdoms uses existing half incidence per
affected family and seed 61931.

R917 interim: scheduler recorded cancellation of R922a (111337)
before start. Therefore no log, start, command or output. Extended
withdrawal binding requires the exact archival id, task, request,
nonexecution, zero allocation seconds and R922a registration. The
original R647/R655 are unchanged. 15 tests passed; a preview through
111374 verified 2,289 distinct allocations (3 rebound), 20 deferred
at 22:31 UTC among already created logs. Unstarted jobs are not
in the completed-job count.

Storage: the project volume had 224.8 GiB free at 22:29, with
the R896 220 GiB minimum checked before every cell and both
R814/R815 expected to write around 2 GiB each. Pre-created an empty
private output for *only* R815 on a second local NVMe with 635 GiB
free, linked from REC/results/R815-qfo. No previous work moved,
deleted or changed. Production timing stays on the original disk.
Copy the target contents, not a dangling link, on archival export.
The project volume must still have 220 GiB free before R815/R910.

R933..936: new development question, exchanging proteins between
existing Seq assignments under a complete and redundant HMM match.
No duplicate-free sequence joins or inferred guide. Control tests
of weaker evidence never eligible for promotion. R930 outcomes
still unknown. COPY_PHASE.md locked before generating assignments.

2026-12-27 22:51 UTC. R814 111322 verified; R815 111391 queued
at 222 GiB free (second NVMe 628 GiB). R816-no_large 111392.
The copy-split interventions keep recovery on here, paired against
the earlier recovery-off grid. R919..924 verified incl 90 signs
and ranges, 36 counts/precision checks and compact replay. 1,511
taxon scoring perturbations per arm (1,225 in SwissTrees); two
Phy F1 reversals, none in Seq. Record the 135/1 precision losses.
R921 failed precision and effect, see rejected log. R927 collected,
R926 111396 queued, R930 collected, R931 111398..400 queued.
R934 111393..5 queued; 82 path and copy-track tests passed after
fixing sparse species indexing in the independent reader. The
reader had not been used in scoring. R138 stays locked. No change
to other analyses or scientific defaults.

R937, 22:56 UTC. The intact-donor speciation rule offered no
way to retain supported partial groups (47,712 potential event
projections cut an earlier group). Instead of accepting the entire
event, test only explicit new pair calls in the reconciled donor
and repeatedly reject new induced paths or discordant triples.
DONOR_PRUNING.md SHA-256 6f000d65c9b9700aae19c07b532648580c94e2f70ede52f47a6f07bd410d9d27
before computing eligibility. Do not conflate an event projection
with a tree, a pair, an independent label or a positive. No change
to timing runs or R138.

2026-12-27 22:58 UTC. Storage preservation. Share of 28 TiB
project disk still free fell to 221.3 GiB (220 GiB floor). Archived
only the two duplicate orthohmm_edges.txt files under production/
failed_{109282,110010}_R541C-qfo-seq/out/orthohmm_working_res,
one independent full copy each, on the second private local NVMe
alongside R815. Neither failed attempt's logs, predictions, primary
checkpoint, nor the successful R541C were changed. Original graph
paths work by symlink. Each 1,721,883,218 bytes: SHA-256
47672fa592a844df91d4845f3e90a77a75bd7324b29a7e4ea5343acbcbb63e3f
matched before and after, both R708 and R767, the active-volume
successful R541C, and cmp before each relink. 224.45 GiB project
and 620.46 GiB second volume free afterward. Carry the actual
contents of those links in an archive.

R938..940. Frozen guide verified before submitting 111417. Pruning
checked on every graph of five different taxa and the corresponding
two-doublet case, with explicit path enumeration and all 120 permutations
of a five-protein product. The second reader uses the complementary
graph test and direct traversal of three-tip neighborhoods. 77
focused tests including guards, topology and existing report cards.
Waiting on the same shared host, no use of exclusive resources.

2026-12-27 23:20 UTC. R941..943. Family perturbations were locked
at d254cbdd. Up to two omissions per resampled endpoint, all
13,957,030,472 overlapping weight combinations, no rerun. The
five-score advantage over control was >=5.026 pp for Seq and
>=2.846 pp for Phy. Precision can go down on OrthoBench or SwissTrees.
R943 independently checked all 144 rows, not only the subset
required in the protocol. Direct family arithmetic differs at the
1e-12 level on full archived scores; retained 1e-11 tolerance as
specified and required matching signs and ranks. Added explicit
int64 input guard after testing fractional constants. 23 focused
tests passed. Both portable replays matched.

Storage margin: at 221.6 GiB free, moved only six identical duplicate
hit arrays in failed_109282 and failed_110010 to separate copies
beside the archived graphs. Compared SHA-256 to successful R541C,
copied with attributes to private secondary storage, synced,
verified both sides plus cmp through temporary links, replaced
paths atomically and rechecked all six hashes via their original
locations. 224.33 GiB free on the primary immediately afterward.
No live, unique or successful products moved. SHA-256 and byte
sizes for by-value export are in REPRODUCE.

2026-12-27 23:35 UTC. R926 QfO 111396 and R931 111398..400
checked. R928 single-guide screening has small scored reach;
R932 guide-separated quartets lose precision by both mechanisms,
which differ by endpoint. See REJECTED_EXPERIMENTS. Both portable
replays passed. R934 three graph checks collected, R935 scheduled
111440..2. R815 began 23:27 UTC. R945 queued 111439. On a synthetic
[2,1] first pass and repeated second target with 1.125, both
f9409c9d implementations changed the margin without reporting the
unequal scores. At 3, the sparse path changed winners. 12 of 14
new regression tests failed before, 25/25 passed with and without
JIT in the new proposal. This does not establish the incidence or
cause of observed QfO failures. 88 focused research tests passed.

Storage: free project space down to 221.5 GiB. Applied the same
verified second-volume preservation procedure (copy attributes,
sync, independent digest checks, cmp, atomic links, read hashes)
to the three hit arrays from R768c,d and the R768d graph only.
These are copies in completed postsearch probes, distinct paths,
identical hashes to all three R541C hits and the network above.
R768c's different graph remains in place. 225.7 GiB free. Full
R772 source reads and eight-product check passed in release01
afterwards. No changes to any original run, selection or timing.

## R946 paired design and R948 donor evidence | 2026-12-27 23:44 UTC

R945 (111439), R935 and R938 not started. Freeze R946
comparison before R945 runs: release01 and two proposed modules
loaded separately, exact hash checks in repeat_cost.py; compare
four warmed blocks in alternating order, one unscored warm-up.
No change to inference. Retain original and proposed identifiers.

R948 is separate development work. Predefine the intersection of
donor calls and the reciprocal quartet signal without complete
group joins. Offers screened *before* compatibility checks, not
intersecting previous outputs. Agreement and conflict counts are
local to a pair. Check path positions independently and account
for differences from R938. No post hoc switch if the effect is
small. R815 and R541D active. 225 GiB free locally.

## R949..951 | 2026-12-27 23:52 UTC

Inputs to the two readers are identical but the calculations are
different: restore R934 reciprocal graph vs query blocks ranked
from R003 primary and R053 novel scores, distance differences vs
triplet medians from postordered LCA indices, bit maps vs
enumerating chains in adjacency matrices. Require the matching
digest and all decisions, not just a final count. After R939 read
R938 slot-only set as a check (not input to the initial treatment).
Measure how withdrawing weak offers can *restore* strong ones, as
demonstrated on a two-offer wedge; after pruning do not subtract
totals to infer sets. No missing blocks or per-guide computation.

First tests of R950 rejected mixed-layout arrays in a compiled loop;
make their order contiguous at its boundary. 43 tests passed including
all five-tip graphs and order permutations. R949 submitted 111452,
225 GiB free, 1 CPU and 24 GiB in frozen01. 93 tests including
R950, the R951 ledger and shared R940 scoring checks passed.
Preflight confirmed frozen01, panel and transfer digests. R938
active. No change to the selection or broad-history rules.

## R938 observations, R952 test registered | 2026-12-28 00:01 UTC

R938 succeeded (111417, 279.83 s wall, 275.22 CPU seconds,
2,485,604 KiB). R939 verification scheduled as 111453. Preliminary
primary additions 177,788; 337/18, 6/0, 270/41 true/false by
endpoint. F1 increases but VGNC and TreeFam-A lose precision.
Nothing promoted. R949 and R945 pending. 224.7 GiB free.

R952 follow-up defined after these counts; R949 still pending.
Gate on connected support for all new joins of old pair components.
Do not confuse this with requiring reciprocal evidence on every
pair, or accepting an entire old group. Bound optimistic reach for
each granularity separately, the same component choice across the
three QfO endpoints. R953 preflight comparison of per-edge vs
per-component indices fixed in tests; six passed, including orders,
single and empty components, repeated reference keys and an old
group spanning disconnected components. No real calls run yet.

## R954-956 | 2026-12-28 00:07 UTC

Component bound uses exact subset addition and an independent reverse
bit-set enumeration, conditional on the checked VGNC and SwissTrees
budgets. Counts from all components map to R938 and each of the
eight witness rules before computing any limits. 26 tests passed
including brute force on small random sets. R953 adds checks.tsv,
separate scoring and direct reconstruction of every product.
Still no R949 data. No changes to R938, R949 or their checks.

R956 planned before R945. Preserve R944 triggers. If necessary use
a single previous-observation slot to reduce writes, and a packed
sort key to reduce the compact checking cost. Test both routes with
a separate dictionary, software suites and fresh command checks on
the four-proteome input in R962 only after the original deployment
and timing chain finishes. Neither alternate scoring nor new inference.

## R959..962 software verification infrastructure | 2026-12-28 00:14 UTC

The numerical checker uses the original Python observation order,
first target on ties, ignores self and nonpositive values for the
ranking, covers same-batch, second-batch-only, primary-only and
cross-batch disagreement by a single float64 step. Preserve layout
and flags on inputs, compare result dtypes and values independently
of physical layout. Verify cumulative coverage of distinct statements
and every tested source in an isolated build. Re-run the archive
fixture via the unchanged test from the earlier checkout.
R961 requires the same code as the measured proposal and the same
release kernels, ignoring the unused CUDA object only.

Dry audit of R179A02 and A03 using the original R138 receipt verified
both archived commands on 73,266 input genes (33,780 / 34,503 groups).
Not a new launch or confirmation. 24 tests passed. R945 and R949
still pending; R815 and R896 final block in progress. R541D passed
10,000 raw trees. 224 GiB free.

### 2026-12-28 00:21 UTC. R963 boundary of the representative set

Before R898. A label tie could change which requests reach the
secondary HMM search. Test an inclusive boundary, keeping family
membership and every other admission criterion fixed. Contrast with
the interior, reversed tie order and all eligible queries without
singletons. Do not confuse invariant request sets with invariant
predictions. Compare all three real inputs and both modes, including
extra workload. R964..967 preregistered in MEDIAN_BOUNDARY.md.
No new selection. R540 validation continues separately.

### 00:28 UTC. Gene naming switches complete

R896 111086..95 and R897 111096..105: 1280 invocations (including
480 unchanged checks), all verified, 20 summary rows R898 checked
from original counts and distances. Original four-CPU shams and all
unchanged up-to-intervention fingerprints matched. The 70-case gene
rename contrasts had 444 changed pairs for Seq with recovery, all
accounted for by the finite representative cutoff. For Phy with
recovery, 533 changes could be matched by switching those ties and
128 by the final rooting tie. Joint switch: 661/666, 25/27 whole
sets restored; residuals in divergent_turnover_73261201 (2) and
turnover_73261210 (3). Both directions. On the extra ten all
833 differences were removed. This does not adjudicate correctness.
Do not choose the more accurate convention. Intervention details in
R898 and TIE_EXPOSURE.md. No changes to locked labels or holdouts.

R815 111391 complete, R816 111463 queued. R964 111460-62 pending;
15 focused tests passed after correcting one hand count of a
symmetric length tie (equal short and long distances). Extra
inclusive query score check: six tests passed including an invalid
overlap, unexpected score, duplicate and empty-set controls.

### 00:35 UTC. R968 post hoc row-order test

R897 shows that the two residual cases differ in unrooted gene
tree topology, before rooting. Across the 80 previously assessed
simulations, three have such a change in each Phy setting, none
show different aligned residues or gaps after removing labels and
row order. Register a crossed FastTree check on every discordant
family, including the case(s) without residual pair differences,
and actual new CLI repetitions targeting row order in addition to
T and RT. Retain all evidence. No selection or new simulations.
R969..972 per TREE_ORDER.md, earlier signatures unchanged. The
R966/967 scripts passed their 18 focused tests, pending earlier
search receipts.

### 00:49 UTC. Targeted crossover and storage

Submitted R969 (111467) with f9698b15. R970..972 preflight passed
11 focused driver and reader tests; challenge the full production
CLI only after the crossed tree controls. Match each baseline
difference, new disagreement and correction, not just net counts.

Completed R892-qfo now uses independent copies on the second
private volume for eight inputs identical in content to R541C.
Hashes and byte comparisons passed. R892 receipt and both modes
read back; archive paths and sizes in REPRODUCE. No unique data
were discarded or moved. Local remaining space 228.5 GiB.
R541D still inferring trees. No changes to shared host jobs.

### 00:53 UTC. Two-copy exchange and directed hit census

R935 111440..2, R936 reject. All paired results reproduced
from exported tables, 34 phase and repeat tests passed. No
precision concession. The only scored changes of the primary
exchange are two gained VGNC positives and two removed errors.
Even the best descriptive control gained <0.01 pp mean Seq F1.
Coverage is limited: 52 of the QfO cross-species calls were new,
90 were removed; only four VGNC decisions changed.

R945 111439 complete. Exactly 26,000 of 99,044 repeated hits
were not the first current winner. This is not a discrepancy
rate. The separate failed replay changed one winner and five
new significant scores. R946 111473 queued (release01 control
plus new modules), no changes to either source while pending.

### 00:57 UTC. R973, additional error margins

Precision and recall point estimates do not show the tolerance of
each gain to new mistakes. State a descriptive count check on the
two existing R138 modes, using actual scored units, not arbitrary
label edits. Replacing a true addition by an error leaves the
number of calls fixed. Use original estimators and verify the
limits independently. No inference, changes or tuning. See
RECOVERY_MARGIN.md.

### 01:01 UTC. R974..975, distinguish precision tolerance from recall

Protocol 0129f6ce, code 17d6653d. Table-only runs recovery_margin
and margin_certificate plus portable replays. 19 tests passed.
All 40 rate-specific boundaries or exhaustion cases agree separately
using the exact weighted contributions. R974 and R975 in portable
audit; 21 tables verified by report_cards. No change to labels.
Under a fixed number of scored predictions Phy VGNC would need two
false replacements to lose P, 2,443 to lose R. TreeFam-A 6 and
1,615. OrthoBench P 7..32; R cannot fall below the control. These
are robustness checks for the reported point estimates, not noise
estimates. The dual bounds make no structural feasibility claim.

### 01:05 UTC. R976 isolated audit and R949 collection

Export 5b22acd3, 756 payload entries plus SHA256SUMS. Independent
reader from the extracted directory without the raw archive
matched all 21 report cards, 150 method-endpoint cells, 10 primary
contrasts, 72 earlier timing records and the incremental readers
including R898, R936 and R974..975. Runtime 174.66 seconds wall,
101.98 CPU, max process KiB 176028. Retain the manifest.
This checks reported arithmetic, not new predictions. R949 111452
was not part of this packet: collected all eight conditions and
stored their receipts. Require independent R950 after R939. Never
substitute the unpruned comparison for the primary pruned quartet.

### 01:07 UTC. R939 verification, R940 decision

Independent R939 job 111453 confirmed all recorded graph and
scoring checks, including the vacant rule, seven pruning steps and
cross-group calls. R940 failed both VGNC and TreeFam-A precision
checks, despite a mean gain of 0.275 pp. Reject. In the diagnostic
allowing only true additions, mean F1 would rise 0.290 pp. Do not
select from this diagnostic. R940 reproduced in portable reader.
30 focused donor and witness tests passed. R950 111484 submitted
following both required readbacks.

### 01:11 UTC. Include R974 as Supplementary Table S6f

In the new analysis supplement only. Distinguish hypothetical error
substitutions from actual scored changes. Workbook and flat export
readback passed on 48 data sheets, 4,747 rows, 70,481 cells. Private
draft: the ledger checked 210 numbers in 21 text blocks. Eight source
and alteration tests passed. Regenerate the workbook and book again
after R817 and the final records. No live manuscript edit.

### 01:14 UTC. R977 and R978 portable verification plan

Preserve both earlier protocols. R542-ob already qualified. Require
all four R542 jobs, each deployment receipt and all stages before
R977. R978 must match all three paired orderings per block in
R615 and all corresponding R179 scientific products. Do not pool
timing cohorts or compare absolute wall times across them.

### 01:23 UTC. R816 and R817 complete, S11d-h

R816 all four receipts 110846/111321/111392/111463. R817 20,000
paired SwissTrees draws (61811); no pooled-pair bootstrap. Within
the large split rule the VGNC recovery dR is +10.203 pp; without
it +0.192 pp. R816_overlap explains much of this interaction:
2,366 of the original 2,437 VGNC true joins appear without recovery
if the large split is disabled. No corresponding overlap on
SwissTrees (0/76). With both rules off Phy F1 improves from 64.91%
to 70.09% on TreeFam-A but P drops from 95.96% to 94.08%. No
recommendation to disable these guards. No extra official submission.
After this readback R910 (111500) and R914 (111501) submitted, e5c.

R964 111460..2 complete; 111491..3 R965 extra requests. R977 compact
reader checked the two OB records; additional measured inputs pending.
42 focused tests passed; R817 plays back from the portable tables;
22 report tables verified. Subsequent S11d-h and S12e-f export
passed readback on 55 data sheets, 5,155 rows and 75,569 fields.
217 numeric claims checked against local tables. The live manuscript
has not changed.

R979. Run the research suite with R138 and the recorded native library. Store source inventory, tests, warnings and JUnit digest apart from product coverage. A dry run on test_recovery_margin.py passed 19 tests; it is not a full suite result.

R969 111467. All four treatments reproduced the tree expected from the row order
at each of eight arm-family observations in three simulations. In the 16 crosses
none followed the temporary token assignment. No new independent histories.
R970 111508 submitted on four physical CPUs. The draft quantity checks now
cover both directions of R898 (219 checks overall), still no live changes.

R979 111507. The existing executable freeze and R780, R895 scripts stay pinned.
R980 extends the earlier R681b/R682 receipt audit as specified in LATE_HISTORY.
R372 ledger status brought forward to R386 review (2026-12-26 14:31 UTC);
the R367 replication rejected this approach. No data or decisions changed.

### 2026-12-28 02:11 UTC. QfO verification and diagnostic readback

R541D 109283 completed after 39629.818 s, task peak 16,791,560,192
bytes, ~180.8 competing cores. R542-qfo 109284 rechecked 20 stages,
eight Seq files and 121544 Phy files; deployment_report.one check
only, no fresh timing claim. R541E 109285 now active.

R910-912 measured and certified the bound on support masks. R914,
R916 rechecked whole-block changes on QfO. R950 and R953 verified
the unpruned witness sets and either order of filtering. R954,955
checked the component limits. R965 111491..3 then R966 111515..7
tested cutoff alternatives. R970 111508 and R971 111521 completed,
R972 confirmed the alignment-order explanation. All used the same
predeclared rules. See REPORT, rejection ledger, individual scripts
and recorded protocols. No new eligible candidate; R138 unchanged.

R946 experiment f5425f28, R957 45da20b4 (original application
base f9409c9d). Local commits after independent comparisons; awaiting
joint testing and push. R984 111524 registered after R958, before
compact remeasurement. See COMPACT_ORDER.md. R979 111507 research
tests complete, 1855/1855. The two warnings were Numba compilation
cache limitations in profile_nominate and terminal_model. R981
history and R982 receipt scripts added subsequently. 34 focused
tree, receipt and witness tests plus 22 repeat, exchange and median
tests and 12 ranking tests passed in overlapping groups.

Original volume had fallen to 218 GiB free. Moved 9,518,642,502
bytes of inactive R743 duplicate files to private storage, checking
the twelve files against known control digests, matching the bytes,
replacing only after verification and rechecking all direct links.
No unique data were deleted. Include the target bytes when exporting.
R836 and originals kept intact. About 226 GiB free after transfer.

R979 source manifest read back against dbd2b19b: 1505/1505 exact
Python files in the tested campaign root. No extra or missing files.
Direct portable replay of ten new modules matched. report_cards.py
verified all 22 tables. R984 111524 submitted under release01,
only after tests of boundary and input handling and source pins.

## Reproduction and release review | 2026-12-28 02:27 UTC

R948..972 and repeated-hit pilot reproduction added to REPRODUCE.md,
including the R970 signed inputs at 1af20125 and earlier configuration
hash. The portable audit returned 896 entries with all local Markdown
links resolving. S12g..k separate tree-order experiments and the
representative controls; verified 60 data sheets, 5,287 rows and
77,755 cells in the interim workbook and paired archive. Checked
220 quantities across 21 text blocks. These counts are for this
private draft, before the last deployment receipts, not a final
publication inventory. No edits to the live document. R541E running;
R984 pending; no changes to the application, data or timing chain.

## Compact implementation follow-up and joint goals | 2026-12-28 02:34 UTC

111524 R984 complete. R985 retained stable integer argsort for a
replication only. Six ordered paired savings of 0.0817..0.1012 s
of ranking CPU, median 0.0910 s, vs packed 0.0493. R986 111531
submitted after JIT and JIT-off application checks (31 tests each)
and direct numerical challenge. Exact pinned modules. Do not change
the application while it is running. 37 repeat/guard/order research
tests passed. No change in projected biological outcomes.

R988 JOINT_TARGETS.md before computing the joint diagnostic. Use
fixed historical counts. R679 and R840 report optimistic F1 and
R730 the recall gaps by history; none identifies whether any one
of those sources of misses could also meet the mean rank goal.
Use every combination, including the empty set, without fitting
a predictor, changing either mode or choosing thresholds.

## Joint limits and next check | 2026-12-28 02:42 UTC

R989 and R990 followed JOINT_TARGETS.md (7497b68b). 8 new tests
passed before running. 1,440 endpoint rows, 288 joint scores;
independent recalculation agreed. One scope may suffice only if
also correcting calls missed by both tools. For OrthoFinder-only
positives, earlier groups alone 85.06%, 3.8, connected alone
85.49%, 4.2; together 87.99%, 2.6, all with impossibly perfect
positive selection. 48/128 combinations meet 85% and rank <=3,
all contain earlier groups. Both portable replays matched. No
changes to primary inference. PARTITION_PATHS.md specifies a
conditional check on actual split policies before constructing
this crossing. Read the R789 and R910 policy bits by name.

R992 before launch. The control reader of R910 imports normally
under e5c44d89, but combining its imports with the R789b control
and recovery histories requires the recovery module. Local import
probe failed with the e5c44d89 environment before reading the data.
For the combined reader use R789b's frozen01 with validate_build(),
preserving R910 inventory/emit, score labels and control pins. Pin,
order, layer, proposal and receipt checks passed; six focused tests
passed. No pre-screen or numerical change.

111537 R992 scheduled, independent of R986. The R993 checker
reconstructs positive histories, two partition tables with their
original policy ordering, all eight native products and three
donor series. Report net and gross movements, including lost
positives and removed errors. 21 combined tests passed for the
partition and joint-goal checks. An earlier local import-only
probe under e5c failed before the test (see above). At 02:49 UTC
Three Kingdoms Seq was 93% through the initial search only. No
timing estimates from this percentage. Free space about 225 GiB.

## Ledger and document preflight | 2026-12-28 02:58 UTC

In 24 older ledger rows the wording "screen or scores" gave two
possible tables where only the scores existed. Checked precision,
recall and F1 changes (d_ or delta_ fields) in each and used the
existing score table directly. Removed references to nonexistent
timing files from three protocol-only entries R903/973/980. Verified
the ledger against 73bc3329: all 1160 ids, all other fields and all
decisions unchanged. All remaining references to named tables not
yet present concern running or planned work. A scheduler preview
accounted for 2358 closed allocations (prior snapshots overlap).
45 focused status, report, archive and history tests passed.

Preflight of the review document and its nine comments found no
change to the stored text, structure, comments or tables. No live
document update. R986 111531 and R992 111537 started at 02:56 UTC.

## Ranking decision and software | 2026-12-28 03:03 UTC

R986 111531 compared the stable variant with release01 in the same
R946 harness. R987 confirms R946 and R957 inputs and ranks. The
extra median compact ranking CPU fell from 0.2435715 to 0.1086935 s
in the two studies, clearing the separate 0.03 s saving threshold;
the same sparse code on QfO added 1.3055 s (ratio 1.127, over 1.1
within the step but <0.001% of R144 CPU). The extra check is worth
this absolute cost to detect inconsistent repeated scores, including
nonleaders. Not proof of their cause and not timing across releases.

Local application 508da156359b215bc2b35bc63097ddb2dacd809b; 31
focused tests with and without compilation; seven Sphinx pages
passed -W. CPU kernels all built. R959 contract 111543/4: 468
agreement and 432 contradictory checks per compilation setting;
all 36 summary cells match. Use the integrity01 environment for
guard_freeze.agreement (an import-only attempt in e5c44d89 lacked
the recovery package). R960 111545..7. Clean validation candidate
receipt at REC/integrity01.json, hash listed in NEXT_STEPS.md.
Ordered suites with JUnit and coverage. Keep release01 alone in
ongoing production checks. No push of unverified application files.

### R992..993. Which earlier separations actually change?

R992 111537: 419.29 s, 1,896,012 KiB peak task. R993 matched
all controls. In the TreeFam-A comparator-only earlier class,
5,085 of 5,446 positives moved within candidates without the
large split, yet 2,302 remained uncalled there. Of 2,771 in the
single-guide donor, 2,647 filled vacant slots and just 244
survived the R938 consistency checks. VGNC 605/581/326 and
SwissTrees 0/0/0. Endpoint-wide changes have different denominators:
R993_movements. These are observed paths, not attribution to any
one factor or an estimate on new samples. Compact replay matched.
Next test whether rejecting all ambiguous alternatives together
can remove pairs not themselves in unavoidable conflict.

### R994. Two graphs for consistency

Protocol 456edfc3 before results. The lower graph contains immutable
calls, the upper graph adds every remaining slot proposal. An induced
forbidden path whose other edges are fixed and nonedges are absent
even in the upper graph forces rejection; repeat. Test a different
order of withdrawal only after this pass. All four-vertex ternary
graphs and 200 small multicopy cases passed; explicit walk replay
agrees, including reversals and tied deletions. The bound does not
exclude any admissible subset in these tests. Twenty-one focused
tests passed (unavoidable, donor_effects and witness_effects).
Preflight R939/R949/R950 receipts matched. R995 111552 queued.
R541E Three Seq exited zero in 01:07:39 Slurm elapsed; verification
awaits F. F 109286 active. R960 unit 111545 exit zero; int/py queued.

### R960a. PATH matters for legacy integration

R960 unit 111545: 2,669 passed; CUDA not available, archived fixture
skipped here but passed when run from the archive. 167 no-JIT tests
passed (111547). The integration attempt 111546 selected the same
wrong PATH as R522 (MCL 2.0 and no FAMSA). 4 legacy failures,
4 FAMSA skips, 16 passed. This is not a qualifying suite. Moved the
three failed-run products to REC/r960int-111546, verified unchanged
SHA256 before and after: xml db48ff5afbb57fc050589377ca4c41073aa1e70329823deff7c185c9d3577f29,
coverage af957f346bac9388491284707cf67b0c645adcbbb336753bd37c12f6b54139f8,
coverage.json 80d2777c263ad63b1d24ca09a106c8a13f072edc86525dcb473a8895592a8309.
Original GNU time log remains in place. Submit 111557 with explicit
MCL 14-137 and FAMSA 2.5.2 as in R539 (see REPRODUCE.md).

### R994..997. Necessary exclusions vs simultaneous conflicts

Full R995 111552 267.17 s; independent R996 111555 490.10 s,
all rounds and reasons, existing products, extra pairs, memberships,
units and assessments verified. The envelope still contains all
177,788 old vacant proposals. Tiered 278,196 vs 387,194 on
symmetric, both verified. Of tiered, 140,521 were also in R938,
137,675 were not, 37,267 R938 additions were lost. Scored counts
per endpoint in R997_attrition. Paired SwissTrees dF1 +0.144 pp
[0, 0.472]. Compact replay passed. Both rules lose precision.
R999 locks a separate question about adding only necessary
consequences of individual support. No new benchmark or transfer
claim. R998 after R962: portable verification, 21 focused tests.

### 03:40 UTC. R960 complete, R1000 started

R960 111545, 111557 and 111547: 2,669, 24 and 167 passed. Two
unit skips (archival case passed separately; CUDA unavailable).
No integration skips. As in R539, coverage warned about 42 relative
paths in integration; verified the 42 real build sources by hash,
checked each statement set and combined only matching alias hits.
Unit + integration 6,716 / 7,577 (88.64%; R539 88.75%); with the
fallback suite 6,993 / 7,577 (92.29%; R539 92.25%). Native JIT
execution alone does not give full Python line coverage. Archive
test passed outside unit coverage. Pushed and verified application
508da156359b215bc2b35bc63097ddb2dacd809b; CI 52218389283 queued.
R961 only after clean checkouts. R999 locked 0d886b3f; four
tests enumerated necessary additions on all admissible small
four-vertex graphs, checked hand cases, abstention and versions
of the replay in opposite order. R1000 111563 QfO. No assessment
using a new benchmark.

### R961, R999..1002. Clean candidate and separate scientific decision

Rebuilt from 508da156. Receipt from clean research c60e186e.
All 45 non-CUDA files match validation and previous guard input
proofs. Frozen guard01 SHA256
2decb72cf90aa8e58925dfcad72c986d98527b9f792abaf62e13a408f057b97d.
R962 submitted 111566 afterok 109311, no timing interpretation.
R1000 111563 and R1001 111565 passed. Opposite traversal reproduces
all new flags, withdrawals and affected products. Eleven tests
passed. R1002 every coverage key, TP and FP increment reconciled.
R1002 supported: +.001004 mean F1, P fell on VGNC and TreeFam-A.
The optimistic, unachievable-in-general ceiling on the clear-seed
propagation is +.001614. This cannot pass even with no additional
errors. Do not reopen the selection. No reserved cases spent.

### R1004 and R1005. Conditional joint sensitivity

R695 means, medians, rank changes and percentiles agree before the
joint calculation. All 20,000 paired draws raised mean F1 in both
modes, but 16,467 Seq and 11,206 Phy preserved all five precision
values. Strict comparison (including precision, F1 and ranking):
16,467 Seq, 9,506 Phy and 7,796 together. R1005 matched the samples,
all 600,000 signed changes, 95 patterns and all joint decisions.
Nine tests and both portable readbacks passed. Conditional on fixed
VGNC and TreeFam-A and these predictions. No inference change.

### R1006. Worked examples for readers

Before checking the examples, fix nominations and joins in
METHOD_EXAMPLES.md. These tests explain a step in the calculation,
not an opportunity to select new settings. No reference data used.

### R1007. Check the methods against the program

A preliminary R138 example passed. The serialized run checked 45 CPU
files per build and obtained the specified results in 967f2b39,
f9409c9d and 508da156. Four additional Phy pairs at medium confidence,
none after either the split in B or a length ratio of 0.6. The
same-species rival prevented a Seq join but left Phy unchanged.
Seq included the fourth isolated copy; Phy required one more link.
Five tests passed including the neighboring integer lengths. No
biological estimates from invented numbers. Checked both printed
pages against the numerical record. All twelve figure streams
remain identical to the independently verified PDFs.

### R962a. Correct a pending launch, no execution

The monitor checks exactly one launcher in the allocation before
timing. The Slurm submission for 111566 would have kept a GNU time
parent. Withdrew only this pending job while dependency 109311 was
unfulfilled and verified zero CPUs allocated, zero seconds elapsed,
no log and no output. Replacement 111593 is the same direct command,
without the intervening timer. Verified its dependency and submit
line. Use its native measurements and source receipt, not a GNU time
reader. It is not an eligible timing observation. Preserve the first
withdrawal separately from 111337 in the allocation inventory.

### R1008. A direct small-input comparison

R713 established nonoverlap of host activity and wall times in
previous controls. The within-window ratio for the selected recovery
against OrthoFinder was never observed. Add a separate limited
comparison on four proteomes using all four treatment orders before
interpreting results. Earlier timings and all biological estimates
remain unchanged. Protocol DIRECT_WINDOW.md. Earliest launch after
R962. The common lock, monitor (no external time parent), frozen
inputs and code are mandatory. R962 receipt checks and allocation
tests passed (36 checks).

### R1009. Freeze before submission

2026-12-28 04:25 UTC. SHA256 of R1009_plan.tsv:
7267a6460858b19068a9e208a3c9d16889f4d5de13e29a536a92936f9575d1c4.
Launcher c5e08315e068d5d7d6e5deda77b1c15b086ff126dadc2e70200be406f57a0d75.
All 16 slots, 12 different ordered predecessors, four positions
per treatment. Re-read the current frozen inputs and software.
Rechecked the monitor evidence for one old run per mode and program.
The first mocked-manifest test omitted the optional aligner field.
Added it to the fixture. 45 tests passed including finite values,
hash and design checks. 222 GiB free, earlier Slurm series still
active. No change to earlier protocols. Use
`direct_window.py R1009-a1 PLAN_SHA` etc with one direct invocation
and its own allocation per row.

### R1009 submitted; R1010 preflight

2026-12-28 04:31 UTC. Submitted 111610..111625 A1 through
D4 in the fixed order. Verified all 16 dependencies starting
after 111593, 32 physical cores and 128 GiB for each launch.
The command invokes the production launcher directly, without
an additional time process. Rechecked one earlier production
run per program and mode from disk (R179 A02, A03; older block
1, OrthoFinder-Seq and OrthoFinder-Phy). 73,266 inputs each.
The R1010 reader reproduced all applicable earlier scientific
fields; the stages had 9, 11, 4 and 9 rows respectively.
Each method has the same path-normalized settings across its
three earlier blocks. This preflight is not an additional run.

The direct review suite and related checks passed (38 tests),
including mismatched samples, changed files, missing measurements,
invalid order, setting normalization and deterministic tree hashes.

### R1010 allocation and R917 rehearsal

04:34 UTC. R1010 111628 submitted after 111625 with one CPU,
12 GiB and one hour. The direct receipts bind the new 16 jobs
individually (not GNU time). 65 focused tests passed. A preflight
of the R917 audit stopped on the decision field of R960a, 111546.
Standardized "environment failure" to "failed environment" for
the failure reader. The log, exit code, cause and exclusion are
unchanged; the replacement 111557 remains separately recorded.

### R1011 analysis preflight

04:39 UTC. The R917 rehearsal now accounts for 2,372 ended
allocations plus one uncollected and one active. Pending jobs
without logs are not in that denominator. R1011 binds the
predeclared order and three contrasts to the plan, CPU, memory
and settings. Re-read the R179 and R178b references without
forming a timing contrast between them. The 33 applicable
stage fields for the four reference methods verified.
In the first 88-test run, a negative fixture asked the position
check to reject position 3 at position 3. Changed the input to
1 and required all negative fixtures to differ. All 88 focused
tests passed after correction. No new timing estimates yet.

### R1012. Freeze the yeast exposure diagnostics

2026-12-28 04:53 UTC. The older YGOB admission is a screen for
novel taxon transfer, not independent families. It predates the
corrected QfO canonical inputs. Historical target count 976,504,
current 984,137; exactly one file changed, as specified in the
earlier QFO_CORRECTED_RELEASE_PROTOCOL_20260917.md. The current
prediction comparisons already use the corrected QfO panel.
The 102 target proteomes, 16 queries, old summary, executable,
target mapping, query preparation and historical driver were
checked before this new diagnostic. SHA-256 YEAST_EXPOSURE.md:
45bc7f8bcd31c720311cbcf18878ed2130798e1f5d0f9803cd0ab465257f29b0.
26 focused tests passed. Original screen files used <2 GiB;
220 GiB free before starting with a 5 GiB budget. R1013 launch
with two physical Slurm cores and 48 GiB in the e5c environment:

    python -u yeast_screen.py R1013-ygob

No reference labels or predictions are inputs to the overlap
search. The result cannot be used to change inference or the
eligibility of any retained YGOB score.

### R1013 queue; R1014..R1016 readers

05:03 UTC. R1013 job 111640 awaits scheduling. The R1014
reader independently parsed the old query FASTA and threshold
hits and reproduced 83,404 queries and 71,714 matches. R1015
read all six original full partitions, verified the R827
per-pillar fingerprints for both modes and settings and
reproduced the R180 OrthoFinder per-pillar records. No new
stratified score read before registration. 45 tests passed,
including a comparison with the historical paired pillar
bootstrap, whole-pair versus half-error exclusions, ambiguous
and terminal residues, target identities and repeated links.

Reserve R1017 for the final campaign test instead of R1012.
The new diagnostic outputs are independent of the release and
timing dependencies. No change to those launch files.

05:08 UTC. Registered R1014 (111647) and R1015 (111648)
as ordered afterok jobs behind 111640. Reader version a982b782.
No labels used for tuning; the yeast diagnosis is a reanalysis
of already inspected data, not a new test of generalization.

05:18 UTC. Verified all 65 source links in METHOD_MAP.md
and the source hashes of 22 files against R138_frozen.json
and Git revision 967f2b39. Fixed terminology for gene rooting
versus root-group splitting. Added method and protocol links
to the arithmetic archive. All links in its 969-path inventory
resolve. 51 focused tests passed. R1013 111640 started 05:16.
The working public application and Google document are unchanged.

R1018 locked after inspecting code and native schemas. R699/700
combine two types of high-confidence calls. The readback will
check the fraction not requiring a joint tree, distinguishing
intact single-copy candidates from post-tree HMM joins. Earlier
totals and predictions known. No change in predictive method,
benchmarks, role of held-out data or acceptance criteria.

05:30 UTC. R1019 jobs 111665/111666/111667 verified both Phy
arms of all 80 simulations and QfO, including species labels,
reconciled tree inventory, postorder event replay and pair
confidence. R1020 local table readback passed. Collapsing the
two high-confidence categories recovers the exact transitions
in R699/700. Of 6,852,974 recovered QfO calls 5,578,102 share a
tree, 289,472 are from single-copy candidates and 985,400 are
from the two types of recovery joins. Of the 89 scored
TreeFam-A false calls in joins, 17 were between complementary
groups and 72 between isolated copies. QfO labels are sparse.
On 70 simulations 378/447 errors arose at apparent speciations;
different candidate structures preclude causal inference.

A new unit fixture initially supplied integers where the old
reader requires TSV strings. Corrected the fixture, no change
to analysis. 68 tests passed and all 23 report tables verified.
The portable origin_summary reader reproduced both R1020
tables. S9h/i confirm both arms against S5a, S8c, S10a. The
64-part workbook has 5,464 rows and 79,669 verified data
cells. Local narrative check: 228 quantities. Not a live edit.

The allocation preview through 111667 had 2,375 finished entries
with exclusions retained and three deferred (2 in flight, 1
awaiting collection). R981 preflight saw 790 earlier and 410
later records, no unresolved script names. Status only; final
accounting still requires R541-R542, R614-R615 and later cohorts.

## R1021. Verify offline builds from the source package

A release number alone cannot distinguish the original control,
the headline R138 result, the R540 deployment comparison and
R961. Before publication, prepare a source-only ZIP containing
the four application source trees restricted to distribution
contents, runner and optional Leiden helper, with per-file
SHA-256 and original license. No raw benchmarks, installed
binaries, local documents or third-party tools. Check the exact
applications, not a checkout's working files. Do not upload to
a public archive or claim a DOI.

Require that each source tree in this ZIP matches the reference
and can build a wheel without network access on the study host.
Require the same CPU Python sources and three native libraries
as the corresponding archived build, the appropriate CLI help
and confirmation that all three libraries load. Use the control
checkout, panel freeze and R138, R540, R961 inventories. Reuse
existing dependencies and a CPU-only compiler PATH. This is an
installation check, not a fresh benchmark or a claim about
another compiler. About 0.2 GiB budget (214 GiB free); one
physical CPU. 18 focused package and wheel tests passed.

R1021 (111678, 57.84 s wall) passed on all four. The control
also matched every selected file in head35/application.
The package provided the proper CLI option in all three later
builds but not the control. All 37 + 45 + 45 + 45 CPU files
agreed on the same host with preinstalled dependencies.
Two independent exports produced SHA-256
539f23ac43d109967d3ec034ee1671ed0bc7f19a778d770630f1bc3a23aa9bea.
The local manuscript materials contain the second ZIP. The
archive builder, inputs and receipts, not the ZIP, accompany
the portable audit. 40 focused tests passed. No new results or
official release. No submission or public archive upload.

## R1022..25. Independent reconstruction of the study inputs

The R696 hashes identify the inference files. R1022 goes back
one step to 28 acquisition objects. The first preflight of the
SonicParanoid check included native pair results also ending in
.fasta; bind only the stage and run input directories, requiring
all twelve files in *both*. These agree with the later matched
run, not the older run using the unedited Danio input. R667,
R827 and the matched assessment 21796 agree on the normalized
prediction (7,272 true, 48 false, 80 missed).

R1023 111684, one physical core, regenerated all 118 inputs and both
nested panels from archived materials using isolated copies of the
public scripts (104.56 s). Source files stayed in place. Of 215 GiB
free, at most 2 GiB was budgeted transiently. The twelve OrthoBench
inputs also match the earlier independent public acquisition.
All 130 design memberships, all six digests and all 24 product
manifests matched (R1025); so did the YGOB scoring reference.

The Three Kingdoms file for Xenopus laevis is not the QfO
correction. The official moving provider location and associated
2026_04 descriptor (before and after) were read independently into
R1024-local, not into any inference directory. A different file size
was known from HTTP headers. The decompressed bytes differ too:
36,429 proteins now vs 36,461 in the retained file. The legacy
gzip timestamp and local dates are not evidence of a particular
release. The UniProt 2026_01 archive index examined at
https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_01/knowledgebase/
did not list an individual reference proteome download. No whole
database download, contact, raw-data upload or substitution.
Preserve the original Xeno.fa.gz for a separate deposition review.
See REPRODUCE.md section 16; no earlier score changed.

A name/field clash in a new reader was found by the positive and
disagreement tests and fixed before R1025. The isolated arithmetic
reader reproduced both tables. 54 targeted research and 11
manuscript tests passed. New S2d to S2f cover input reconstruction;
the checked private draft now also separates the two types of
cross-family join. 5,611 data rows and 81,148 cells across 67
sheets matched; 230 quantities checked in the local text. No
updates to the live manuscript.

### 2026-12-28 06:31 UTC. Retention during release checks

Primary free space fell from about 213 GiB to just under 210 GiB
during two ongoing jobs. Allow for the remaining committed studies
and their safety floors. Moved 16 duplicate QfO diagnostic tables
(4,645,709,266 bytes, 4.33 GiB) from R661, R819 and R812, not the
canonical predictions, to separate private copies on the local
secondary volume. Kept the working paths as links. First matched
the independent control and R139 lengths and digests, verified
separate copies by hash and byte comparison, then replaced paths
individually. A metadata check returned no text after the seventh
link. Stopped, inspected every path and stat, and repeated all
checks for the nine untouched regular files before replacing
those paths. Final receipt readback: 9/9, 9/9 and 11/11 hashes
matched, including all 16 links. Primary free then 213.9 GiB.
See REPRODUCE.md, section 8 for the lengths, hashes and instruction
to archive by value. Preserve the mounts. No changes to the live
runs, test inputs, references, failed attempts, or any scores.

### 2026-12-28 06:44 UTC. Yeast exposure and Three Kingdoms

Release01 Three Kingdoms Seq and Phy (109285..6) both passed
R542 (109287), 8 and 92,365 files. The compact readback using
deployment_report.one("R542",check="three") verified two runs
and 20 recorded stages. R541G exited successfully and H began.
No pooled timing claim from release runs.

R1013 (111640), R1014 (111647), R1015 (111648) and R1016 (111700)
ran under YEAST_EXPOSURE.md and passed. Reproduce using section
13 of REPRODUCE.md. Independent input checks confirmed the corrected
and earlier screens have the same positive sets, not the same hit
files. They miss 14 of the 69 exact gene matches; the screen
therefore cannot establish novelty. Removing all pillars with
an exact match retained all additions in both modes. Phy precision
still fell by 0.069 pp, recall rose 0.671 pp, and F1 rose 0.317 pp.
No scores, predictions, thresholds or masks were used for selection.
A compact replay verified all 60 contrasts and their resampled
limits using only 3,086 count patterns and 10,250 unit references.
Files contain no biological names or sequences.

47 targeted tests passed in frozen01 and 11 manuscript tests passed.
All 24 report tables checked, and all 82,474 data cells in 5,733
rows of 73 sheets verified against the TSV archive. The additional
reader rejected one altered field on each of S5d-h. S5i records
the exact by screen breakdown. The private draft checks 234 quantities
in 22 blocks. No live manuscript change. R1026 registers an
explanation check after R1016; it is not an independent result.

### 2026-12-28 06:51 UTC. Whole errors and stratum composition

R1026 registered at c415b3a0 after R1016. R1027 111717 ran
yeast_pair_types.py R1027-ygob on a single core (12 GiB, one
hour), 213 GiB free. The same retained pairs were counted in
both directions and all aggregate transitions agreed. 390 Phy
additions joined two negative pillars and 111 spanned strata;
these account for 445.5 half-allocated FP but 501 distinct pairs.
518 of the 653 involved one or two singleton reference pillars.
R1028 yeast_composition.run() reconstructed endpoint counts from
the R1015 profiles, agreed with R1015 and R1016 and checked the
precision identity exactly on the whole sample and after excluding
all exact-match pillars. The Phy weighted within-stratum change was
+0.0320 pp, while the contribution from the shift in prediction
shares was -0.1005 pp; total -0.0684 pp before rounding terms.
This is not a causal estimate or a candidate inference rule.
Use section 13 of REPRODUCE.md for replay.

59 research and 11 manuscript tests passed, including deliberate
disagreement checks for the R1028 arithmetic. The portable reader
reconstructed all three tables. 25 checked report tables. S5j-m
include the whole counts and both terms. The workbook and archive
agreed on all 83,146 cells and 5,797 rows across 77 data sheets.
All four deliberate alterations of S5j-m were detected. Private
manuscript proof checks 235 reported quantities. No live edits.

### 2026-12-28 07:11 UTC. R1029 and R1030, isolated graphics replay

The table packet originally supported the audit but not the
additional figure build. Added an explicit source list, including
historical layout dependencies and input tables. No raw datasets,
fonts, private manuscript or renderings. R1029: on the a50efa20
plate sources, publication_replay.inventory() checked 44 files
(424,240 bytes) and compiled the Python sources. One of the 44
files was already present for the audit. Three focused tests passed
including a missing file, empty file, link, altered image, refusal to
overwrite an archive and repeated builds.

R1030: with 210 GiB free, reserved <0.2 GiB transiently. Job 111729,
one physical core, 8 GiB, used publication_replay.py R1030-all
and the private review directory as the read-only comparison.
It exported 1,064 files plus a SHA-256 manifest, extracted them
into an empty directory, verified each, and ran the 17 production
and checking scripts on the exported materials. Empty Matplotlib
cache, no inherited archive settings or Python module paths. The
script used installed packages and system Arial, not a new operating
system. All 104 byte comparisons passed: PDF, 600 dpi PNG, both
SVG versions, caption and alternative text per plate, plus the
workbook and full-precision table ZIP. The workbook had 77 data
sheets, 5,797 rows and 83,146 cells. Read back all 148 hashes
against the sources and original exports separately. This is the
17-plate snapshot before the timing updates; not the final deposit,
an independent biological replication or a recheck of the private
manuscript. See REPRODUCE.md section 7 for the procedure.

### 2026-12-28 07:21 UTC. R541, R542 and R977 complete

Finished the release comparison with YGOB Seq 109288 and Phy 109289
(421.21 and 2379.02 seconds of inference respectively, about 185
other busy logical cores on the host). Both matched, 8 and 8,244
files, including 1,565 gene trees, verified in 109290. Run
deployment_report.one("R542") after 109281, 109284, 109287 and
109290; then release_products.run(). R977 checked 80 stage records
and eight completed runs. Compared against R222/R696: all 266,009
scientific files matched, including 52,999 gene trees. In seven
of the eight comparisons the CPU count also changed. Two earlier
QfO inference attempts stopped without final predictions; two
launcher failures preceded inference. See R708 and R767 and the
R655 allocation inventory. No timing comparison, no further
inference of accuracy and no unqualified reproducibility claim.

54 focused tests passed. Portable replay agreed with R977 and
26 report tables verified. R614 independent Seq startup comparison
started after 109290 with 210 GiB available on the primary disk.
The input provenance check also considered the public EBI file
https://ftp.ebi.ac.uk/pub/databases/reference_proteomes/previous_releases/qfo_release-2026_02/STATS
for UP000186698. Its canonical protein count (36,352) and previous
count (36,391) differ from 36,461. This does not identify the
original release. No replacement made.

## R614, R615 and R978. Does the four-proteome cost recur?

2026-12-28 07:48 UTC. The nine allocations 109302 to 109310
completed in order with fresh outputs and all matched the R179
products by arm. 109311 read back nine measurements and 75 stage
records. Exported via deployment_report.one("R615"). For R978 ran
startup_cost.run() under /usr/bin/time -v, rechecked with
portable_audit.replay (startup_cost, R978_blocks, R978_ratios).
No correction for shared host activity (182.3 to 186.3 other busy
logical CPUs out of 192). R978 is not part of R179 or R1009.

Wall times relative to control: R138 median paired ratio 1.119
and f9409c9d 1.090. Relative to R138, f9409c9d used 0.579 times as
long in missing_taxon_search but 0.974 end to end (range 0.950
to 1.134). CPU and peak task memory were higher in two of three
blocks in the comparison of recovery builds. Do not infer a
reliable reduction in overall cost. R138 remains the reference
for the biological results. R962 started after R615.

The study overview reproduces all five recall contrasts; evidence
links and report cards checked. The new table S14 retains both
incomplete QfO runs. tables.py and verify_tables.py: 83 sheets
of measurements, 5,836 rows, 83,663 cells. The six new sheets
rejected 11 deliberate changes to status, coverage, membership
and timing. Checked all 83 guides in a headless LibreOffice proof
(titles, interpretation notes and sources). The private review
text passed the numeric readback on 239 entries; no change to
the online document. Verified title and identifier correspondence
for 45 bibliographic records; additional checks cover first-citation
order and DOCX/PDF link targets. Public scripts do not require
the private manuscript to assemble the scientific figures.

Focused tests: test_audit_bundle.py,
test_report_cards.py,
test_publication_replay.py,
test_deployment_report.py,
test_release_products.py,
test_portable_audit.py,
test_release_check.py, 62 passed on frozen01.
The three figure and editorial modules passed 17 tests in the
plotting environment. Publication rerender and full research
test inventory still due. No changes to the application.

## R1032. Pair definitions and the published comparator

2026-12-28 08:00 UTC. The methods in Supplementary Information
section 1 of Emms et al. doi:10.1038/s41592-026-03126-6 prompted
a post-selection question about how the reported units differ.
The publication corrected its Figure 2, not the local R827
measurements. The earlier comparison register
../NATURE_METHODS_COMPARATOR_PANEL_20261201.md already noted
the distinct species and parameter sets. The archived workbook
and PDF hashes match the new protocol. Verified species sets,
source sizes, known local overlaps and reference disjointness
before locking ORTHOBENCH_UNITS.md. No ranks imported, no changes
to R138 or the ten-method comparison. Costs and validation for
subsequent readers will be recorded separately.

The EBI 2025_04 STATS for UP000186698 lists 36,391 canonical
sequences, not 36,461. The DDBJ UniProt mirror also lists a file
size different from the archive. The UniProt previous_releases
README describes database files and docs rather than historical
individual reference proteome FASTAs. Preserve the archived file.
No dataset or source replaced.

## R1033. Inventory reader before new results

2026-12-28 08:03 UTC. test_journal_groups and test_raw_score
(35 tests) passed. R1033 is restricted to archived outputs and
the selected sheets in the fixed source, at most 1 CPU and 8 GiB
of memory. Reuse no cells between the article and local runs.
Run journal_groups.py R1033-ob; collect panels, cells, families,
printed. The arithmetic reader and independent check follow R1032.

Separately, the private review draft now reports the paired YGOB
Phy F1 interval relative to OrthoFinder (R1016, Table S5h). The
readback matched 242 quantities in 22 blocks. All 17 publication
checks in test_review_document, test_narrative and
test_publication_package passed. No change to the live text.

## R1033 and R1036. Preserve the first readback

2026-12-28 08:06 UTC. R1033 111788 passed. The reader exported
anonymous counts for 11 partitions; Broccoli was excluded from
this sensitivity check only. Verified R827 group and label digests
including the overlapping prediction. Withheld all three article
sheets as specified: malformed tokens, unknown IDs or missing labels.
Collected R1033 panels, cells, families, printed. Inspecting the
shared-string indices and adjacent rows in the OOXML showed seven
unlabelled continuations and corresponding incomplete tokens after
32,759 characters, not 32,767. Record this observation as the basis
for R1036 before any scores. Require both parsers to reconstruct
the exact original cells without fabricating any text or reassigning
genes. Keep the 15-species source separate from the 12-species
matched panel. Continue to withhold any unresolved sheet.

## R1037. Two file readers

2026-12-28 08:07 UTC. Fixed seven boundaries in CONTINUED_GROUPS.md.
Require a 32,759-character physical cell to be followed by the
shorter cell, not a missing row. A complete logical line can be
longer than an Excel cell. The independent XML reader checks
labels, physical row numbers, links and text. All cells must be
recovered exactly after reversal. 44 tests passed in
test_continued_groups, test_journal_groups and test_raw_score.
Use continued_groups.py R1037-ob. Keep the original inventories.

## R1037, R1034, R1035. Same predictions, different units

2026-12-28 08:19 UTC. 111789. The two parsers reconstructed 4/2/1
group continuations in Align_ST, DB and Linear with no remaining
malformed or ambiguous entries. Matched all 21 rounded measures
with 12 shared species in the precision denominator and no local
masks; other readings differed for precision only. This is a
separate check on published assignments, not a rerun of the paper.
The main ranking uses the original local pair metric.

R1034 and R1035 produced and checked 22 local readings, 19 changes
and 84 article cells. No difference in the pair counts of any
eligible local file with or without singletons. With records
retained, plus 1.54 and 0.93 pp gene recall (Seq and Phy) but
minus 0.37 and 0.06 pp gene precision. This contrasts with the
original positive pair changes. R1038 fixes a transition check
before reading new joint counts. Do not tune on these analyses.

## R962, R998. Follow-up release

111593 completed both fresh runs. Both modes on the four-species
input reproduced R179A02 and R179A03 at all registered fingerprints.
No evidence about other inputs from this experiment. Application
508da156 CI 52218389283 passed. Guard and overlap compact readers
replayed. 150 tests passed in the overlap, journal, raw score, guard,
receipt, audit and report tests (including negative controls).
R1009 started after the production lock was released. Keep its
four treatment blocks separate from R614, R179, R178b and R962.

## R1039..R1041. Precision change by assignment

2026-12-28 08:27 UTC. R1039 (111806) paired each of the 1,895
labelled genes under control and recovery in both modes. The
437 anonymous count rows matched the R1033 intersections and
paired hashes. R1040 calculated contributions exactly. In Phy,
134 genes gained reference partners with purity unchanged at one.
Nineteen genes in three families gained only outside partners.
Correct pairs contributed +0.213 pp and outside pairs -0.125 pp
to pair precision. In Seq, loss of outside partners for only two
genes contributed +0.503 pp. More genes lost purity than gained
it (84 vs 5). See the report and GENE_PRECISION.md for definitions.

R1041 conditional resampling, 20,000 draws, seed 10381228.
The pair precision change spanned zero in both modes. Gene
precision decreased in 19,997 (Seq) and 19,056 (Phy) draws with
singletons. All 70 single deletions kept both signs in both modes
with or without those records. No new reference or method tuning.
R1040 and R1041 replayed independently of the raw sources;
136 focused tests passed. Incorporate as a sensitivity analysis,
not a replacement for the locked acceptance rule.

## R1042. Diagnostic storage accounting

2026-12-28 08:51 UTC. After R1039 the primary volume fell to
203.2 GiB, below 200 GiB plus projected pending outputs. The
second local private volume had more than 580 GiB available.
Confirmed 48 additional byte-identical diagnostic files against
independent R139 to R146 originals. Copied, synced, compared
SHA-256, size and modification time, replaced each redundant file
by an atomic link and confirmed every path. 4,072,135,583 bytes,
206.5 GiB free after the change. Retain all copies and export
contents by value. No original, timed product, failed receipt,
different result or conflicting score was removed. This generated
additional disk activity during R1009 A3. Record that fact; do
not exclude the block. No result conditioned on runtime.

Check all 99 duplicate files and R815 with storage_check.py after
the timing series (one physical CPU, 4 GiB, one hour, read only
other than receipts and logs, under 1 MiB added; 190 GiB floor).
Expected sizes and links confirmed, 16 focused tests passed.
This record concerns the named diagnostic files only.

The private manuscript PDF renderer now links main figure
references to each figure page and the figure number back to
its first mention. 21 publication tests passed. In the previous
18-page proof, checking the 16 internal links changed no rendered
page at the tested resolution. Keep all private text out of git.

## R1043. Rebuild checks and untimed audit storage

28 December 2026, 09:17 UTC. The primary filesystem had 204.67 GiB
free with more than three blocks of R1009 outstanding. Maintain the
original 190 GiB per timing launch, input names and empty output
locations. Do not alter these jobs. For the four untimed readers
only, use new temporary files, pytest output and all-dataset receipts
on a separate volume with at least 200 GiB free, as specified in
REPRODUCE.md section 7. Require 190 GiB on the primary volume even
when reading only. No old results moved or deleted. This is a
storage decision before any final inventory jobs, not a change to
selection, accuracy or timing eligibility.

R1043 local check: in temporary folders on the two actual devices
call audit_space.reserve("R1043-all"), with a fresh results parent,
temporary directory and cache. Copy the 17 previous PDF masters.
Call publication_replay.iris_receipts on this set. All 17 reports
matched, with distinct file hashes. Substitute Figure 3 for Figure 2
in a second temporary set: a changed plate was rejected. The
original figures and reports were not touched. See R1043_checks
and R1043_jobs; 25 focused source history, storage and graphics
tests passed. On the previous plates, two temporary assemblies of
the supplement produced the same 666,706 bytes.

The extended --with-book check repeats assembly from exports,
including the verification tables, supplementary PDF and delivery
ZIP, using the recorded Iris inspections only after checking each
render. The target for R1031 is 118 comparisons once the 18 plates,
including S13, are available (110 masters, text and tables, eight
additional files). It does not consume the manuscript or raw data.
The method map clarifies the 64-residue half-band and the separate
20-profile filter. The private numerical check compared 248
quantities in 22 manuscript blocks against the current tables and
the six planned S16 parts; all 220 review table cells were also
reconstructed from S5a. No publication or remote document edit yet.

## R1044. Two recoverable copies of the derived QfO ablation tables

28 December 2026, 10:25 UTC. Free space reached 191.1 GiB in B4,
less than the 190 GiB per-launch reserve plus remaining output.
Do not change the protocol or omit this measurement. Rechecked the
QfO job receipts (all 12 verified.json files matched the recorded
SHA-256). Identified 48 completed, non-timing diagnostic tables
totaling 19,305,981,745 bytes. These are counterfactuals, not the
selected calls, failed attempts or timed products. First save two
independent representations: the full file on a second local
volume and a lossless Zstandard 1.5.5 archive on the original
volume. Use a single low-priority storage maintenance process.
Compare both representations and the source against the original
hash and size, sync the copies, then atomically link the same
working path to the uncompressed copy and recheck. Keep both.
There is no change to the bytes used by readers. The operation
started during B4 and is a source of concurrent host activity.

For the independent readback run ablation_archive.py --collect
R1044-all (111942, after R1042). No client-specific host paths,
user data or ablation binaries in git. 18 focused tests of this
reader, storage_check.py and audit_space.py passed. R1042 retains
the narrower original scope. The archive and original order of
R1009 remain fixed.

### R1044 maintenance completed, 10:52 UTC

All 48 uncompressed files, all 48 restored streams and every
resolved link passed the original receipt checks. Both maintenance
logs agreed on the ordered 96 verify/link events including sizes
and modification times. Secondary plain copies: 19,305,981,745
bytes. Primary archives: 2,121,739,943 bytes. Reduction on primary:
16.004 GiB, not a reduction in total storage. The two maintenance
processes took 24.76 and 1,662.16 s wall, 2.78 and 326.32 s CPU,
at most 18,048 KiB resident. This was local storage work on
finished counterfactuals, not inference. 202.88 GiB available
on the primary filesystem at the final copy. A separate Slurm
readback is pending.

File status checks occurred during B2. The archive operation
(start 10:21 UTC, first verified receipt 10:22:20, last 10:50:16)
overlapped B4 (began 10:11:24), not C1. R1009 now has two
complete blocks, eight zero exit codes and all eight direct
receipts. Both OrthoHMM2-Phy tasks A3 and B4 overlapped project
storage work. Other concurrent work also varied. Preserve all
measurements and flag the imbalance. Do not interpret observed
differences as the effect of storage activity or adjust for them.

## R1046. Additional independent receipts for diagnostic working copies

28 December 2026, 12:46 UTC. The shared primary volume fell to
192.55 GiB, a margin of 2.55 GiB over the launch floor, with the
last block running and three more launches. Do not lower the
floor. Apply the R1044 two-device method to an additional 57
counterfactual tables (guide and copy-splitting experiments) and 20
development features (arrays, not final predictions). Original
sizes totaled 8,804,840,590 bytes. Verified the source job receipts
and compared the 77 relative paths to a second inventory. All
are separate, regular files and the earlier R1044 set is disjoint.
Use separate archive filenames: compressed-features-20261228,
retaining the entire original suffix before adding .zst.
All contents and source receipts must remain available. Retain
both representations and the two private operations logs.

A separate readback, feature_archive.py --collect R1046-all,
uses 1 physical core and 4 GiB for up to an hour, job 112104
after 111942. Verification only. 28 tests passed across both
archive readers, the storage, placement and rebuild checks.
No change to the treatment order or to any scientific settings.

### R1046 storage completed, 13:10 UTC

The two private logs agreed on all 154 events. The original
8,804,840,590 bytes are available independently as plain files and
as 3,091,184,630 bytes of Zstandard archives. All 77 passed SHA-256
comparisons in both forms and after linking. Primary space recovered:
5.321 GiB. Local maintenance with low I/O priority, 928.92 s elapsed,
192.75 s CPU, maximum RSS 18,432 KiB. Free space 196.03 GiB at
13:10 UTC. Independent collection after R1044 remains pending.
Include all contents by value during export. Do not delete copies.

R1009 C3 and D1 included file metadata inventories. The actual
backup started after D1, with the first file verified at 12:53:49
and the last at 13:09:12, during D2 and D3. Together with A3 and
B4 there were four occasions of overlapping project backup work.
Shared-host timing cannot identify what fraction of a difference
was due to the extra work. No exclusions or adjustments.

### Independent backup volume, 13:24 UTC

Free space on the shared timing volume again reached 191.9 GiB.
During D3, between 13:21:41 and 13:24:30, copied only the two
new compressed backup folders to a third private, local device.
No science inputs or outputs changed. Checked the 125 compressed
file hashes and the two operations logs before and after switching
archive directories. Originals remain accessible by their working
paths, the full copies independent of the compressed copies.
196.62 GiB available on the timing volume after transfer. 169.21 s
wall and 44.88 s CPU, maximum RSS 18,432 KiB. No timings dropped.

The two collection scripts now resolve the root of each compressed
archive before opening regular files below it. Both still require
independent devices on collection and compare original uncompressed
hashes, archive hashes and decompressed bytes. All 28 focused tests
passed again. The original manifests and comparison files are
unchanged. Export the two folders by value. The private working
paths and operations logs must not be added to git.

## Direct timing results and repeatability, 28 December 2026

R1009 and R1010. The final run finished at 13:49 UTC. Every launch
qualified. Independent Slurm reader 111628 rechecked the 16 receipts,
inputs, allocation, order, monitor records and output identities.
Ran direct_review.export(), then direct_contrasts.run() under GNU
time (local R1011). portable_audit.replay reproduced R1011_outputs,
R1011_resources and R1011_ratios. report_cards.py verified 30 tables.
OrthoFinder divided by OrthoHMM2 with recovery: median paired elapsed
time 3.436 in Seq and 0.816 in Phy. The sequences took median 4.91
and 15.69 minutes (OrthoHMM2, OrthoFinder), the phylogenetic workflows
35.86 and 27.87. Phy peak task memory medians were 3.20 and 6.44 GiB.
The direction of each contrast held across all four blocks. This
applies only to the four-proteome case and the present shared host.
Retain the high activity observations and all backup overlaps. Do not
extend the claim to larger inputs or pool across timing windows.

R1047, 112179. Post hoc readback after the discovery of three tree
hashes but one topology. Examined all four fresh OrthoFinder-Phy
outputs. The first raw inspection had already suggested differing
alignment widths. of_lengths.py verified the four receipts, source
job numbers and tree hashes, canonicalized the family FASTAs by ID,
collected species-alignment site counts ignoring column order and
matched clades and lengths on the rooted trees. Compared with A,
7, 6 and 9 of the 12,236 aligned family records differed in B, C
and D. All 24,052 family sequence files and the ungapped alignments
matched. Each run inferred the same 88,890 pairs. No assertion
about why the gap placements changed. 55 focused tests passed.

R1042/R1044/R1046. Jobs 111835, 111942 and 112104 completed the
independent reads on the final storage layout. All 99 duplicates
and the R815 tree checked. Both representations of every one of
the 125 additional archived products agreed with the original
job receipts. REPRODUCE.md specifies the by-value checks. No
raw backup or working-directory links are in git.

Publication checks: S13 uses all of R1009. S15 includes R1047;
S16 measures the sensitivity to gene vs. pair scoring. Iris
identified 68 visible markers and no fixes at 176.39 mm for S13.
Shortened its title after the supplement margin check failed.
Reassembled the book after adding S15f-g to match its index
to the final workbook. Cross-checked 6,167 rows and 87,018 cells
across the 96 data sheets and their TSVs. Verified 13 supplementary
figures and three methods pages in the indexed 17-page PDF.
21 manuscript tests passed and 264 private numerical checks in
22 text blocks passed. No primary decision changed. R1031 is
job 112192 in independent temporary storage.

### R1031 and the research tests

R1031 112192 rebuilt all 118 products byte for byte after exporting
the compact materials into a fresh directory. No raw archive or
private manuscript was read. The reviewed Iris receipts were used
only for matching PDFs. R1017 112193 tests the complete set of
campaign scripts against the R138 installation. R1045 is reserved
for the final arithmetic verification without the original data.

### 14:17 UTC. Final source snapshot

R1017 112193 returned zero. The campaign suite passed 2,176 tests
with no skips. Two warnings concerned Numba caching of rank and
proposals with dynamic globals. 653 test modules, 1,603 research
Python files and unchanged frozen application. The figure and
manuscript tests are separate. The full workbook proof succeeded
on an immutable snapshot after a concurrent draft export yielded
an empty print proof. All 96 guide titles, identifiers, sources
and descriptions appeared in the rendered guide. Narrative readback
after editing still matched 264 numbers; the local manuscript proof
had 18 pages, 16 internal links, 45 references and four main figures.

Freeze this research snapshot for R981. Use application 508da156
and end R982 at job 112193, before the two inventory jobs. Selection
and production predictions have not changed.

## 2026-12-28: disposition, source attribution and portable evidence

R981 (112203) used research 7eedf0029d285232b116c5ab0c8a4af0094ef8f5
and application 508da156359b215bc2b35bc63097ddb2dacd809b after remote
verification. There were 1,216 ledger IDs, 1,285 associations, 1,850
versions of 1,610 source files and 2,827 asset histories. R982
(112204) ends with R1017 (112193). It does not claim to inventory
its own execution or later documentation. All 410 receipt logs
matched. 321 had direct and 19 had nested digests for a committed
version of the named driver. 65 did not match a driver digest.
Five were outside the command recognizer (four external simulation
checks and the paired CLI monitor). These last 70 must not be
presented as verified driver versions.

R917 and R918 include the inventories: 565 new allocations and four
updated associations, 2,428 unique jobs (2,242 completed, 159 failed,
26 cancelled, one timeout). 2,410 started and 2,407 have archived
logs. No research jobs remain in this queue. Local checks are not
Slurm allocations. Keep the failures and the older control. Do not
use the extension as extra performance observations.

Lock the R138 opt-in decision only, with no new tuning. The older
decision fingerprint remains in BEST_CONFIG.json. R1045 rebuilt the
portable evidence from the locked tables and report. An extracted
copy passed all file digests, portable_audit.py and the 30 report
tables without the original archive or an inherited PYTHONPATH.
1,162 text files plus SHA256SUMS; see R1045_payload.tsv and
R1045_jobs.tsv. ZIP SHA-256:
011633113652c4ec739ef30c1577270c4b354c1fdeadb3c03ef456a4befa6373
This verifies reported arithmetic, not raw-data reproduction. The
branch CI and private review document are checked separately.
