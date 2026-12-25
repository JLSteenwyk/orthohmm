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
