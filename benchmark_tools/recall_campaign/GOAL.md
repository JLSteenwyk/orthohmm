# /goal Improve OrthoHMM2 recall while preserving precision, computational efficiency and biological accuracy

## 1. Overarching objective

Systematically investigate, implement, benchmark and refine improvements to OrthoHMM2 that substantially increase orthology inference recall without sacrificing precision.

Continue autonomously through multiple rounds of hypothesis generation, implementation, experimentation and validation until OrthoHMM2 is demonstrably more accurate than its current implementation and competitive with or superior to OrthoFinder3 and other leading orthology inference methods.

This is a persistent research and software development objective. Do not stop after identifying potential improvements, implementing a single optimization or obtaining a modest increase in performance.

The ultimate objective is to deliver a scientifically defensible, generalizable, computationally efficient and publication-ready HMM-centered orthology inference method.

## 2. Current project context

OrthoHMM2 has recently undergone extensive computational optimization, including:

- SIMD-accelerated HMM scoring.
- K-mer prefilter optimization.
- Profile expansion optimization.
- Leiden clustering optimization.
- Improved parallelization and phylogenetic scheduling.
- Memory-efficient output generation.

These optimizations have been validated to preserve scientific predictions across OrthoBench, QfO, YGOB and Three Kingdoms.

The next major objective is improving biological accuracy.

The current implementation exhibits particularly high precision but insufficient recall on several benchmarks.

### Current OrthoHMM2-Phy performance

| Benchmark | Precision | Recall | F1 | Rank |
|---|---:|---:|---:|---:|
| OrthoBench | 81.77% | 67.76% | 74.11% | 1 |
| QfO VGNC | 99.93% | 82.14% | 90.17% | 7 |
| QfO SwissTrees | 95.52% | 73.93% | 83.35% | 2 |
| QfO TreeFam-A | 95.91% | 45.25% | 61.49% | 9 |
| Three Kingdoms | 100.00% | 77.33% | 87.21% | 8 |

### Current aggregate performance

| Configuration | Mean F1 | Mean rank |
|---|---:|---:|
| OrthoFinder-Phy | 86.90% | 1.8 |
| Broccoli | 84.74% | 3.4 |
| Hieranoid 2 | 81.11% | 5.0 |
| SonicParanoid | 80.24% | 3.6 |
| OrthoHMM2-Phy | 79.27% | 5.4 |
| OrthoMCL | 74.04% | 6.0 |
| ProteinOrtho | 73.94% | 7.4 |
| FastOMA | 71.18% | 7.6 |
| OrthoHMM2-Seq | 69.73% | 8.2 |
| OrthoFinder-Seq | 62.88% | 6.6 |

Treat these values as starting references. Verify all values against the underlying full-precision benchmark records before beginning optimization.

## 3. Performance objectives

Establish the following research targets.

| Benchmark | Current F1 | Minimum target | Aspirational target |
|---|---:|---:|---:|
| OrthoBench | 74.11% | 76% | 80% |
| VGNC | 90.17% | 95% | 99% |
| SwissTrees | 83.35% | 85% | 90% |
| TreeFam-A | 61.49% | 75% | 82% |
| Three Kingdoms | 87.21% | 95% | 99% |
| Mean F1 | 79.27% | 85% | >87% |
| Mean rank | 5.4 | ≤3.0 | ≤2.0 |

These are research objectives, not assumed achievable outcomes.

Additional objectives:

- Outperform OrthoFinder3 on as many individual benchmarks as possible.
- Achieve the highest aggregate F1 among evaluated methods.
- Improve average rank across benchmarks.
- Preserve OrthoHMM2's existing precision advantages.
- Expand OrthoHMM2's membership on precision–recall Pareto frontiers.
- Improve both OrthoHMM2-Seq and OrthoHMM2-Phy.
- Retain computational competitiveness with OrthoFinder3.

## 4. Establish strict acceptance criteria

Before evaluating new methods, establish and document the optimization and acceptance criteria.

### Precision preservation

The production default must not decrease measured precision relative to the frozen baseline on any of the five principal comparison benchmarks.

Use full-precision values, not rounded manuscript values.

Specifically:

- Do not exchange substantial precision losses for recall improvements.
- Do not allow aggregate F1 to conceal an individual benchmark regression.
- Preserve the current 100% Three Kingdoms precision where achievable.
- Investigate every observed precision regression, including small ones.
- Quantify uncertainty using appropriate paired resampling procedures.

Experimental methods that improve recall but decrease precision may be retained for investigation, but must not automatically become production defaults.

If strict precision preservation proves incompatible with substantial recall improvements, document the complete trade-off and present the empirical Pareto frontier before considering any relaxation.

Do not silently change the acceptance criteria after observing results.

### Computational performance

- Preserve the recently implemented computational optimizations.
- Target no more than a 10% runtime increase relative to the optimized baseline.
- Investigate increases exceeding 10%.
- Avoid material increases in peak memory.
- Retain efficient CPU-only execution.
- Do not introduce mandatory GPU requirements.

Larger computational investments may be explored experimentally when they produce substantial accuracy improvements, but require explicit justification before promotion.

## 5. Review the existing repositories and previous experiments

Before implementing changes:

- Inspect Git status, branches, remotes and recent commits.
- Review the application and research repositories.
- Review previous hill-climbing campaigns.
- Review successful and unsuccessful optimization experiments.
- Review the existing manuscript, supplementary materials and benchmark protocols.
- Identify previously rejected parameter combinations and algorithms.
- Determine whether previous failures warrant reconsideration given subsequent changes.
- Review relevant scientific literature and established orthology inference methods.

Use the current optimized production implementation as the frozen baseline, verifying revision `e5c44d89` and any subsequent validated changes.

Review the research records associated with revisions `e3c01905` and `44d8e6f5`.

Create separate feature branches for application development and research experimentation.

Do not modify or overwrite the frozen baseline.

## 6. First priority: determine exactly where recall is lost

Do not begin with indiscriminate parameter sweeps.

The first major deliverable should be a comprehensive, quantitative analysis of false negatives and false positives throughout the OrthoHMM2 pipeline.

For each benchmark, determine where reference relationships are lost or incorrectly assigned.

Investigate the following stages independently:

1. Sequence parsing and encoding.
2. K-mer candidate identification.
3. Candidate filtering and truncation.
4. HMM scoring.
5. Statistical significance filtering.
6. Reciprocal-best-hit identification.
7. Edge threshold determination.
8. Similarity graph construction.
9. Initial Leiden clustering.
10. Singleton assignment.
11. Profile construction and expansion.
12. Final sequence-based clustering.
13. Candidate gene family expansion.
14. Multiple sequence alignment.
15. Gene tree inference.
16. Species tree inference.
17. Gene tree rooting.
18. Duplication and speciation inference.
19. Reconciliation.
20. Ortholog pair assignment.
21. Final orthogroup construction.

For each stage, quantify:

- Reference relationships available before the stage.
- Reference relationships retained afterward.
- Newly recovered relationships.
- Relationships eliminated.
- False positives introduced or removed.
- Potentially recoverable false negatives.
- Computational cost.

Account for indirect graph connectivity and relationships recovered at later stages. Do not incorrectly assume that every true ortholog pair must have a direct similarity edge.

Distinguish missing sequence evidence from subsequent clustering or reconciliation errors.

### Required diagnostic output

Produce a table resembling the following, populated with measured values.

| Stage | Recoverable relationships | Relationships lost | Recall | Precision |
|---|---:|---:|---:|---:|
| Candidate search | | | | |
| HMM scoring | | | | |
| Graph construction | | | | |
| Initial clustering | | | | |
| Profile expansion | | | | |
| Candidate family expansion | | | | |
| Phylogenetic reconciliation | | | | |
| Final predictions | | | | |

Use benchmark-appropriate definitions and mark metrics as not applicable when they cannot be meaningfully calculated.

Prioritize downstream experiments according to this empirical evidence.

## 7. Characterize the biological causes of false negatives

Determine whether missed orthologs are disproportionately associated with:

- Evolutionary divergence.
- Ancient gene duplications.
- Recent lineage-specific duplications.
- Differential gene loss.
- Large gene families.
- Uneven family sizes.
- Short proteins.
- Long proteins.
- Variation in protein length.
- Domain rearrangements.
- Multidomain proteins.
- Partial or fragmented gene models.
- Low-complexity regions.
- Uneven taxonomic sampling.
- Species-specific evolutionary rates.
- Orthogroup fragmentation.
- Weakly connected similarity graphs.

Separate failures caused by insufficient sensitivity from failures caused by excessive specificity.

Quantify how these patterns differ among benchmarks.

Pay particular attention to the discrepancy between OrthoHMM2's strong OrthoBench performance and comparatively weak TreeFam-A and Three Kingdoms performance.

## 8. Investigate improvements to sequence-based inference

Systematically evaluate scientifically justified improvements to the existing HMM-centered sequence inference framework.

Potential areas include:

- Adaptive candidate selection.
- Improved sensitivity to divergent homologs.
- More informative score normalization.
- Sequence length and composition effects.
- Reciprocal similarity evidence.
- Confidence-aware filtering.
- Adaptive graph construction.
- Alternative edge-weighting strategies.
- Improved treatment of ambiguous similarity relationships.
- Recovery of relationships missed during initial clustering.
- Improved profile construction and assignment.
- Conservative iterative refinement.

Use the diagnostic analysis to determine which approaches deserve implementation.

Preserve HMM-based inference as the central methodological contribution. Do not replace the inference engine with DIAMOND, BLAST or another external similarity search tool.

## 9. Investigate orthogroup fragmentation

One leading hypothesis is that OrthoHMM2 separates related sequences into excessively small groups before phylogenetic inference.

Determine whether this explains the observed loss of recall.

Investigate:

- The distribution of inferred orthogroup sizes.
- Reference families distributed across multiple predicted groups.
- Within-family graph connectivity.
- Cluster fragmentation as a function of evolutionary divergence.
- Differences in family composition between OrthoHMM2 and OrthoFinder3.
- Differences between Leiden and alternative clustering approaches.
- The relationship between clustering resolution and biological accuracy.
- Whether profile expansion successfully reconnects fragmented families.

Evaluate whether larger initial candidate families can improve recall without increasing incorrect final assignments.

Maintain a clear distinction between **candidate gene families** and **final inferred orthogroups**.

## 10. Improve HMM profile expansion

Determine whether the existing profile expansion framework adequately exploits the statistical strengths of HMMs.

Investigate:

- Profile quality and representativeness.
- Sequence weighting.
- Profile diversity.
- Alignment quality.
- Conserved versus variable positions.
- Profile-based recovery of fragmented families.
- Iterative profile refinement.
- Confidence-based assignment.
- Profile-to-profile comparisons where appropriate.
- Prevention of profile drift and erroneous family merging.

Quantify the incremental contribution of each improvement through controlled ablation experiments.

Do not assume that adding more profile inference automatically improves accuracy.

## 11. Improve phylogenetic integration

This should be a major research priority if the diagnostic analysis identifies substantial losses during candidate family expansion or reconciliation.

Investigate whether phylogenetic information can recover additional orthologs that sequence-based clustering incorrectly separates.

### Candidate family expansion

Evaluate whether more inclusive candidate families improve downstream inference while preserving stringent final assignments.

Investigate the current `satellite_v2` strategy and previous alternatives.

### Gene tree and species tree accuracy

Evaluate:

- Alignment-induced inference errors.
- Gene tree reconstruction errors.
- Species tree uncertainty.
- Rooting uncertainty.
- Weakly supported internal relationships.
- Sensitivity to missing taxa.
- Effects of ancient and recent duplications.

### Reconciliation

Determine whether the current reconciliation rules incorrectly classify legitimate orthologs as paralogs or uncertain relationships.

Investigate alternative scientifically justified approaches to:

- Duplication and speciation classification.
- Orthology assignment.
- Ambiguous relationships.
- Gene loss.
- Many-to-many orthology.
- Co-ortholog recovery.
- Orthogroup membership reconciliation.

Compare existing and proposed approaches using identical upstream evidence wherever possible.

Preserve genuine phylogenetic inference.

Do not classify sequence-only shortcuts as phylogenetically informed predictions.

## 12. Investigate conservative recovery of missed orthologs

A particularly promising direction is to retain the existing high-confidence predictions while developing a complementary approach for recovering missed relationships.

The objective is to increase recall through additional supporting evidence rather than indiscriminately relaxing thresholds.

Evaluate whether independent sources of evidence can distinguish recoverable true orthologs from likely false positives.

Potential evidence includes:

- Sequence similarity.
- HMM profile support.
- Reciprocal relationships.
- Similarity graph structure.
- Taxonomic representation.
- Gene family composition.
- Phylogenetic relationships.
- Duplication history.
- Agreement among independent inference stages.

Evaluate the marginal precision of newly recovered relationships separately from the precision of the complete prediction set.

For every proposed recovery method, report:

| Metric | Value |
|---|---:|
| Existing true positives retained | |
| Existing false positives retained | |
| Newly recovered true positives | |
| Newly introduced false positives | |
| Previously correct relationships lost | |
| Precision of additional predictions | |
| Net recall improvement | |
| Net precision change | |

Reject approaches that merely inflate the number of predictions without producing reliable additional orthology assignments.

## 13. Conduct systematic, persistent hill climbing

For every optimization:

1. State the scientific hypothesis.
2. Explain the expected mechanism of improvement.
3. Identify the relevant failure mode.
4. Establish a reproducible baseline.
5. Implement the smallest defensible experimental change.
6. Run software correctness tests.
7. Evaluate benchmark performance.
8. Measure precision, recall and F1 independently.
9. Measure runtime and memory.
10. Compare against both the original baseline and current best method.
11. Retain successful changes.
12. Document and discard unsuccessful changes.
13. Reassess remaining errors.
14. Identify the next most promising experiment.

Continue through multiple rounds of optimization.

Evaluate combinations of successful changes because their effects may interact.

Use appropriate optimization approaches, including:

- Controlled parameter sweeps.
- Coordinate descent.
- Bayesian optimization where appropriate.
- Multi-objective optimization.
- Factorial experiments.
- Ablation studies.
- Pareto frontier analysis.

Do not rely exclusively on parameter optimization. Introduce methodological improvements when supported by evidence.

## 14. Benchmark hierarchy

Use the existing benchmark datasets, protocols and scoring implementations.

| Benchmark | Priority | Purpose |
|---|---|---|
| OrthoBench | Primary | Orthogroup inference |
| QfO VGNC | Primary | Curated pairwise orthology |
| QfO SwissTrees | Primary | Phylogenetically supported orthology |
| Simulations | Primary mechanistic | Known evolutionary histories |
| YGOB | Independent supporting | Generalization across organisms |
| QfO TreeFam-A | Supporting | Additional phylogenetic evidence |
| Three Kingdoms | Secondary | Deep-divergence BUSCO recovery |
| GO, EC and FAS | Supporting | Functional similarity and coverage |

Although TreeFam-A and Three Kingdoms are supporting benchmarks, their current recall deficiencies should be investigated explicitly.

Do not allow optimization of one benchmark to substantially damage another.

Retain the previously established scoring conventions, including the distinction between orthogroup membership and native pairwise orthology.

Do not modify reference datasets or scoring procedures to improve reported performance.

## 15. Prevent benchmark overfitting

Generalizability is a mandatory requirement.

Prohibit:

- Dataset-specific algorithms.
- Hard-coded species names.
- Reference-family-specific thresholds.
- Benchmark-specific default configurations.
- Detection of benchmark filenames or identifiers.
- Using reference annotations during production inference.
- Changing metric definitions to favor OrthoHMM2.
- Selecting weighting schemes solely because they improve OrthoHMM2's rank.

Recognize that the existing benchmarks have already informed method development.

Establish genuinely unexamined confirmation datasets or simulation seeds before optimization begins.

Separate development, validation and final confirmation.

Use appropriate family-level, taxonomic and evolutionary-distance holdouts.

Do not repeatedly optimize against final confirmation data.

If a confirmation dataset is examined and subsequently influences development, classify it as development-exposed and establish a new independent confirmation set.

## 16. Report multiple measures of performance

For every serious candidate method, calculate:

- Precision.
- Recall.
- F1.
- False-positive rate where meaningful.
- False-negative rate.
- Prediction coverage.
- Orthogroup fragmentation.
- Orthogroup merging.
- Number of inferred orthogroups.
- Number of predicted ortholog pairs.
- Singleton frequency.
- Runtime.
- CPU time.
- Peak memory.

Report the following complementary aggregate measures:

1. Mean F1 across all five shared F1 benchmarks.
2. Mean F1 across the three primary benchmarks.
3. Dataset-balanced mean F1, averaging QfO endpoints before combining datasets.
4. Mean rank across the five shared F1 benchmarks.
5. Precision–recall Pareto frontier membership within each benchmark.
6. Joint Pareto frontier membership across the primary F1 benchmarks.

Preserve the existing manuscript definitions so that comparisons remain consistent.

Do not combine GO, EC or FAS similarity scores with F1 scores.

## 17. Compare against competing software

Maintain comparisons against:

- OrthoFinder3-Phy v3.1.5.
- OrthoFinder3-Seq v3.1.5.
- Broccoli.
- Hieranoid 2.
- SonicParanoid.
- ProteinOrtho.
- FastOMA.
- OrthoMCL 1.4.

Reuse verified comparator results whenever the input datasets, scoring procedures and evaluation conditions remain unchanged.

Do not unnecessarily rerun expensive competing methods.

Where a comparison is not equivalent, document the discrepancy and rerun the affected analysis.

## 18. Maintain computational efficiency

Use the local Threadripper as the primary computational host.

- Use Slurm for substantial computational jobs.
- Respect available CPU and memory allocations.
- Parallelize independent development experiments where resources permit.
- Use 32 physical CPU cores and 128 GiB RAM for matched-resource runtime comparisons.
- Do not require the DGX.
- Do not require an exclusively idle machine.
- Do not stop or suspend unrelated workloads.
- Record competing host activity.
- Use fresh output directories for final validation.

Reuse existing intermediate results during development when doing so is scientifically valid.

For example, downstream methodological changes should not require repeating expensive upstream computations when the relevant upstream results are unchanged.

Final production candidates must undergo fresh end-to-end validation.

## 19. Manage disk space responsibly

The current filesystem has limited free space.

Before launching substantial experiments:

- Check available disk space.
- Estimate storage requirements.
- Identify reusable intermediate results.
- Avoid duplicating large datasets.
- Use lossless compression where appropriate.
- Maintain an inventory of important experimental artifacts.

Preserve:

- Original input datasets.
- Reference annotations.
- Final benchmark predictions.
- Accepted optimization results.
- Reproducibility manifests.
- Manuscript materials.
- Necessary intermediate evidence.
- Records of unsuccessful experiments.

Do not delete unique scientific evidence or irreplaceable files.

## 20. Maintain software quality

Preserve:

- Existing command-line functionality.
- Backward compatibility.
- Straightforward installation.
- Deterministic execution.
- Native and fallback implementations.
- Existing computational optimizations.
- Documentation and code coverage.
- Cross-platform compatibility.

Add unit and integration tests for every accepted methodological improvement.

Test difficult cases involving:

- Empty and singleton families.
- Identical sequences.
- Tied scores.
- Multiple paralogs.
- Missing taxa.
- Large gene families.
- Ambiguous assignments.
- Variable CPU allocations.
- Numerical stability.
- Deterministic ordering.

Maintain two primary user-facing configurations:

- OrthoHMM2-Seq.
- OrthoHMM2-Phy.

Avoid proliferating experimental modes in the public interface. Experimental configurations should remain in the research environment until sufficiently validated.

## 21. Commit and push throughout development

**Committing and pushing is mandatory throughout this objective.**

Use the existing separation between the public application repository and the research repository.

### Public application repository

`orthohmm-application`

Commit and push:

- Validated algorithmic improvements.
- Production implementation changes.
- Unit and integration tests.
- Documentation.
- Necessary packaging changes.

### Research repository

`orthohmm-confirmation-research`

Commit and push:

- Diagnostic infrastructure.
- Benchmarking scripts.
- Experimental protocols.
- Parameter sweeps.
- Evaluation procedures.
- Compact results tables.
- Reproducibility manifests.
- Records of accepted and rejected experiments.
- Manuscript preparation scripts.

### Required Git workflow

1. Inspect repository status and remote configuration.
2. Preserve unrelated user changes.
3. Establish dedicated feature branches.
4. Commit and push the initial diagnostic infrastructure.
5. Commit and push each independently validated improvement.
6. Run relevant tests before each push.
7. Verify that commits exist on the remote.
8. Monitor GitHub CI.
9. Resolve failures introduced by the changes.
10. Maintain a clear history of experimental decisions.

Do not wait until the end of the campaign to commit and push.

Do not commit raw benchmark datasets, unnecessary generated files, credentials, large binaries or private information.

## 22. Maintain a persistent research record

Create and continuously update:

- `GOAL.md`
- `RESEARCH_LOG.md`
- `EXPERIMENTS.tsv`
- `BEST_CONFIG.json`
- `BENCHMARK_SUMMARY.tsv`
- `REJECTED_EXPERIMENTS.md`
- `NEXT_STEPS.md`

These records should live in the research repository.

Every experiment should have a unique identifier and record:

- Hypothesis.
- Application commit.
- Research commit.
- Configuration.
- Input provenance.
- Dataset.
- Runtime and memory.
- Precision, recall and F1.
- Baseline differences.
- Acceptance decision.
- Reason for acceptance or rejection.
- Recommended next experiment.

Ensure another model can resume the campaign without reconstructing the entire conversation.

After every context reset or interruption, inspect these records and resume from the latest verified checkpoint.

## 23. Update the manuscript after optimization

Do not prematurely update the manuscript with experimental results.

Once a final optimized configuration has been selected and independently validated, update the existing Google Doc:

Use the document in the original workspace ORTHOHMM2_RECALL_GOAL.md.
Only its private link is omitted from this research copy. Original SHA-256:
228079e6cffc4da8771ec842d6eae2fb74a241ad68efdf40fabaf18d6df98925

Maintain the title:

**OrthoHMM2: HMM-centered orthology inference**

Update:

- Abstract.
- Introduction.
- Materials and Methods.
- Results.
- Discussion.
- Figure legends.
- Supplementary figures.
- Supplementary tables.
- Data and software availability.
- Reproducibility documentation.

In particular, update:

- Figure 2: Aggregate F1, mean rank and weighting sensitivity.
- Figure 3: Individual benchmark performance and precision–recall Pareto frontiers.
- Relevant comparisons of original and expanded candidate families.
- Computational performance and scaling analyses.

Use:

- Iris scientific figure skills.
- Scientific plotting skills.
- The established scientific writing guides.
- Arial typography.
- Existing software colors.
- Full software names.
- Seq and Phy suffixes.

Preserve single authorship, existing user edits and comments.

Avoid first-person language.

Maintain the manuscript's suitability for *Nucleic Acids Research*.

Do not introduce unsupported claims.

## 24. Completion criteria

This goal is complete only when:

- The principal causes of OrthoHMM2's recall deficiencies have been quantitatively established.
- Multiple scientifically distinct improvement strategies have been implemented and evaluated.
- Successful changes have been combined and independently validated.
- Precision has been preserved according to the predefined acceptance criteria.
- Recall has improved substantially across multiple benchmarks.
- Aggregate F1 and average rank have improved.
- Performance generalizes beyond the development datasets.
- Computational efficiency remains competitive.
- All relevant tests and continuous integration workflows pass.
- Accepted software and research changes have been committed and pushed.
- Manuscript figures and text reflect the final verified results.
- A complete reproducible research report has been produced.

If the performance targets cannot be achieved, completion requires compelling experimental evidence demonstrating the limiting factors, explored alternatives, observed trade-offs and remaining opportunities.

Failure to outperform OrthoFinder3 is not itself a reason to stop experimenting.

## 25. Persistent execution instructions

Work autonomously and persistently throughout this project.

Do not stop after:

- Producing a plan.
- Performing the initial diagnostic analysis.
- Completing one parameter sweep.
- Obtaining one successful improvement.
- Encountering a failed experiment.
- Submitting a long-running computational job.
- Discovering a previously documented nonblocking limitation.

Continue productive work while long-running analyses execute.

Monitor jobs, diagnose failures, preserve intermediate evidence and retry when scientifically justified.

Provide concise progress updates at meaningful milestones, including quantitative before-and-after comparisons.

Request user input only when a genuinely consequential scientific decision, authorization requirement or external dependency cannot reasonably be resolved independently.

**The overarching objective is to develop an HMM-centered orthology inference method that recovers substantially more true orthologs without sacrificing precision, computational efficiency, reproducibility or scientific generalizability.**
