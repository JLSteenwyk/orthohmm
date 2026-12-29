# Joint accuracy work log

2026-12-28 21:36 UTC. J000: checked both branch tips, R138 native build
and Leiden hashes, the no-recovery inventory, R493, R993, R393,
R494, R563-569, R911 and the earlier handoff. No inference yet.
The original volume is nearly full. Store new raw data separately
on the local system disk. No changes to prior run records or defaults.

21:51 UTC J001/J002: 873bf830 pushed and verified. The production
driver checked both installed inventories. Five tests passed with
ResourceWarning treated as an error after replacing the inherited
adapter with a checked input reader which closes each file. Slurm
112967 (D0) and 112968_[1-7%3] (D1-D7 after D0 succeeds) submitted
at four physical CPUs and 7 GiB per task. Both queued as of this
entry. All four arms and all four views in each history.

J003 fixed before outputs. Independent scoring, common-gene audit
and leave-target-out eligibility. Six further tests passed, including
32 random checks of metrics against the established scorer. Predicted
species presence is a proxy, not a label. Run joint_audit.py J003-D0
J002-D0 after the pilot and joint_audit.py J003-main J002-D0 ...
J002-D7 in a separate readback after all histories. Do not count
the pilot readback as an independent observation.

21:58 UTC. The commit 8d6f2e29 passed 11 tests locally. Separate audit
allocations 112990 (D0) and 112991 (all). J004-J006 registered while
112967 and 112968 still pending. Prior calibration R391..396 saw
oracle scope; the new design deliberately operates on inferred groups
and includes both retained and uncalled pairs. Preserve the ablations.

22:10 UTC. 8346fc9f pushed. D0 started about 21:59 UTC. J004 passed
18 tests including exact swap and tie checks. A technical read of
completed intact Seq+Phy arms confirmed 23,304 and 7,680 candidate
rows respectively, no non-finite values or swaps. No fitting yet.
The number of eligible interactions is not the number of new pairs.
J004 exports label-free evidence, scoped to observed proteomes and
the indicated R138 arm. Run witness_extract.py J004-Dn J002-Dn. Keep
the J004 code fixed while waiting for and running these jobs.

22:19 UTC. J004 code 482be4a4. Slurm 113007 (D0) and
113008_[1-7%3] after matching J002 tasks. J004 bounds compare
any independently removable FP and addable TP, ignoring consistency
constraints, i.e. an optimistic diagnostic ceiling never a prediction.
J005 uses equal history-view totals, with all optimization and
reporting labels separate from feature extraction. J006 uses connected
components on protected atoms and reciprocal untied mean support for
joins. A literal pair-set implementation agrees over 240 constructed
action evaluations. 31 local tests passed, including fixed-fold and
exclusion checks and no-change scores. Run witness_scope.py J004-scope
D0 ... D7, witness_learn.py J005-<mode>-<fold> <fold> <mode>.
Do not count J004-pilot-scope D0 as an independent history.

22:26 UTC. 3f93eea3 pushed. Pilot Slurm 112967, 112990, 113007
complete. D0 all 16 arms scored, exact independent audit. R138
Phy on both masks: 450 FP, including 429 from ancestral copies;
53 of 65 FN inside the same candidate (18 inside a root). D0
J004: no eligible cross-boundary joins in either mode/any view.
This is the pilot, not a claim across histories. J004 pilot/overall
bounds 113036/113037, J005 Seq/Phy arrays 113042/113043 after
113007 and 113008, one CPU per fit. J006 readback tests passed,
34 local tests cumulatively. Each of the 57 policies per mode and
the matched control uses one test fold per entire history. Uncertainty
is a paired 20,000-resample percentile interval on history means
(814144), descriptive and not selection-adjusted or a refit CI.
Run witness_readback.py J006-<mode> <mode> after all fits and scopes.
Also record condition and size/divergence effects. Pilot suggests
the need for tree-aware joint edits; consult R625-628 to avoid
repeating a positive-only closure.

22:28 UTC. J006 24e8761d pushed. J004 D0 scope 113036 succeeded:
R138 Phy both masks had 277/450 FP in mutable boundaries, no reachable
FN. J006 113050/113051 held on complete J003, J004 and mode-specific
J005. D1 intact control vs R138 P/R Seq .78554/.72735 vs .79795/.85062,
Phy .98482/.75621 vs .97489/.85280. J007-J010 registered based on D0
and these arm summaries. D1-D3 running. No V/H or real readback.

22:34 UTC. J007/J008 extraction passes five new tests and a technical
D0 read: 5,200 event LCAs in the double-mask view; all four guides
were binary and all observed reconciled sources agreed with their
declared memberships and overlap. On D0 double-mask, 10,554 Seq and
10,636 Phy interaction feature rows, including 10,492 and 8,603
existing calls respectively. These are prediction inputs, not scores.
Run ancestry_extract.py J008-Dn Dn after J004-Dn; validate receipts
before associating truth. Keep original job and source files frozen.

22:39 UTC. 57c19d3f pushed. J008 Slurm 113070 complete, and
113071_[1-7%3] after each paired 113008. J007/J008 association
passed two new tests and technical readback on D0. Every original
called edge reappears with its actual status. In D0 with both masks,
232 Phy FP were bypassed, 45 crossed sources within recovery, 53
had a speciation LCA, 120 uncertain. Of 53 reachable Phy FN, 30
had an uncertain LCA and 23 a duplication LCA (18 multiple overlap).
No inference about transfer. Run ancestry_audit.py J007-main D0 ...
D7 and ancestry_learn.py J008-<mode>-<fold> <fold> <mode> after
the entire extraction series. Cumulative 41 tests on component
suites. J002 D1-D3 running.

22:54 UTC. c1bec3b6 pushed; J007 113080 and J008 fits
113081/113082 pending upstream. Additional interim J003 readback
113092 (D1-D3) succeeded. D0-D3 complete: high-rate Phy 7,286
of 11,802 FN pair observations disconnected and no primary hit,
low-rate 44 of 1,488. Four masks are repeated observations. See
J003-interim in the raw study folder, not an additional replicate.
D4-D6 running. Consider distinct remote search scope.

J009/J010 passed 53 tests (full local suite). Found and fixed
a truncated-guide validation hole before any use. One test also
exposed a scientific point: even t=.95, b=.15, where no *individual*
new link can be favorable, can require an indirect new pair in a
joint tree change. Expanded the report to mark changed pairs with
non-favorable or zero individual contribution (relative to prior)
including TP and FP. Counterexample in test_readback.py. No
parameter changes. New tree hypotheses require independent witness
verification at every split; disjoint tied mergers are deterministic,
unresolved ties abstain. Run ancestry_execute.py J009-{mode} {mode}
after all corresponding J008 folds. Then ancestry_readback.py
J010-{mode} {mode}. Estimates will be exploratory; no V or H yet.

23:01 UTC. J009/J010 d1d4fa0b pushed, downstream 113097, 113098,
113100, 113101. D0-D3 complete. J011 replay design registered.
Two further tests passed: all nine directed species comparisons
match the ordinary scorer and reordering cannot change selected
shared proteins. Verify every retained R138 hit identity and
normalized value, original candidate total and intact score re-use
before diagnostics or downstream scientific interpretations. Native
CPU kernels only, two physical cores. Run search_replay.py J011-Dn
Dn only after J004-Dn; audit D1 before the remaining histories.

23:08 UTC. 37bb81b1 pushed. J011-D1 pilot 113106 complete with
exact candidate count, directed retained identities and normalized scores
matched in each view. Slurm 113111 D0/D2/D3, 113112 D4:D7, interim
audit 113121 complete on D0:D3, final 113122 waiting. J011.md
assessment code tested including a directional mismatch, with summed
miss counts. The initial findings and next predeclared test are in
J012.md. No cross-fit result inspected, no V/H. Distinguish interim
observations from independent replicates.

23:12 UTC. J012 passed all seven search/replay tests with runtime and
resource warnings as errors; repaired a fixture with reverse-oriented
integer pair and skipped empty labels. Technical D1 intact Phy read:
primary J012 recipe 1,954 directed vs 86,426 existing candidates,
126 to 102 connected blocks. Not a speed or accuracy conclusion.
Run remote_extract.py J012-Dn Dn after corresponding J008 extraction.
No use of the J011 exhaustive table during prediction.

23:18 UTC. 9c518d54 pushed, J012 113133 complete D0-D3,
113134 D4 done, D5-D7 awaiting J008. J013 adds selective evidence
only for missing cells inside accepted components. Independent
remote_audit.py compares both the J012 shortlist and J013 directed
scores to the complete J011 score replay after predictions. Tests
cover ordering, extra scope, diagonal exclusion and unchanged
original edges. Four new passing tests. Run remote_rescore.py
J013-Dn Dn, then remote_audit.py J013-main D0 ... D7.

23:22 UTC. af0ba639 pushed. J013 pilot 113166, remaining 113169/170,
pilot check 113174 passed, main 113175 pending. D1 intact Phy:
1,671 of 1,845 outside J008 now inside the wider scope, **not**
recovered. Nominations 1,954 directed HMM scores (2.26% primary)
and selective completion 28,036 (32.44% primary) vs 86,426
original candidates in the small input, no matched timing here.
65 local tests passed together, including grid and exposure checks.
Run remote_fit.py J014-{mode}-{index} {index} {mode} after
J013-main; remote_predict.py J015-proposals-{mode} {mode}, then
remote_readback.py J015-{mode} {mode}. Only expanded scope,
with and without additional in-scope scoring, no parameter search
on any non-D set.

23:31 UTC. J014/15 42f8e002 pushed and verified; jobs 113180/181,
113182/183 and 113184/185 await all D histories. No fitted results
yet. J016.md registers shifted-development controls and additional
checks for the single D selection. Stress test code passed four
tests incl. both substitution models, caller RNG isolation, nested
duplications and repeated truth hashes. Run stress_runs.py J016-Un
Un (Slurm four physical cores, 8 GiB/task, U0 then U1..7 %2).
Alternate in a counterbalanced order (Seq first U0,3,5,6).

23:40 UTC. c1ecd4de pushed, J016 113193 pilot complete,
113194 pending. J013-D6 stopped in intact Seq at the exact query
orientation check; see REJECTED_EXPERIMENTS.md. Before any J005+
fold fits, recorded the precise additional stratum rules in J017.md,
after checking J016 U0 for technical success only. One proposal
per mode; never rank by U. J008b/J012b/J013b denote recomputation,
NOT three new policies. All settings identical except a numeric
symmetry correction. Preserve all output directories. Repeat
ancestry_extract.py J008b-Dn Dn, remote_extract.py J012b-Dn Dn,
remote_rescore.py J013b-Dn Dn. Then stability_audit.py J013-parity.
Other driver arguments unchanged. Run development_selection.py
J017-selection with the full J003 directory as --control. Passed
18 focused tests and a 54,479-row exact D6 symmetry diagnostic.

23:45 UTC. 5ed451cd verified. New Slurm IDs 113203/04/05
J008b/J012b/J013b in order, 113206/07/08/09 J007/J011/parity/J013
audits. Ordered J008, J009, J010, J014, J015 proposal and readback
113231..236 Seq, 113237..242 Phy. J017 selection 113243. Reference
J003-main complete (112991, 128/128, n=8 histories). R138 Phy
FP=24,967, 23,816 ancestral, 1,151 within-founder, with 6,115
bypass, 6,001 recovery, 6,380 annotated speciation, 6,471 uncertain.
J011 high-rate misses: 22,839/33,749 would pass the existing cutoff,
but yielding 70,155 extra erroneous predictions if the uncalled new
hits were used directly. Counts include dependent views. Preserve the
new search only as a hypothesis generator.

J017 numeric tables pass 3 tests: training library, portable reference
evaluator and compiled evaluator produce identical probabilities,
including tests of branch equality, missing data and invalid trees.
Run freeze_development.py J017-lock-{mode} J017-selection {mode}
only on a mode with a D qualifier. No scores outside D requested.

23:49 UTC. c7440da6 pushed. All corrected J008b/J012b/J013b
extractions passed; J013-parity compared 160 complete source
bundles (no changed value) and J013 verified all additional directed
scores. Diagnostics and final tables independently regenerated
and byte-identical after a stronger completeness check. Controls
and paired results in D_BASELINES.md. Adjusted own queued J005
remaining tasks to 20 min and J016 remaining tasks to 46 min
to permit backfilling. Same resource settings otherwise. J010 Seq
and J006 Phy read only, not used to modify the decision.

23:54 UTC. 2894c66a verified. J017-selection 113243 complete:
D_choice.json. J015 augmented for both modes. Across 254 non-control
policies (40 ineligible ablations), 16 Seq / 15 Phy eligible. No
selection on U, V, H or natural inputs. Independent numeric
readback of all 32 views per policy reproduced every screening
criterion. Both selected methods improved precision in 8/8
histories and F1 in 8/8. Lower-rate histories on average lose
0.26 pp Seq and 0.44 pp Phy recall; see D_strata.tsv and
D_intervals.tsv. These are descriptive post-selection estimates.
Slurm 113275/276 refit D only. Three new tests and 8/8 D0
double-mask design replays (both modes, boundary, primary and both
wider search methods) passed. Testing guide agreement required a
coherent, rather than tied and incompatible, example. Run
transfer_predict.py J017-replay-{mode}-Dn J017-selection
J017-lock-{mode} Dn {mode} on two cores before replacing
J017-replay-{mode}-Dn with J017-predict-{mode}-Un and Dn with Un.

23:58 UTC. e5e57dd7 pushed. Full-library scores = numeric readback
for each D training record; numeric model hashes in D_lock.json.
J017 replay 113278 (Seq) / 113281 (Phy), followed by pilot U0
113279 / 113282 and remaining U1..7 113280 / 113283. Each U array
task requires its matching J016 control. All 86 tests passed;
D1 technical denominator replay also passed from final predictions
under each refit (do not report in-sample accuracy). Compare frozen
inputs again by file name and digest. Run stress_readback.py
J017-stress only after both complete U arrays. Inspect all mean,
by-rate and by-history measures, no automatic transfer to V.
Simulation shifts do not substitute for empirical tests.

2026-12-29 00:02 UTC. 06f26c3a pushed. J017-stress scheduled
after both U arrays (113313). 64/64 D replay bundles passed both
exact and structural checks. 932,168 Seq and 931,537 Phy feature
rows. No U score readback yet. Prospective validation protocol
J018.md; both panels are closed. No permission check can pass now.
Passed three tests: label-free LG and JTT simulation reproducibility
on a test seed, closed panels, and noncompensatory gates.
Conditional four-core CLI: held_control.py Vn J018-Vn or Hn
J019-Hn after per-mode review. Run held_review.py J018-review V
or held_review.py J019-review H, respectively.

00:06 UTC. fc355d83 verified. J017-changes (113335) recomputed
all selected edits, including zero and unfavorable individual
contributions. Every view matched the prior out-of-fold ledger.
See D_BASELINES.md and D_changes.tsv. Two new tests passed.
No threshold, choice or assignment change. U0..5 baselines
complete, U6 running; no scoring before the complete panel.

00:17 UTC. a0fe538a pushed. U0..7 16/16 R138 CLIs and
16/16 predictions completed (113193/194, 113279/280/282/283).
J017-stress Slurm 113313. Both candidates fail. Compact U_ tables
copied from the verified scoring directory. Across eight stress
histories (equal weight; mean F1 not F1 of means), P/R/F1 in %:
Seq 71.41/97.57/82.21 -> 86.45/93.04/89.53; Phy
97.91/94.42/96.10 -> 99.62/84.74/91.54. Equal-history recall
changes (pp; paired 95% percentile intervals with 20,000 samples)
-4.52 [-6.40,-2.27] and -9.68 [-11.64,-7.68]. Gene recall
drops 4.75 and 9.05 pp. Withhold validation and confirmation.
No empirical extrapolation. J017 bounded projection parity jobs
113356/357 remain technical checks, not alternative policies.

00:27 UTC. cef4bb9d verified. Fifteen replay and scoring unit
tests passed; seven audit and bounded tests passed. Slurm 113381,
113382, 113393: shift_extract.py J020-Un Un (2 physical CPUs)
and shift_audit.py J020-audit after both extractions complete.
The preliminary counts from archived probability, event and
truth sets are recorded prospectively in J021.md; compare to
the full attribution. U is now explicitly development data.

Technical J017 batch_audit.py J017-batch-Dn Dn passed on 64/64
mode/views (113356/357) using single-threaded native scoring.
770 batches, 1,863,705 interaction rows: identical full feature
tables, predictions, original calls, event records, partitions,
new and removed pairs and projection counts. Tested only for
the D-only augmented models. No time or empirical memory claim.
Keep the batching implementation for later verification.

00:35 UTC. 4f9a5eb0 verified. J021 mixed_cases.py J021-K K
(K = D0..7 or U0..7; Slurm 113403/404/405). D0 passed.
The 24 additional features are defined in profile_contrast.py.
Within each proposed scope use log of J013 self_relative with
a .02 floor. Compare opposing and parallel assignments on focal
taxa, compute dispersion across other species and contrast all
available copies within each species. Include normalized profile
variation, best common partner shortfall and opposite log ratios;
no absolute lengths or simulated labels. Require bitwise symmetry.
No new alignments. Test equalized history and view weights, positive
and negative development examples, duplicate, missing and held
examples, altered data and technical replay. All 108 tests passed
before J023. J022 mixed_fit.py J022-{mode}-i i {mode}, i=0..3
requires J020 audit and J021 exact coverage. One CPU per fit.

00:40 UTC. 14fe5327 verified. J020 audit 113393 confirmed the
preliminary counts exactly. U_TRANSFER.md includes strength,
context, opportunity and length checks; original judgments stand.
Mixed method testing in progress. Eight D histories with 64 verified
mode/contexts, U extraction in progress. New 16 case checks passed
following a test-only failure on an absent inertia parameter
for the no-change control; pass 0 as required by the established
counter, before any decision job. J022 arrays 113411/412; J023
mixed_project.py J023-{mode} {mode}, 113425/427; J024
mixed_review.py J024-{mode} {mode}, 113426/428. All afterok.
Every guarded block compared with its unguarded sibling. Do not
open T before confirming the single D/U selection per mode.

00:53 UTC. 842a0146 verified. J021 80/80 mode-views passed;
1,488,463 Seq and 1,488,866 Phy interactions with reversible
evidence. J022 in progress. J024-selection Slurm 113458 depends
on both reviews. See J025.md for the selection audit and locked
transfer procedure. J025 drivers tested on a separate unit seed;
no T, V or H generated. Twelve tests passed, including approval
failures, random input invariance, mode-specific projections and
independent gate checks. No evidence of natural efficacy yet.

01:07 UTC. b297dc20 verified. 113411/412 all 8 folds passed;
mixed_calibration.py J024-calibration 113482 compared with
J014 and the held J017 scores, separately. See DU_CALIBRATION.md.
J023 and J024 all complete, including 113458 independently
recomputing 3,200 decisions. J024-selection receipt
7e0a0655e373c9d704ca3da752cd2be6b8e610f4830600d79547337093066ef6.
See DU_RESULTS.md including unfavorable cases. D and U
out-of-fold only. Both modes meet all requirements for T.

J024 refits (113487/488) used D+U only. Numeric matches on all
2,977,329 interactions, feature counts 122/137, 90 trees each.
mixed_replay.py J024-replay-{mode} {mode} (113489/490) deployed
the out-of-fold numeric models on all 80 cases, compared to
J023 for every score, event, group, and change, and verified
independent counts. J024 technical comparison and calibration
tests passed. DU_T_permit.json approves fresh stress, no others.
Do not change a model following T results.

01:14 UTC. 32821fae verified and J025 mixed_panel.py Tn J025-Tn
submitted under DU_T_permit.json, four CPUs each, Slurm array
113494 and dependent 113495. V and H closed. J028.md specifies
a control-only audit; empirical deployments remain prohibited.

01:20 UTC. J028 control-only scripts. Unit test found numeric
group ID zero is not a valid name for the pillar scorer: use
g0 etc., no change to membership. All 133 tests passed with
ResourceWarning strict. Slurm 113506 indices 0..7, two modes in
order seq/phy for each of ob, ygob, three, qfo. Command:
empirical_archive.py J028-audit-{i} {i}, one CPU. Use no
J028 score in training, selecting or approving a simulator trial.

01:28 UTC. 89404a0a verified. For scheduler backfill changed
only still-pending J025 T4..7 wall caps from 60 to 32 minutes,
J028 audit indices 0..5 from 80 to 25 minutes and 6..7 from
80 to 39 minutes. Same job IDs, commands, inputs, memory and CPUs.
First seven J028 data/mode checks verified. J029 (113524/525)
mixed_stream_check.py J029-{mode} {mode}, one CPU each, held D/U
folds. A mock lacking the Phy event bank failed key equality;
reject a missing guide/event source explicitly and correct mock.
All 8 affected tests passed.

01:33 UTC. J028 8/8 complete and J029 113524/525/531 complete,
see J029.md. J030 113532/533 exact edit decomposition on D/U,
113534 conditional on 113495. A handwritten test expectation
used half the true-positive coefficient, corrected to (1-.80)
per TP divided by 100. No change to formula. 15 technical tests
and 4 decomposition tests passed. See J030.md. No application
change, independent panels still gated. J025 T0..3 complete,
T4 and T5 running, T6 and T7 pending. No interim decision.

01:45 UTC. d092dca8 verified. No fresh score readback. J031
product_replay.py J031-{mode} {mode}, Slurm 113541/542. All 80
development cases matched. Validate untouched roots and sources,
all candidate scope cardinalities, signs and direct assignments,
Phy guide, event products and native call accounting. Byte-checked
saved and reread membership / Phy pairs. Additional four-physical-
core preflight on D0 intact, D7 both and U0/U7 stress: 113544/545
forecast_preflight.py J031b-{mode} {mode}. Exact file digests in
all 8 comparisons to J031, including altered calls; not a primary
timing. Ten relevant tests passed. J032.md registered conditional
readback. Forecast drivers are inactive without a reviewed T/V/H
chain and DU_E_permit.json. Do not create the latter until eligible.
J035.md diagnoses remaining held D/U errors without new policies.

01:51 UTC. e80cc2c8 verified. J035 two diagnostic jobs
113550/551. All 80 held D/U observations reviewed, same targets
and choices as J024. See DU_RESIDUAL.md for the distinction
between co-membership and speciation. Four tests passed,
including brute-force partitions on a small duplicated case.
No T scores read during this work.

01:56 UTC. fd21cf23 verified before T scoring. J025 all 8
completed, J025-review 113495 and J030-T 113534 passed. Readback
39ae23a397a6561d0c8d72370ea80ff5a76f33d3bf6fbb68bebeb4efdfa6d442.
Both numerical checks met. See T_REVIEW.md for by-rate and
omission checks. Exclude Seq on repeated low-rate recall loss,
approve Phy validation only. All controls still required. No
W/B/C eligibility or empirical permission.

02:10 UTC. c2cd4156 reviewed and pushed before J026. Separate
authorization readback returned only Phy; seven tests passed.
J026 V 113558 arrays four cases, 113559 readback, 113560
accounting dependent on successful completion. Ignore all
intermediate results. 5bbbb129 verified before J036 first
stage, Slurm 113571 and 113572, six fits per mode excluding
two folds. J037 nested_fit.folders checks exclusion in training,
relationship_support uses per-taxon max support, contradiction,
alternative support and copy disagreement. Two training widths
per mode. Test both focal orientations for every context, replay
numeric tables exactly. Ten fit and relationship tests passed.
Read-only preflight in both modes using J036-0, D0 intact and
U1 stress: 27,668/27,668 and 38,810/38,570 comparisons assembled
without order, coverage or feature errors. No change to J026.

02:19 UTC. 0dcf9cc2 and cf33977e verified. J036 finished all
12 first fits. Second-stage jobs 113588 and 113589 as J037, two
widths per mode. J038 113602 and 113603 dependent projections;
see J038.md. Compared each step with exhaustive neighboring
partitions at sizes 2 to 9 (96 cases), including ties, and
24 permutation cases, 4 repeats per case. Test fixture corrected
to use actual pair type. Seventeen checks passed, plus J039
gate and edit count tests. Independent preflight: compared every
field of the earlier two controls in both modes for D0 intact
and U1 stress. Eight exact comparisons. Still running V; no
candidate review or follow-up authorization on that panel.

02:30 UTC. 734cedd7 and 1968db68 verified. Full local joint
suite 181 tests passed. J037 through J039 complete. J039 selection
113619 rederived every decision and compared all four axes.
Two preliminarily eligible Seq and eight Phy policies. Chosen
mean_combined_20_plain and relational_35_plain per preregistration,
neither with relocation. Review slow Seq changes, high-rate Phy
D5/U5 and post-root paralogs on held D/U. No approval yet.
06c28475 verified J033 scoring infrastructure only, 15 tests
passed after correcting mock evidence overwrite. V0,V1 complete,
V2,V3 running. No readback until 113559/560 succeed.

02:34 UTC. 91fffd61 verified before replay. J039-replay-{mode}
Slurm 113638/639 succeeded on all selected cases. See
J039_RESULTS.md for benefits, failures and the stricter W
diagnostic stopping condition before any transfer. Refit only
the selected second stages on J022 out-of-fold predictions over
all D/U and retain the separate J024 primary tables. Do not
permit B, C or natural readback from these simulations.

02:40 UTC. 271986c0 verified before refits 113644/645 on held
D/U first-stage probability inputs. J039 second-stage models
sealed; retain the J024 core. Thirteen series, replay, accounting
and rule tests passed using only unit seeds. J040_W_permit.json
and J040_lock.json. No substitution or retuning. V2 and V3
continuing the previous independent validation.

02:43 UTC. 1b7c13da verified; J040 W Slurm 113652 and
after-success full readback 113653. Explicitly tested that
W loads only the two recorded choices and B,C are closed.
J041 uses only D/U, not W or V. V still in progress.

02:49-03:00 UTC. 9e141410 before J042/3. W0 (113654) frozen
R138 CLI completed but failed root consistency verification.
No J039 forecast in this history. Remaining W trial results
stay unread. The three-species independent application fixture
produced 13 vs 5 native calls depending solely on the presence
of an unrelated merge. 62 focused tests passed after a934803a;
fix pushed to the separate application feature branch, not used
for experiments. J049 records a technical repeat only. Archived
J028/J029 control and recovery Phy merge traces both nonempty:
QfO 40291, YGOB 1042, OrthoBench 8440, Three Kingdoms 21444.
Each count equals the manifest constraints. J028 verified root
containment on all these files. This empty-trace issue does not
affect those scores.

02:58 UTC. V sealed and scored with 113559/560 after all 113558
jobs passed. Reject on dropout precision at full precision, despite
the improvement in aggregate. See V_REVIEW.md. No H, empirical
candidate scoring or production nomination. Separate J042 onward
on D and U remains independent of all the above.

03:07 UTC. f3df2f1b verified before 113726; frozen W0 technical
repeat matched the 15 selected scientific products byte for byte.
J042/3 complete. J044 arrays 113730/731 run scope_examples.py
h mode and J045 113748/749 scope_fit.py h mode after success.
Held scopes compared to the exact frozen J038 J039 selections.
Only D/U. 11 exclusion, scope, weight, diagnostic and portable
model tests passed. Empty views do not contribute weight, and
absent histories would fail fitting.

03:15 UTC. J044/5 complete, all 80 held and 240 nested input
cases, 16 models. a4c84c74 pushed. J046 113759/760, J047
113764/765/768. J047 independent reconstruction succeeded; see
J047_RESULTS.md for selection and limitations. J049 repeat
completed. 113653 correctly canceled for unmet dependency.
No further W, V, H, B or C activity.

03:22 UTC. daf402d6 verified. 218 tests passed for that tree.
Replay 113775/776 all 2,977,329 interactions; 514/812 Seq
and 153/939 Phy revisions. 113778/779 refit from held data
(only Phy fits; 726/939 clean unweighted). Eleven independent
permission, deployment, and paired-series checks passed before
approval. No changes to the exploratory R138 comparator after
W0. Reserve X for J048. J050 separate D/U-only diagnostic.

03:30 UTC. eef2bce0 verified, X Slurm 113781 x8 (two concurrent)
and after-success 113782. No outcomes accessed. J050 diagnostic
113793/794 complete. A high number of erroneous revisions remained
stable under deletion. Separate pure disjoint coarsenings from
those that overlap and require repeated copies across species for
candidate splits. J051.md registered before any X review, for D/U
alone, retaining every J047 development criterion.

03:42 UTC. J051 and J052 under 48fba74a pre-registration. 4,240
directional decisions and three reference arms per mode; independent
reconstruction, interval and threshold checks passed. Phy P_R selected,
no Seq. See J052_RESULTS.md for adverse cases and paired uncertainty.
J055 diagnostic separately defined on D/U before opening any X results.
No modification to J048. J053 replay required before new Phy test.

03:49 UTC. f50cee48 verified on origin. J053 113854 exact Phy replay,
40 inputs; J054 permits P_R for L only. Use the same J048 additional
criteria (tested on zero and both sides of each boundary). Do not
generate another mode or use any independent data for selection.
J055 113859/860 covers only held D/U proposals.

03:52 UTC. J054 6509822f verified remotely and L submitted as
113867/868. No partial views of X or L. J055 complete, summaries
and split events verified. J056 registered on D/U results: ask
whether considering possible co-orthology with an exterior taxon
reduces recall loss without losing supported precision gains.
Do not apply this veto to Phy.

04:01 UTC. 242/242 previous joint tests, J055 committed 0a995d54.
J056 and J057 complete; see J057_RESULTS.md for independent
reconstruction, costs of the veto and adverse changes. Seq nominee
pending J058. J060 technical checks prospective. X and L not reviewed.
No application or manuscript change.

04:06 UTC. J057 push 1cddb986 verified. J058 113939 exact.
J059 F only approved using the sole selected Seq rule. J060
bounded processing and independent product verification in place;
14 focused checks including both modes and empty scope passed.
J048 X individual simulations all finished; no partial read.

04:09 UTC. 375ae8ea verified and J059 F started. Independent
X review complete. J048_X_REVIEW.md documents limits, with both
modes eligible for Y. Technical checks on D/U for J048 approved.
Other series remain entirely separate. No eligible natural run.
