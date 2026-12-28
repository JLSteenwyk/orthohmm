# Negative results and failed attempts

Keep the evidence for each rejection here, distinguishing scientific failures from incomplete runs. Prior work is summarized in RESEARCH_LOG.md.

R009: reject 27 of 28 Phy island variants at point precision gates;
see R009_screen for minima and R009_scores for every input and change.
Mutual alone: +13 VGNC FP and +436 TreeFam-A FP. A 5% margin plus
within-species check avoids the former but retains 213 of the latter
in count (not necessarily nested). Agreement across third taxa alone
does not prevent erroneous bridges through transitive closure. A clique
and large score separation together do better, but leave most missing
relationships unrecovered. Even the passing Phy rule leaves historical
SwissTrees precision unresolved and fails the substantial recall gate.

R013: adding complementary, single-copy families fails to move Phy.
20/22 configurations fail point gates, two are neutral. With no
separation or margin checks, 101/0 extra TP/FP on Three but 23/54
on OB and 2585/465 on TreeFam-A. Skipping shattered singletons and
requiring 15% score margin and no stronger internal rival gives 16/0
Three, 6/4 OB and 58/2 TreeFam-A. Too restrictive to resolve the gaps.
R014: dropping pairs if a stronger HMM match exists costs real positives;
one_25 removes 3 SwissTrees FP but also 107 TP. both_rbh_10 removes 1
VGNC FP along with 2 true pairs, but harms both tree references. No
standalone adoption. Competitors are not necessarily paralogs.

R015: not one of 23 policies preserves precision/F1. High-confidence
calls alone recover less and still add 21 VGNC and 136 TreeFam-A FP.
R016: 0/30 pass. Repartition costs ~34 pp recall OB. Cutting pre-existing
calls aggressively is hazardous. R019 2/80 pass, best +0.000108 mean F1.
R017: extra top 1 or 4 in the full graph raises OB Seq recall from
63.45% to 67.98% or 70.36% but precision falls from 78.95% to 75.14%
or 68.07%. Unacceptable, irrespective of Three (+942 TP, -143 TP,
0 FP with four). Also expensive. R0180 0/24 Phy and only 1/24 Seq
pass. R0200 margin_matched adds 102/0 OB but TreeFam-A 336/16
does not preserve precision. R0210 very limited gains. R022 has 7/72
passes but loss of recall warrants additional investigation.
R023: relaxing weak single-species duplication events adds 222/47 VGNC,
13/3 SwissTrees and 841/117 TreeFam-A. Requiring mutual best hits
keeps 139/0, 2/0, 208/15: TF still fails. Stronger close-copy checks
recovered almost no benchmark pairs. Do not adopt globally.

R029 0/180 pass. A third-species discordance alone over-prunes. Even
three much closer distinct reciprocal winners and no corroborating
winners at >30% margin cost one VGNC, nine SwissTrees and 41 TF true
pairs, only removing one TF error. R031 0/72: best worst P decrement
0.0000914. R032 CPM 0.05 reduces Seq F1 on OB 70.36 to 61.93%, raises
Three F1 to 85.78%; 0.2 reduces both to 65.97/75.16%. Not appropriate.
R033 OB midpoint P 90.28% but R 61.89%, F1 73.44%, min variance
F1 71.15%, species midpoint 72.08%. All reduce Three F1. Reject
wholesale replacement. R038/39 0/48 each gate. Unconstrained guide
recovery 2805/81 VGNC, 3100/297 TF (direct) and 2687/54 VGNC,
3531/300 TF (profile similarity). Requiring RBH with diffusion yields
2596/1 VGNC but 1562/105 TF. Combining the diffusion guide with
R010 tree calls still gives 5 extra VGNC and 95 TF errors.
R027/28 (2..500) fast MAFFT + FastTree loses less precision than
FAMSA for TF, still adds 55 VGNC FP for 1893 TP and 335 TF FP for
3392 TP. R036/37 (501..1000) FAMSA 469/4 VGNC, 1434/89 TF TP/FP.
R047/50 fast MAFFT 471/4, 1508/124. R051 either_all: 2393/59 and
5699/648. Even HMM-guide agreement on both raw and diffusion scores
plus reciprocity (guides_rbh) gives 2577/1 and 1440/82; too many
TF errors. The passing high_supported adds only 1567/1 and 1003/42
despite new trees. R033c guard verification complete: full midpoint
mean F1 0.78660, gene minimum variance 0.78046, species midpoint
0.78645 vs 0.79248. R041 no reason to bypass intact candidates.

R043 five queries/categories: either_matched adds 208 Swiss TP but
OB precision falls .001296. R056 midpoint:corroborated_split_f50
increases OB P 2.19 points but removes 911 TP/843 FP, F1 -0.439
points. R057 maximum passing mean gain 0.034 points; unrestricted
+1346/2139 OB TP/FP. R058 0 of 144 pass despite 2375/0 VGNC and
1099/65 TF for 50_15_specific. R059 negligible (0.005 points).
R065/R066: explicit rival veto does not justify added complexity.
R076 all multi-member k5 is costlier and fails Phy gates; R077 dual
increases Phy mean by just .055 points vs R069 (extra search cost).
R008/R0181 full-target extra k4 is far too costly. R062/R064/R067
and R086: extending every missed representative costs 6,091 more
CPU s for QfO and fails strict Phy gates. R080 sister-clade 0.5_unique
.82549 Phy versus .82559 R069; R081 0/24 pass. Broadest R081
0.0_broad_1.0 adds 2825/9 VGNC and 2801/305 TF (before losses).
R090 0.25_8_2_0.5 mean .75703 but loses 1,948 OB true pairs, reducing
OB F1 by .00698. Reject. R089 insufficient additional benefit for
another pass with the original profiles, +.00039 mean F1 Phy.
R093 rebuilding unweighted profiles: small incremental change for an
additional inference pass. R095 broad k4 rank 1 (global search R011)
costs too much and loses .001296 Phy precision on an endpoint. Ranking
by ungapped extension increases development F1, but R101 divergent
turnover Phy loses .003455 P on average; seed 20261101 +656 TP/+74 FP,
P -0.02421. Five of eight completed divergent-turnover cases lose some
precision. R082b R069 had only two (other conditions) with negative
condition means. Do not promote the extra pass solely on real-panel F1.

R092b/R094 weighted profiles: best passing .825821 Phy, only a small
gain over .825588, despite 11467 additional CPU s on QfO. R103-104:
asymmetric_confident guards reduce but do not eliminate simulation loss
(mean Phy dP -.000197, worst condition -.00092, vs +.000073 in R069);
22/29 Phy variants pass real-panel gates including unconstrained peer
fallback, not enough justification for additional ungapped processing.
R107b marker placement not promoted on one connected case. R108 meets
simulation F1 point gate but new Phy calls contributed 37 FP including
31 in one family. Investigate repeated copy evidence before freezing.

R110 recurrent reciprocal cores in Phy at .15/10/.5 remove 10/0 VGNC,
15/0 SwissTrees and 33/4 TF true/false predictions. None of 96 improve
Phy mean F1. R112b-113 a full veto on joining two multi-copy sources
reduces real-panel Phy additions 240 to 112 TP in OB, 761 to 384 TP
in Three. R117/118 more selective: retain as a potential safeguard,
not a claim of superiority. R116 any tree reassembly +4494/587 TF
and +467/59 VGNC in addition to R083, no quartet variant passes all
QfO endpoints. R120 weak_noconflict_0.0 appeared to pass but R123
on the chosen roots instead adds 339/24 TF, reducing precision. R123
one_margin passes QfO but R124 adds just 29/5 TP/FP in the 67 completed
old cases and 10/5 in the 31 completed validation cases. Do not infer
that a local quartet match alone overrules an inferred duplication.

R128 non-JIT copy overflow: invalid; superseded by R128b. Do not use
compact tables without a bound (8/12-taxon warm runs slower than sparse).
R131/132 per-link policy 2_multitaxon removes net increase in R108 errors
but costs 194 correct Three predictions for no BUSCO precision benefit.
R133/134 2-source parent guard with species breadth fallback sacrifices
some panel F1 vs R090-backbone but improves protection against the exposed
duplication failure. This is a prospective test candidate, not a default.

R169 outgroup copy transfer via stars fails P or has negligible effect.
R170 unadjusted overlap + margin loses TreeFam-A precision relative to
R135. Even the relative-distance variant needs more simulation evidence.

R177b: large, protected split sources are not interchangeable with
ordinary roots. Neither MAFFT nor FAMSA, their agreement, gene-specific
relative divergence, nearest-copy checks or combined tests preserve
VGNC and TreeFam-A precision; reject before more expensive transfer.

R170 add-on fails prespecified R174 stress gate: lower mean P
under both turnover conditions. Keep R138 frozen without this add-on.

R181: connected marker evidence too fragile (0/11 robust to removal
of two independent sources). R182 calibrated shuffles: no gain in
eligible cases vs strict but +17 false marker links. No default change.

R183c: sparse marker substitution cannot be released on 2/11 eligible
cases and only 1/2 trees at >=80% unrooted split agreement. Higher pair
F1 vs Seq in both does not supply independent topology support.

R185-192: do not adopt the additional search in Phy. Ample significant
new evidence, but unrestricted additions lower development simulation
precision; copy and clade restrictions that avoid this miss +.002
improvement. R192 complete verification did not beat R186 for Seq.
R194, R195b: branch agreement on aligned trees, even controlling for
external competing HMM evidence, does not resolve co-orthology. All
improvements >=.002 attributable to QfO pair calls lose precision.
R195 superseded by corrected full partition lookup R195b.

R186 winner_0.75_any Seq clears five points and R198 new paired
challenge, but fails the prospectively specified YGOB transfer guard
(R199b dP -.000501; 972/691 additions). No port or retuning.

R202 complete copy placement: 70 QfO parents split, no observed TP
loss but mean gain .000845 < .002; unknown effects on unlabelled
relationships. No promotion.

R203 residual consensus trades known true calls for more effective
precision gains. None eligible without true call losses.

R205b: adding only uniquely placed, quartet- and distance-supported
cases can improve means by .001056, below the .002 threshold. Rate
and placement alone add 204 TreeFam-A and 3 VGNC false pairs.

R208 internal learning: scores discriminate native calls in held-out
ordinary families but do not warrant transfer to large shattered
components; the best mean F1 change at unchanged P is only .000504.

R209 family opposition: none of 88 inference policies clear all gates
alone. Test contribution of the most conservative positive policy to
the pre-registered combined treatment.

R211 M1L1T1: +.002698 development mean F1, but R217 YGOB supporting
transfer dP -.000278 and dF1 -.000112; 171 added errors vs 25 new TP.
Insufficient evidence to introduce new dependencies or change R138.
R216: ordinary stress T +28 TP/9 FP; mean precision lost. Membership
and native pair endpoints disagree. 3/20 coverage failures disclosed.

R219/R220: Markov flow on residual copies plus new reconciled trees
cannot reach the threshold at retained precision; union yields 53 new
VGNC and 514 new TF errors. Only one new scored true TF pair under
the best non-regressing policy.

R223/R224: 9/92 point passes, best +.001476 mean vs R135,
below R169. A permissive policy loses 1.03 percentage points
TreeFam-A precision. Not a production option. R225 diagnostics only.

R236. Selective pair and partner witness filters do not improve
mean enough at maintained precision. +.001659 best point pass;
consider only in combination with complementary interventions.

R239-241: splitting all disconnected components breaks co-membership
despite preserving native pairs. Selective relocation can help, but
the largest mean gain preserving criteria is .000122, below .002.

R246 expected a reference LCA root even for safeguarded midpoint trees.
Reconstruct reference from raw trees in R246b. R247 stability across
rooting cost sets: best .001300 with P and F preserved, below .002.

R231: single disjoint-family reciprocal profile/consensus pass does not
attain the effect size criterion. Do not raise profile alignment scores
as an improvement over the matched consensus control.

R250 107587: dev turnover 20261105 does not satisfy the within-group
pair invariant in profile_capacity.attributes. Do not exclude this
case or erase its native pair calls. R250b applies the R253 barrier.

R250b P as an explicit cross-product alone: all 1,385 co-memberships
correct, but 28 false pair calls. Native precision falls on development
and exposed validation. Keep the locked WP stress test, not a default.

R257: WR 192/2, WH 203/2, WP 1357/28 extra true/false native
calls. All drop measured precision on at least one condition. No further
development of these explicit rules; retain WP as the locked challenge.

R255: W, P and WP reduce yeast pillar precision relative to R138. In
particular the paired 95% interval is strictly negative for every
policy. Changing only native calls (W0 or WT) cannot rescue the same
membership partition. No release or optimization against those pillars.
R249 and R272 site and cross-source stability preserve precision but
clear no .002 R169 gain. R253: no marker panel in any case and
therefore no R258 inference; R267 is NOT a reclassification.

R270: within-species-split paths yield no .002 mean gain without
precision loss. R275: strict_6 signed split on top of R186 fails
positive yeast recall gate despite improved precision and F1.
R277: cap and coverage selection are not the limitation in the
ten divergent cases. No eligible R278 test; do not impute scores.

R243: no eligible result even after protecting every native pair.
Disjoint_seq_intact_all +.004142 mean with three P losses. Overlap
models can also lose F1. R245 has no new eligible profile-tree arm.

R245 repeats WP only. R261: negligible improvement. R282: no
non-regressing policies, skip R283-4. R265/274 do not undo the
R275 transfer rejection. R276+I rejected by R271; N inconclusive.
R280: highest mean gain .000223 and loses OB precision. The three
non-regressing policies produce zero improvement.
R281a skips the stricter G treatment because even the optimistic
per-relationship member and pair bounds fall below +.002.
R297: restoring intact large parents above 1,000 is ineligible on
its best imaginable additional calls. No dual-leader-only tail option
can pass R169 either, but keep as controls within R299.
R293: even without the W context, C+N loses YGOB pillar precision.
R294 conditional support does not reverse this. R295 not triggered.
R300: 5/110 point, 0 advance, even with the preferred inparalog rule.
R305/306: suppressing joins opposed by split neighborhoods removes
up to 25 FP with no TP loss in exposed simulations, but no positive
point-passing result on the real benchmarks. No release.
R299: 61/110 point, none can improve without precision failures;
best all-source G2 context +.002818 mean with 195 FP added.
R308: species-compatible partner exchange even at credit-maximizing
per-family assignments has insufficient opportunity (<+.00038 mean).
R286: nested branch placements supported by re-estimating actual
trees still lose precision and mean F1 in all twelve policies.
R312 Phy: no terminal rescue meeting +.02 affected recall and
nonnegative precision in all four conditions. Do not transfer.
R319: 1/44 protects the three QfO P/R/F1 triples, contribution
+.0000041. Other outgroup track strategies lose precision or recall.
R324: 11/192 QfO point, zero substantive. No external root
change protected P/R/F1. Keep only A for a conditional interaction.
R323: simplified Numba loop exact but higher median cold gather than
memoryview and no consistent warm advantage.
R325 ANH +.001979642 <.002, unguarded ANT invalid. No promotion.
R316b: 20/20 complete. R314 bridge_complete achieves mean dF1
+.02628, but ordinary turnover dR -.000202; the split cancels
the bridge's gains here, despite higher precision. Do not proceed
to R317 or select using the additional transfer data.
R329: 0/96 protected, many-to-many matching does not support the
assumption of equal accuracy for co-orthologs with common partners.
R332 0/72 point-qualified over 14 exposed strata, no R333. Specific
links leave dP failures in divergent histories despite HMM evidence.
R337: none of the 54 rival controls with only the union of R186
cross pairs qualify. No external rivals observed without a search.
R313: reject 41/50 real variants including the unconstrained F1
winner. No tests of new thresholds on the confirmation datasets.
R341b: no transfers of R313 all_general_base_best in 40 uncensored
turnover challenges. Reject as a general improvement. Do not interpret
no activation as evidence for robustness to terminal truncation.
R291b cannot demonstrate general guide recovery. Keep the 18 divergent
abstentions in denominators; rescued ordinary cases gained F1 over Seq
but individually lost recall in every case. Experimental marker only.
R342: the cap did not cause the residual failures. Even the uncapped
pool has at most one independent family across a critical taxon split
in 23/23. No R343.
R345/6: composite masked-profile trees did not qualify for inference.
The same critical cuts remain; do not pool link purity with actual
orthology calls or claim improvement on otherwise withheld trees.
R338 positive development results and transfer at 12 taxa were
insufficient. R355: both 20-taxon strata lose precision; just two
full pairs. R356 skipped; R362-365 condition not met. Incorrect
calls are within-origin paralogs. No retuning on the fresh cohorts.
R351 broad context restoration fails three precision endpoints;
retain only loose:recruit:all for activation analysis.
R376: a better alternate match in a third species need not be an
exclusive ortholog. At 1e-4 full ranking catches 154/250 errors but
flags 9,547 true additions. No adoption as a standalone veto.
R360/361 dense HMM guide: good unrooted topology is not sufficient
for retained recall. All 35 strict refusals produced calls but at
ordinary turnover dR vs Seq -0.02261 (32), -0.01796 (64); no release.
R378 dense conflict ranking is for diagnosis only. None of the
288 policies protected precision in every individual history.
R385: R379 strong in 92 completed simulation cases, fails
transfer. 915/168 yeast pillar co-memberships, PPV .844875;
dP -.000185485 relative to R138, paired interval negative.
R392 partial processing failure, not evidence about confidence:
unresolved branches cannot be silently bifurcated. Retain runs.
R367: LG+G4 replication rejects R351 on 20-taxon mean dP
-.00003382 (accelerated), -.00001432 (moderate). Both paired
intervals cross zero; strict point protections still fail. Skip R368.
R396: R393 simulation-calibrated retention transfers to 175/0
VGNC but 306/19 TF-A. None of the 12 variants protect all five
panels. R397 ineligible. No new cutoff selection on this result.
R398/9 script launch pre-scoring import errors; R398b/399b verified.
R402: single-copy species-clade matching fails. The highest
protected gain (+.0008333) is below .002 mean vs R135. Unrestricted
peak affinity adds VGNC +2 and TF-A +36 FP; rank alone misleading.
R405: explicit duplicate recruitment increases scope but loses
VGNC and TreeFam-A precision in every case. Reject all 144.
R407 alone: 6/120 protected, gain <=.000906. Broadest recall gains
lose OB, VGNC and TreeFam-A precision. Test complementarity only.
R179 offline generic block collector failed (duplicate dataset);
rerun verified with block-aware summary. No timed run was discarded.
R408 (0:unanimous:all) +.003377 mean but R411 native P falls on
7/8 rates and taxon counts, 5/8 intervals entirely below zero. Do
not confuse 17,034/0 added ancestral relationships with native
ortholog calls (12,268/798). R413 C and D both mix duplicated tracks.
No tuning or re-selection on those transfers.
R419 all 16 deletion-only Seq variants lose net recall vs R135
even though every one improves conditional mean F1. Do not
substitute explicit scores for the scored Seq group closure.
R416 control, gap trimming, intersection and union of FastTree
reconciliations: 0/10 preserve P on QfO. 480 common TreeFam-A FP
despite 3645 common TP. R421-423 dual_0.75_any + guard:0.00 both
products passed exposed simulations; failed separate YGOB membership
precision -.000136886, CI negative. Do not select alternatives on
this transfer. No further challenge for this configuration.
R426 standalone. None of 80 preserve precision and improve mean by
.002; top passing dMean .00156217, mixed rate utility by endpoint.
R428 band. Despite passing the development guards, R429b native P
fell by .000202 and .000198 on 16 taxa (both paired CIs negative).
Do not select a substitute using this panel. R429c traces every new
FP to different duplicate tracks including 179 after weak resolution.
R432 no qualifying independent change (42 of 408 point-compatible,
none reach +.002). Union hurts all three QfO P. At most .004996 mean
F1 available via additive weak-edge rescue even with perfect vetoes.
R433 AB. R436-7 20-taxon moderate LG dP -.000018296 despite
positive F1 and dR; 15/15 false pairs on that taxon count are B.
Paired interval overlaps zero; R169+ still rejects. No trial on
unexposed seeds. All 48 transfer examples exposed to development.
R442 AB. R449/R450 independent standard re-score shows 63/8
novel TP/FP. dP -.00006586, -.00006684, -.00020666 for dev
baseline, turnover and missing20. Reject despite mean F1
+.004073 over R135 on real data. Do not trigger R451.
R455: 10/72 point-compatible, best dMean +.00176603, none
substantial. Use only the strict reciprocal best for interaction.
R390: 0/10. IQ-TREE --fast LG+G4 adds more TreeFam-A true
positives than FastTree in selected parents but 203 more FP.
Neither solver, intersection nor supported subset passes.
R457: R461 negative YGOB transfer at fixed A+L despite
R459/463. Lower precision and F1. R467 70 direct, 88 induced
pillar FP. No yeast tuning. No port or default.
R468: higher sensitivity with wider bands but 1,230 vs 882 shuffled
detections; 64 vs 192 R473 41,199 QfO discordant, no labelled change.
R470/471: no Phy passes both sets of gates; best admitted Seq fails
R472 with dP -.00011448 in 40-taxon turnover. Do not switch to
another threshold or test on YGOB. Two joins cause all 878 FP.
R476 AN+guard: 5 plus the ANB unguarded exceed +.002; none
transfer to R477b. 14 errors in A, 8 in B. Standalone R477
import failure before outcomes; fixed the marker module order.
R479/480: maximum +.001932; no activation on any exposed development
case. Standalone native fails TF-A precision. No qualification.
R481: no justification for a three-tree ensemble, even diagnostically.
The same 56 added VGNC false positives survive pair and event replication.
Highest protected conditional gain .001110 requires expensive IQ-TREE.
R466: both sizes fail for A+L, 100 of 104 new native errors across
ancestral copies. Even R138 itself loses precision in accelerated
duplicated histories despite better recall and F1; no default.

R488-490b reject. Within-source crossed-species HMM quartets
are too often uninformative (9/619 potential dual bridges on
the simulations). Six effect-eligible vetoes do not alter the
parent in validation. The two stronger any-opposition vetoes
each remove six errors but also lose 30 or 52 TP in development.
Zero eligible rules across the 58 paired settings.

R494-496: held-out per-species HMM rate contrasts raise the
fraction of testable source pairs but cannot preserve P on at
least one simulation condition in each of the 11 real-effect
passers. No transfer or selection on fresh panels. Do not use
a negative rate test alone to overrule candidate trees.
R499 uniform wider band fails Phy precision under altered order
despite large recall improvement (7/8 lower precision). R504
and R505: real direct signal on few residual relationships and
37.8% higher CPU in the sampled primary searches; no release.
R501-3 selective/proportional retries. No score losses in previous
hits, but seven precision losses in eight Phy histories per rule;
all new false positives join same-locus paralogs. Blind sampled
search CPU >1.16x. Do not validate further or alter default.

R532..535b. Exact anchored gap tracts discriminate some copy pairs,
but the two strongest positive-support components together can add
at most .00143176 in five-way F1 even discarding all novel QfO FP.
An opportunity bound, not an achieved result. No validation use.
R535 failed before scoring (NA padding), reproduced as R535b.

R548..549. Inconsistent P4 repair is inapplicable: 9,205,440 native
calls already have no induced 4-paths. R550..551: disagreement at
a rooted triple is insufficient to adjudicate which gene edge to
change. Indiscriminate addition loses precision on every QfO
endpoint, deletion sacrifices 137 and 883 TP on VGNC and TreeFam-A.
Keep disjoint/supported resolution a separate hypothesis.

R552, 36 policy projections. Gains conditional on retained P/F1
at most .0003191 in five-way mean. The only gain above .002 comes
from greedy joins without HMM or guide constraints, -0.00050571
TreeFam-A precision. No promotion, no independent data used.

R528..529, 13,768 joint pairs of current sources. Marginal utility
under precision constraints +.000855 five-way F1 for 38k additional
CPU s in the QfO complement alone. No gain on Swiss or TreeFam-A
for the strongest point-protected policy. Not sufficient to advance.

R574. No Phy partition under taxon-influence intersections protects
all five benchmarks. Full-only F1 .83986 improves by .01576 but
loses 1.116 precision points on TreeFam-A, .756 on OrthoBench
and .065 on VGNC. Even protecting all drop and primary partitions
is insufficient. Do not turn aggregate gains into a default.

R546 and R554. Whole sources and connected atoms from HMM
recalibrated MCL contexts each admit some precision-safe rules but
best dMean .00064 / .000157 respectively. No R169 advance. R578
no point protection on Phy. R573/577 Seq both survive R575/579;
reject on R581, 40-taxon ordinary turnover mean precision declines
for both including the cheap one (+909 TP, +878 FP, dP -.0001643).
R582 suggests substantial extra ranking cost for rank-one (+31-56%
CPU) even if single-top evidence had passed. No re-selection on
these failures, no use of final evaluation panels.

R559, R566, R569. Giant-context trees and two all-root event
screens do not reach dMean .002 at protected points; weights
alone worsen precision. R586 no Phy pass. R585 nominated
drop.local.path.either.any Seq through R587, R588 rejected:
no incremental protection at 40 taxa ordinary turnover. No R589.

R593: structurally valid cotree insertion, 16/80 retain P,F1
but best dMean +.000089535, <.002. Structural consistency and
partial profiles do not suffice. R594..596 diagnostics only.

R599a/b pre-clustering relay cannot pass OB P, both complete
replays retained when available. R602 post-clustering Phy 0/48.
R601 Seq led by mutual.boost.only.reciprocal.new through two
stress panels R607 and R608, but fails YGOB R610 dP -.00067082
(P CI below zero), dF1 -.00010648. R611 and R612 diagnostics
only. R609 global species traversal 0/72 despite higher coverage.

R599a/b confirmed all three datasets, see R599{a,b}_screen and
diagnostic. Pre-edge relay (full or mutual) increases Three recall
but costs .13305/.06907 OB precision. Do not insert broadly before
graph inference. The separate post-clustering trial also failed transfer.

R616..624: synchronized partial species matches. R617 unguarded
projection, 12/12 fail OB P vs R135. R620 0/48 Phy. R619 winner
clear0.pair.slot, mean +.00315 passes R621 105 cases, fails R622
40-taxon turnover P -0.0000111. R623: the sole merger introducing
416 FP in this condition reproduced the same error as R608. R624
not triggered. Neither use agreement as proof nor tune on the failure.

R625..629. Completing every positive link under a binary guide on
the current partitions is equivalent here to R550. All three QfO
precision values decrease. The single-contact extensions across
internally compatible components (R629) all decrease TreeFam-A
precision despite additive recall and exact simultaneous closure.
Highest mean +.002227 loses OB and TF P.

R631 reverse tree-nominated proposals, HMM rivals. Six settings
avoid five-way point losses but the best improves mean by .00037348
vs R135. Zero eligible under R169; no additional transfer or tuning.

R637 unrestricted paths with component vetoes: 195 rules,
8 protect point outcomes but best only +.000465 in mean. Even
oracle fractional whole-component selection under P guards cannot
reach .85 among the tested alternatives (R639). No relaxation
of gates; this does not preclude other graphs or partial joins.

### R640..644c

Strict support for cross-component closure removes true links as
well as errors. R642: 150 policies, 12 preserve point gates,
0 meet R169, best eligible mean gain .000429 before the effect
floor. Nearly meeting the headline (.846904 mean, TF .753241)
costs TF precision .042393 and lowers P on two other endpoints.
No guard relaxation. R644 and R644b were failed diagnostic audits
(eligibility and an empty stratum); only R644c used.

### R674b/R675b/R676 (R677; post-selection diagnostic only)

Broadening primary search on 35 exposed histories improves Phy
recall (+0.0277 one, +0.0322 exhaustive, 31 joint successes) but
does not establish precision preservation or production throughput.
Seq loses 0.0152/0.0158 precision; one loses Phy precision in
2/31 and F1 in 4/31 paired cases. Both recover two guide failures.
High divergent search CPU and 9-16x median nominations, not a
speed claim or a production change. R677_performance and
R677_paired separate attempt, success and resource denominators.
R674/R675 draft failures predated inference; R681 failed inventory
is replaced by R681b.

R666 (109704) stopped at validation before QfO submission. Input
family membership and final root membership are not interchangeable
in the absence of the satellite pass. R666b preserves the original
pairs, checks both boundaries separately and uses unchanged scoring.
Do not remove cross-root predictions from the native ablation.

R756a (110531) failed at the YGOB interface: the evaluator requires
text group names even for an internally indexed partition. This
was unrelated to inference or membership. Do not score this attempt.

R758a 110538 did not pass the label argument to run(); failed
before data or outputs. Only the invocation was corrected.

R768 110592 and R769 110593: Numba import initialized the cache
inside the expected-fresh destination; stopped at mkdir, no
analysis. Moved the caches to separate fresh sibling paths.
R768b 110594: staged primary checkpoint but the CLI requires an
existing out directory; the usage assertion rejected zero calls.
R768c wrapper creates that empty directory; unchanged CLI and
guard. No failed attempt supplies a score or a timing.

R768c job 110596: three diagnostic spawn workers imported the
old checkout before release01 due to historical reader path prepends.
BrokenProcessPool; workers exited and parent stuck in shutdown/join.
Sent SIGINT only to this failed diagnostic batch. Signal 2 overrides
the printed GNU status 0; use R768c_failure.tsv, not a jobs table.
No prediction. R768d 110607 restores release01 first after research
imports and verifies the exact paths in a spawn child before use.
This issue was confined to the research launcher.

R788 job 110680 failed before input read: run(sys.argv[1:]) supplied list, not string. R788b corrected CLI parsing and added test.

R743a 110455 installed stock graph QfO returned no paired result.
Phy worker signal 11 after the secondary search, traceback in GC
while reading candidate labels. All preserved products through
expansion matched R139; see R808. Neither correct final native
pairs nor a diagnosis follow from the observed stack. Retry the
same protocol in an empty folder, without accepting any partial
readback or weakening the ranking checks.

R743b. The standard four-core retry 110740 finished the Seq worker
but its parent refused differing counters: one fewer recovery hit
and one fewer family link. No Phy execution. No relaxation. Folder
results/failed_110740_R743-qfo retained for R835. R833a Three
110812 in failed_110812_R833-three failed writing zero FP rows;
no result used. Re-run only the export/analysis from R832.

R834 first accounting check rejected, not used. The R833 support
column includes unfiltered within-species HMM evidence. The
R649 search stage conditions on eligibility. For VGNC and TreeFam-A
this explains the differences of 2 and 202 directly supported
labels. R834b keeps the same full score denominators while separating
all within-species exclusions before reconciling.

### R836 and R861

R836 (110817) is not a successful replication. Both partial traces
remain inspectable. One contradictory significant Phy score sufficed
to reject the branch. No averaging, silent preference, or selective
merge. R889 and R890 (111038, 111044) failed on import before
data collection: the control checkout predates recovery. R889b
binds the recovery module first and R890b reads the pinned source
digest without importing that module. The data are unchanged.
R861e and R861i are failed stability probes, not blank entries.
No pass-probability or root-cause claim follows. Gene/record
relabeling invariance is not supported (R784), and exact fixed
simulation reproductions do not imply invariance to renaming.

### R796..805: removing either or both copy splits, without recovery

Disabling the medium split lost three net true VGNC pairs (5 gained,
8 lost) at 13 FP. Despite the tiny precision loss and SwissTrees and
TreeFam-A gains, this is not a strict point improvement. Disabling
the large split, with medium on or off, lowered precision on both
VGNC and TreeFam-A. R805 matched the local precision, recall and F1
in every case with no filtered submissions. The four products are
development controls, not a new selection or timing panel. Retain
for investigation of guide changes, group composition and interaction
with the frozen HMM recovery rule.

### R919a and R922a

111323..5 imported the pre-recovery application instead of R138,
failed before any data could be opened. Preserve original logs and
retry unchanged with frozen01 first. 111337 withdrawn before launch
after the reader's control-package preflight rejected R138. Correct
the environment identity check, not the prediction or scoring rule.

### R921..924: local donor speciation bridges

The prespecified block rule used the same guide and required
reciprocal primary-HMM support across the two participating sides.
Among 46,825 additional Phy pairs, VGNC labelled 89 (+87 TP, +2 FP),
SwissTrees none, and TreeFam-A 100 (+70 TP, +30 FP). Do not count
unassessed pairs as errors or successes. Precision fell by 0.00877
and 0.11609 pp on VGNC and TreeFam-A. With 15 rather than 13 VGNC
errors, even calling all remaining positives cannot restore precision
to 22,117/(22,117+13). At least 642 additional true calls with no
new errors would be needed on TreeFam-A. Mean F1 rose by 0.0612 pp;
omitting only its errors would yield 0.0679 pp, still below the
0.2 pp minimum. Reject the rule. No selection among the controls.
See R922_scores, R923_panel and R924_checks.

### R925..928: use one species tree for two partitions

With the medium split active, reconcile the larger candidates
against the original guide without a second recovery search.
Change only whole components touched by the alternate partition,
keeping every original group together, retaining all original native
pairs and adding only pairs for which neither endpoint had a call in
the other's species. Screening components before tree inference
would reduce the additional trees from 2,930 to 705 in QfO and
their amino acids from 83,914,920 to 11,832,432. The full and
screened decisions agreed. These are work counts, not timings.
Across eight exposed histories, full-input mean Phy F1 increased
4.552 pp (50 species) and 4.217 pp (51). The two sizes are nested.
On QfO, 297 accepted components added 4,190 pairs. None was
scored on VGNC or SwissTrees. TreeFam-A scored just six, all
positives. Five-benchmark F1 rose 0.00246 pp, short of 0.2 pp.
Reject. Do not count the unlabelled pairs as correct. See
R926_audit, R926_scores, R928_work, R928_effects and R928_panel.

### R929..932: require agreement on two guide branches

All six reciprocal HMM matches and two distinct guide attachments
were required to support a join. On OrthoBench all five scored
direct edges were correct, but the 29 additional scored pairs
implied by the selected joins had 60.17% weighted precision.
Overall OrthoBench precision fell by 0.0588 pp (paired 95%
interval -0.274 to +0.057). On VGNC, 79 direct and 30 induced
pairs were correct without scored errors. On TreeFam-A the
three new errors were direct, not induced; precision fell by
0.0033 pp. No new pairs were labelled on SwissTrees. The six
scored Three Kingdoms pairs were correct. Mean F1 rose 0.099 pp.
Reject on precision and effect size. None of the five prespecified
controls passed all point requirements. See R931_checks,
R932_effects, R932_paired and R932_panel.

### R933..936: exchanging two copies

R935 111440..2 and R936. Primary exchange +2 TP, -2 FP on
VGNC, unchanged on four endpoints, +0.00131 pp mean Seq F1.
All five measured changes <0.01 pp (need 0.2). The split and
combined variants also lose 12 OrthoBench positives despite
removing 22 errors. Neither optimistic bound is a method.
Reject. No transfer testing, no selection among controls.

### R937..940: local pair additions from a second set of trees

The vacant rule gained enough mean F1 (+0.275 pp) for further
study but failed the primary precision test in two references.
In VGNC 18 extra errors exceed the margin even if all 1,480
remaining positives were found with no further mistakes. TreeFam-A
would need 703 more true calls without a mistake to offset its
lost precision. SwissTrees F1 change +0.144 pp, paired interval
0 to +0.476 pp. No observed rule passed. Retain donor_effects
and all eight R949 arms for independent readback, not selection.

R911: no subset of the fourteen split-policy support classes can
meet the 0.002 mean gain with all precision and F1 guards. R916:
whole-candidate substitution with vacant endpoints adds six scored
positives out of 25295 on QfO despite gains on broad simulations.

R951/R955: before or after pruning, the primary witnesses added
two TreeFam-A errors and too few true calls. Gains +0.0523 and
+0.0545 pp. The hypothetical component ceiling (+0.268 pp) includes
outcome-guided choices; never promote it.

R967: including ties changed QfO Phy pairs but not measured rates,
and lost three net Seq TreeFam-A positives. Including all members
instead cost precision in both modes. No change to representative
selection or naming conventions. R972 explains the residual naming
effects, not a preferred ordering.

### R984 and R986. Check costs, not rankings by accuracy

The packed triple-key prototype did not meet the 0.10 s and 30%
warm CPU thresholds. It would also require a separate fallback.
The stable pair sort required no second path. The existing sparse
check added 12.7% CPU to the QfO ranking step in R987, but the
absolute cost of checking all repeats there was 1.305 s. See
R947/R958/R985/R987 for the separate comparisons. Do not claim
a whole-command speedup or a fix for a source of inconsistent hits.

### R994..997. Do not substitute the upper set

R995 tiered outperformed R938 on both TP and FP on VGNC and
TreeFam-A, but against the intended R138 comparator added 14 and
34 false positives respectively, losing precision on both. Its
mean gain 0.2994 pp is insufficient without precision protection.
Symmetric mean +0.3815 pp lost still more precision. Even perfect
selection on the remaining upper set cannot reach either overall
target. These are limits for this set of proposals with old calls
fixed. R999 tests which calls would actually be required by the
stronger HMM matches.

### R999..1002. Necessary consequences of reciprocal support

Closing the R995 tiered subgraph from clear seeds did not suffice.
Of 12,107 retained calls, VGNC added 188/1 true/false, SwissTrees
had no labels and TreeFam-A added 43/7. Four of those seven errors
were seed matches and three followed from propagation. Mean F1
+0.100 pp, both VGNC and TreeFam-A precision losses. Even choosing
every true pair from the clear closure with no errors would gain
at most 0.161 pp. The wider R995 upper set has a higher limit;
this last one applies only to supported propagation with the
specified upper graph, guide, seed rule and fixed old pairs.
