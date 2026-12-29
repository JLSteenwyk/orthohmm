# Nested development comparison

Development only. The numerical J039 selection passed on two of
25 Seq and eight of 12 Phy proposals. These are paired simulations,
not estimates for a natural reference. A precision or recall change
is an absolute percentage-point (pp) difference. Mean of eight
history means in each panel, averaging over the four views within
each D history; 20,000 paired history bootstrap draws, no adjustment
for selection or re-fitting. Seq learns co-membership of the same
pre-root lineage; the pair scores below compare the implied
cross-species pairs to speciation truth. Phy uses inferred events,
not all pairs from the same group.

|Mode|Panel|R138 P/R/F1 (%)|J024 P/R/F1 (%)|J039 P/R/F1 (%)|P gain vs J024 [95%] pp|R gain vs J024 [95%] pp|
|---|---|---|---|---|---|---|
|Seq|D|78.69/94.03/85.35|83.87/97.21/89.92|86.44/98.05/91.78|2.57 [1.50,3.60]|0.84 [0.17,1.62]|
|Seq|U|71.41/97.57/82.21|80.61/98.18/88.41|83.44/98.27/90.14|2.83 [1.81,3.97]|0.09 [-0.13,0.29]|
|Phy|D|95.41/94.23/94.66|97.09/96.84/96.91|97.61/98.61/98.07|0.51 [-0.33,1.11]|1.77 [0.64,3.06]|
|Phy|U|97.91/94.42/96.10|98.30/96.02/97.14|98.58/97.92/98.24|0.28 [-0.08,0.65]|1.90 [1.20,2.63]|

F1 improved over J024 in all 16 histories in each mode. The
two-stage method lowered Brier error on D and U in each of the
16 held histories per mode. No evidence that the gains over J024
in Phy precision or U Seq recall are stable from these intervals
alone. Neither nomination uses relocation. Adding relocation alone
to J024 changed mean F1 by +0.018 pp on D and -0.054 pp on U;
the latter lost both P and R. Do not substitute the method with the
largest F1. See J039_comparisons.tsv for the complete grid and
four-axis frontier (P and R in D and U), J039_calibration.tsv for
the scores before assignment and J039_choice.json for selection.

## Review before any transfer

The following edit counts are vs R138, not vs J024. Counts in
the four D views overlap. Cross-check J039_R138_histories.tsv
and the by-family context TSV, without summing across the two
classifications (event and decoy) of each set of edits.

- **Seq.** P rose in all 16 histories, R in 11. On D at rate .45 R
  fell 0.146 pp, three of four histories, with each omission giving a
  negative mean. All 912 removed true predictions were in ancient
  or mixed families; 517 still had favorable individual evidence for
  retaining them. These histories gained 255 TP and removed 53,494
  FP; retaining every cross-species link is not a solution. U at
  rate .55 instead gained 0.263 pp R (every omission positive);
  U2 lost 0.437 pp. No general guarantee. Gene recall on U was
  slightly below J024 (-0.046 pp), above R138 (+0.191 pp).
- **Phy.** R rose in every history and P in 14. D5 (-1.51 pp P,
  +12.58 pp R) added 3,408 FP across old family sources, with
  1,512 of those opposed by the individual scores. In U5 (-0.70 pp
  P, +6.08 pp R), 432 of 808 FP additions were post-root paralogs;
  325 of 808 had multiple species overlapping at the original event.
  P still increased vs R138 at both rates in both panels under all
  single omissions. Against J024, high-rate U P fell 0.021 pp.
- **Repeated Phy risk.** In the subset without an ancestral
  duplication, P fell in 7/8 D and 6/8 U histories: -0.020 pp
  [-0.036,-0.007] D and -0.104 pp [-0.265,-0.010] U vs R138.
  All 127 and 215 FP additions there involved post-root paralogs;
  removals numbered only 26 and zero FP. That subset gained 2.50
  pp and 0.80 pp R. Do not imply precision preservation across
  strata or universal superiority. The absolute changes and
  repeated directions both matter.

## Decision

Proceed to one independent **stress test only**. Both nominations
meet the prospectively set dual-comparator rules; all rate-specific
P and R checks are inside their limits. The repeated recent-paralog
error cost and the slow Seq pattern require separate examination on
W before any further advancement. Specifically do not accept a
recurrence of a systematic decrease (negative W stratum mean that
persists after every single-history omission) in non-ancestral
Phy P or low-rate Seq R vs R138. Keep all J025 and J018 limits.
This is an additional safeguard, not a waiver. W cannot be used
for training, switching candidates, or choosing thresholds. No
change to the independent T/V/H study, empirical gates or application.

Reproduce following J036.md and J038.md. Nested fits use
nested_fit.py J036-{mode}-{i} {i} {mode}, i=0..5; the next
learner uses relationship_fit.py J037-{mode}-{h} {h} {mode},
h=0..3. Then relationship_project.py J038-{mode} {mode},
relationship_review.py J039-{mode} {mode}, relationship_choice.py
J039-selection and relation_replay.py J039-replay-{mode} {mode}.
All 80 observed cases and all 2,977,329 per-interaction predictions
replayed exactly from numeric model tables including the final
edit lists, memberships and inferred events. J039_context.tsv
includes only categories with edits. Read the two selected
comparisons from J039_R138 and J039_J024 TSVs. Original records
of all proposals stay in the private study area.
