# R988. Can gains at one point in the pipeline meet both goals?

This is a retrospective, label-informed limit on fixed predictions.
The five development endpoints, target scores, comparator, R730
attribution and R679 and R840 limits are already known. No method
or threshold is selected and no new validation observations are used.
An intervention is represented only by the **set of positives it
could add**. It may not remove any previous call, even an error.
No implementation could be expected to discriminate positives this
well. A real intervention could affect positives in several classes
and also lose correct calls, introduce false calls or remove errors.

## R989. Joint feasibility

Question: can completely eliminating misses in a single control
history class, or in a combination of them, satisfy **both** mean F1
and mean rank? A higher score does not guarantee a higher rank.
Use the original R138 panel with the other nine entries held fixed,
including the other OrthoHMM2 mode. Use exact unrounded comparator
F1 and the existing scoring and midrank conventions. Never include
two versions of a mode. Require mean F1 >=0.85 **and** mean rank
<=3. Record separately whether mean F1 exceeds the OrthoFinder-Phy
mean and rank meets the same three-place requirement. Report the
stretch pair (>0.87 and <=2) and the number of endpoint F1 objectives
reached. Do not promote on any of these comparisons.

Use R729 positive histories of the **control**, not stages reclassified
after recovery, and R678 unit capacities on **recovery Phy**. Define
a missed positive as a recovery false negative, and consider (i) the
ones called by OrthoFinder-Phy and (ii) all of them. Exclude ineligible
pairs. Use the seven remaining R730 scopes, including control calls
lost after recovery, as seven indicators. Enumerate all 128 subsets
for each case. In a selected class add every such positive, otherwise
none. Impose one subset across all five endpoints. Keep membership
scoring on OrthoBench and Three Kingdoms and native QfO scoring as
in R730. Never equate changes in raw counts with changes in F1.
Reference overlaps between endpoints and group consistency do not
constrain this optimistic calculation.

List all subsets, minimum cardinalities meeting each joint goal,
and classes necessary even when every other class is included.
Count classes, not work or interventions. Also score the R679
retain-errors layers for Phy and the R840 direct-hit limits for
each mode against the same joint requirements. These use different
scopes. Do not union them or add their individual gain estimates.

## R990. Independent certificate

Recount the opportunities from R739 by scope and unit, using the
original weights and smoothing. Confirm the R729 within-unit counts,
the R730 recall masses, R679 reference totals, R493 ranks and means,
and R648 goals. Check all 256 subsets and all endpoint and joint
comparisons. Verify necessary classes both by intersection and by
withholding each one from the full set. No interpolation on a
discrete ranking. A zero-denominator result must be reported as
infeasible, not a list of required stages. Check the R679 and
R840 summaries against their recorded scores, not a second claim
of a reconstruction from raw sequences.

One CPU, compact tables only, <2 GiB RAM and <8 MiB outputs on
the research volume. Report CPU, wall and peak RSS separately
from inference. Use exact score arithmetic where possible and
cross-check numeric results to 1e-12 or better. Protect the
historical confirmation set and the remaining unexamined seeds.
