# Residual error accounting after J024

Development only. No runner-up, retuning, held transfer or empirical
score. See J035.md for the diagnostic design. Reproduce with
residual_audit.py J035-{mode} {mode} on D and U. Counts are pooled pair
observations; D has four repeated views per history. They are not
independent evidence. The posterior is a fitted score, not a calibrated
probability on a new dataset. "Favors" means strict signed support,
not a hypothetical replacement of a threshold or the assignment rule.

| Mode | Panel | Error | Outside | Correct membership | Correct sign, retained | Correct sign, replaced | Edit cost | Score | Total |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| Seq | D | FP |0|52,930|35,803|901|11,393|17,648|118,675|
| Seq | D | FN |1,337|0|6,828|2,782|3,421|3,649|18,017|
| Seq | U | FP |0|38,449|21,043|1,709|10,293|10,295|81,789|
| Seq | U | FN |1,836|0|866|465|926|1,676|5,769|
| Phy | D | FP |0|0|768|1,891|3,410|9,649|15,718|
| Phy | D | FN |1,314|0|3,637|1,271|5,473|6,838|18,533|
| Phy | U | FP |0|0|266|606|944|3,466|5,282|
| Phy | U | FN |1,741|0|2,312|1,155|3,642|4,802|13,652|

In U Phy, 11,377 of the 11,911 within-scope false negatives and
5,189 of 5,282 false positives occur in scopes where all true
interactions are jointly feasible on the inferred guide but score
**lower** than the proposed relationships. Only 12 missed and
22 false calls are in guide-incompatible scopes, not necessarily
caused by the guide. D Phy shows the same pattern. Replacing the
guide alone is unlikely to address the observed failures here.

| Mode | Panel | Scopes | Scopes with target errors | Higher-scoring target (errors) | Lower (errors) | Incompatible (errors) |
|---|---|---:|---:|---:|---:|---:|
| Seq | D |3,037|386|101 (29,651)|285 (55,545)|0 (0)|
| Seq | U |1,132|149|27 (15,423)|122 (38,031)|0 (0)|
| Phy | D |3,038|537|9 (1,285)|522 (31,426)|6 (226)|
| Phy | U |1,130|231|3 (593)|227 (16,566)|1 (34)|

In D Phy one additional incompatible block had no errors because
the original R138 relationships were retained. Those are not required
to satisfy the alternative event rule. No tied feasible targets with
errors. The second table uses **within-scope model targets**, not the
same errors as the first. Seq targets founder membership; co-membership
can be right even for a paralogous pair. Conversely failing to put
two same-founder paralogs in one group does not count as a missed
ortholog. Orthology and co-membership are not interchangeable.

A higher-scoring feasible target is evidence for an assignment
limitation, not evidence that a new solver will find truth. A
lower-scoring target motivates evaluating *relational* support
before local assignment. Both comparisons describe the entire scope,
not whether any one individual edit would be feasible or favorable.
