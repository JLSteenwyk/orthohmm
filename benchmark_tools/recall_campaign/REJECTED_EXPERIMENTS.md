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
