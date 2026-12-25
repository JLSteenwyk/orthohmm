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
