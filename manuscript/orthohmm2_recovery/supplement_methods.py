"""Supplementary Methods for the optional recovery pass. Examples: R1006 and R1007."""
from csv import DictReader
from pathlib import Path


HEADINGS = (
    "Finding matches and joining complementary families",
    "From a family link to an ortholog pair",
)

# Blank heading denotes another paragraph. None denotes the example table.
METHODS = (
    (
        ("Which proteins undergo a second search?",
         "A species missing from one group can have a representative in another. Both modes select queries "
         "from the sequence groups after refinement, before any expansion for tree inference. Each incomplete "
         "group of at least two proteins contributes up to three members closest in length to the upper median. "
         "Gene index breaks ties. Each query is compared only with proteomes absent from that group."),
        ("How does the program choose one target?",
         "The filter encodes amino acids in nine classes: AG, C, DENQ, FWY, H, ILMV, KR, P and ST. "
         "It skips six-residue words that contain an unknown residue or occur more than 32 times in the "
         "target proteome. For each target protein, each matching query position contributes once, using "
         "the first occurrence in that protein. Let h count these positions. Let c count consecutive "
         "matches that advance in the target and differ in spacing between query and target by at most "
         "eight residues."),
        ("",
         "The filter requires c of at least 1. It ranks targets of length L by "
         "(4c + h)\u00b2 / (L + 40), breaking ties by target index. Two matching words at adjacent positions "
         "in both proteins give h = 2 and c = 1. The filter score for a seven-residue target is 36/47. "
         "The second search scores only the selected protein with the HMM. The E-value calculation uses the total length "
         "of that target proteome. The filter score does not contribute to the HMM score."),
        ("How much support does a link have?",
         "For each query and target species, the program ranks significant matches from both searches "
         "by length-normalized HMM score, excluding self hits. A repeated hit does not count as a competitor. "
         "A top match across species must agree with the reverse top match if one exists. Let s be the "
         "lower of the two scores, or the only available score. The margin g is one minus the larger "
         "of the two ratios of runner-up to top score. Missing competitors contribute zero."),
        ("When can two groups join?",
         "Seq considers refined groups. Phy considers expanded candidates that reconciliation left intact. "
         "Apart from the isolated copies described on the next page, two groups must share no species. "
         "A supporting link requires g of at least 0.15 and a shorter-to-longer length ratio of at least "
         "0.50 in Seq or 0.75 in Phy. In Seq, neither protein may have a stronger match to another protein "
         "of its own species. A missing reverse score is replaced by the forward score for this comparison."),
        ("",
         "A link contributes s(1 + g), doubled for a reciprocal match. For groups of m and n proteins, "
         "the sum of link weights divided by \u221a(mn) gives the strength of the proposed join. Seq excludes "
         "proposals with more than three genes per represented species on average across the two groups. "
         "The program visits proposals in decreasing strength, using group indices to break ties. Each "
         "join must preserve disjoint species sets and leave at most 200 proteins in the combined group."),
        ("",
         "In Phy, a union involving at least two groups with duplicated genes requires additional support. "
         "Each directed top hit between constituent groups counts as a vote if its runner-up scores at most "
         "85% as highly. The union needs at least as many votes as species, or votes from at least half "
         "the species. Otherwise the original groups remain separate."),
    ),
    (
        ("A worked example with four species",
         "Group A contains genes a and b. Group B contains genes c and d. Each gene comes from a different species. "
         "All four proteins have the same length. Only a and c match across the groups, with a normalized "
         "score of 2 in both directions. Their next-best matches in the corresponding species lie outside "
         "the groups and score 1.2 and 1.0. The margin is 1 \u2212 max(1.2/2, 1.0/2) = 0.4. "
         "The link weight is 2 \u00d7 1.4 \u00d7 2 = 5.6 and the strength of the join is 5.6 / \u221a(2 \u00d7 2) = 2.8."),
        None,
        ("",
         "When both groups remain intact, Phy adds all four cross-group pairs at medium confidence. "
         "The other three pairs have no direct hit. No joint gene tree supports these four calls. "
         "If reconciliation divides B into two groups, the same link adds no pair. The joins do not "
         "replace within-tree decisions. Supplementary Table S9 distinguishes these additions from "
         "changes caused by rooting or by expansion before tree inference."),
        ("",
         "Two separate changes illustrate why the modes can disagree. If the length of a is 60% of "
         "that of c, with all scores held fixed, only Seq joins the groups. With equal lengths but a "
         "same-species match scoring 2.5 for a, only Phy joins them."),
        ("Reuniting genes separated by refinement",
         "A separate procedure applies to singletons that belonged to the same group before refinement. "
         "Each link must be reciprocal. Among third species with matches from both genes, u counts "
         "agreements on the best target. v counts disagreements for which both best scores exceed "
         "1.05 times their respective runner-up scores. Links are considered in decreasing order of "
         "s(1 + g)[1 + ln(1 + u)] / (1 + v). Each component can contain at most one gene per species."),
        ("",
         "Phy also requires s of at least 1, g of at least 0.05, no stronger same-species match and "
         "support for at least half the possible links between components. For example, four isolated "
         "copies in four species form a chain with reciprocal scores 3, 2 and 1.5. With no other hits, "
         "Seq joins all four. Phy joins the third copy because one of two links is present. A single "
         "link out of three does not suffice to add the fourth."),
        ("Distinguishing multiple copies in Seq",
         "Within a group, reciprocal links with g of at least 0.15 define connected components. "
         "The component with the most species anchors the comparison. Gene count and then component index break ties. A second component separates "
         "if it shares at least ten species with the anchor and at least half its own species also "
         "occur there. Each remaining gene follows its strongest available top match to one of these "
         "components in another species, or stays with the anchor if none exists."),
        ("",
         "The examples use constructed scores, not benchmark families. The research script "
         "recovery_examples.py reproduces the decisions with OrthoHMM revision 967f2b39."),
    ),
)

EXAMPLE = (
    ("Genes", "Direct HMM hit", "Phy: both intact", "Phy: B split"),
    ("a and c", "Yes", "Added", "Not added"),
    ("a and d", "No", "Added", "Not added"),
    ("b and c", "No", "Added", "Not added"),
    ("b and d", "No", "Added", "Not added"),
)


def confirm():
    root = Path(__file__).resolve().parents[2]/"benchmark_tools/recall_campaign"
    with (root/"R1007_examples.tsv").open() as f:
        data = list(DictReader(f,delimiter="\t"))
    if [r["app"][:8] for r in data]!=["967f2b39","f9409c9d","508da156"]:
        raise ValueError("Unexpected examples")
    for r in data:
        if (r["classes"]!="AG C DENQ FWY H ILMV KR P ST" or
                [float(r[k]) for k in ("illustration_score","margin","illustration_weight",
                                       "illustration_strength")]!=[36/47,.4,5.6,2.8] or
                [int(r[k]) for k in ("join","medium","seq_join","split_medium","seq_rival",
                                     "phy_rival","seq_short","phy_short","seq_copies","phy_copies")]
                !=[1,4,1,0,0,1,1,0,4,3]):
            raise ValueError("Inconsistent example")
