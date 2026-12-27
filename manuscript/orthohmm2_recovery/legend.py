"""The same text is used for portable proof, Iris and manuscript captions."""
from pathlib import Path
import sys


FIGURES = {
    "1": (
        "Challenges in orthology inference and the OrthoHMM2 workflow",
        "A, Letters denote species and numbers distinguish copies. (i) A duplication followed by "
        "loss of different copies leaves one gene in each species, but the surviving genes are "
        "paralogs. Dashed branches end at losses. (ii) Both copies in X are orthologs of Y1. "
        "(iii) Splitting a four-gene orthogroup into two clusters misses four of six pairs. "
        "B, OrthoHMM2-Seq reports groups after sequence-based refinement. OrthoHMM2-Phy expands "
        "candidate families and reconciles gene trees with a species tree. Optional family recovery "
        "searches proteomes missing from a family. In the example from Aiii, joining two families "
        "restores four pairs. For Phy, these additional pairs have family-level HMM support, "
        "not a speciation inferred in a shared tree.",
        "Three gene trees illustrate hidden paralogy, one-to-many orthology and fragmentation. "
        "The two modes share an HMM search and profile recruitment. An optional second search "
        "links families with complementary species membership."
    ),
    "2": (
        "Mean F1 and mean rank across five benchmarks",
        "A, Mean F1 across OrthoBench, VGNC, SwissTrees, TreeFam-A and Three Kingdoms, "
        "ordered from highest to lowest. Shaded rows identify OrthoHMM2 with family recovery. "
        "B, Each circle represents one benchmark rank. Repeated ranks are stacked. Black ticks "
        "and numbers indicate mean ranks; 1 is best. C, The three highest mean F1 scores under "
        "equal weighting of the five benchmarks, equal weighting of the three datasets after "
        "averaging QfO scores, or restriction to OrthoBench, VGNC and SwissTrees. D, Paired "
        "comparisons with the same OrthoHMM2 modes without recovery. Each comparison ranks ten "
        "configurations, replacing the two controls with the two recovery runs. Lines in A and "
        "brackets in D show conditional 95% intervals from 20,000 paired resamples of 70 "
        "OrthoBench families, 18 SwissTrees and 255 BUSCO markers. VGNC and TreeFam-A remained fixed.",
        "OrthoFinder-Phy led with 86.90% mean F1 and a mean rank of 1.8. OrthoHMM2-Phy ranked "
        "third by mean F1 at 82.41% and second on the three primary benchmarks. Recovery raised "
        "mean F1 by 3.16 percentage points for Phy and 5.37 for Seq."
    ),
    "3": (
        "F1 scores and precision-recall frontiers by benchmark",
        "A, F1 scores for the ten configurations in Figure 2. Bold values identify configurations "
        "on each benchmark's precision-recall frontier, not necessarily the highest F1. "
        "B-G, Numbers refer to the rows in A. Rings mark configurations for which no other method "
        "matched or exceeded both precision and recall and improved at least one. Black steps connect "
        "these observations. D enlarges the high-precision region of C without recalculating the "
        "frontier. In G, labels identify two pairs of nearly coincident observations at 100% marker "
        "precision. Axis limits differ. TreeFam-A provides supporting evidence; Three Kingdoms "
        "evaluates BUSCO markers only.",
        "OrthoHMM2-Phy had the highest OrthoBench F1 (74.73%) and the second-highest SwissTrees "
        "F1 (83.61%). It lay on four frontiers, including TreeFam-A, where 95.96% precision "
        "contrasted with 49.05% recall. OrthoHMM2-Seq lay on none."
    ),
    "4": (
        "Effects of family recovery on precision, recall and F1",
        "A, Each circle represents a pair of the ten reference proteins in RefOG049. Filled "
        "circles denote pairs in the same predicted orthogroup. Open circles mark missed pairs. "
        "The outlined block spans the 16 pairs between two intact candidate families. Extra pairs "
        "link a reference protein to a protein outside RefOG049. B-D, Changes relative to the "
        "same mode without recovery. In each row OrthoHMM2-Seq appears above OrthoHMM2-Phy. Bold "
        "numbers indicate decreases. Horizontal lines show paired 95% resampling intervals where "
        "available. VGNC and pooled TreeFam-A have no intervals. The transfer tests used 10,250 "
        "YGOB pillars and two sets of simulations (ten seeds across seven conditions and five seeds "
        "across two conditions). The stress test scored the 48 species shared across nested inputs "
        "in eight simulated histories. Axis scales differ.",
        "Joining two groups restored all 16 missing pairs in RefOG049. Across the five benchmarks "
        "both modes gained recall without lower point estimates of precision. Phy precision fell "
        "by 0.07 percentage points on YGOB and by 1.21 points in the 50-species stress test."
    ),
}


def title(key):
    if key=="GA":
        return "Graphical abstract"
    return ("Supplementary Figure " if key.startswith("S") else "Figure ")+key+". "+FIGURES[key][0]


def write(folder):
    dest = Path(folder)/"evidence"
    dest.mkdir(exist_ok=True,parents=True)
    for key,(_,caption,alt) in FIGURES.items():
        for part,words in (("caption",title(key)+". "+caption),("alt",alt)):
            (dest/f"Figure_{key}.{part}.txt").write_text(words+"\n",encoding="utf8")


if __name__=="__main__":
    write(sys.argv[1])
