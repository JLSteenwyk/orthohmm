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
    "S1": (
        "Orthology benchmarks and conditional functional similarity",
        "A, F1 for the ten configurations in Figure 2, in the same order. Lines beneath values span 0 "
        "to 100%; bold values identify the highest F1, calculated before rounding. B, Mean similarity "
        "on pairs with Gene Ontology (GO), Enzyme Commission (EC) or feature architecture similarity "
        "(FAS) scores. The evaluated sets differ across methods and measures (Supplementary Figure S6). "
        "These three means do not enter the F1 ranking.",
        "OrthoHMM2-Phy ranked first on OrthoBench and OrthoFinder-Phy on VGNC, SwissTrees and "
        "TreeFam-A. The highest Three Kingdoms F1 was 99.13% for SonicParanoid. The functional columns "
        "show conditional scores, not F1."
    ),
    "S2": (
        "Historical runtime comparison on three bacterial proteomes",
        "A, Elapsed time through orthogroup inference, including startup but excluding optional "
        "sequence exports. B, Initial search time. Bars show medians. Ratios divide the OrthoHMM1 "
        "median by each row's median. Three sequential repeats used 6,432 proteins and a 16-core limit. "
        "OrthoHMM1 v0.1.0 used four phmmer workers (HMMER v3.4) with four threads each and four workers "
        "for later stages. OrthoHMM2 (c40d1668, before family recovery) used 16 CPUs with four threads "
        "per search worker. The failed pilot was excluded. These shared-host times do not establish "
        "equal accuracy or scaling to larger datasets.",
        "OrthoHMM1 took 275.31 seconds. OrthoHMM2-Seq took 20.57 seconds and OrthoHMM2-Phy 41.42 "
        "seconds. Initial search time decreased from 272.93 seconds to approximately 13 seconds."
    ),
    "S6": (
        "QfO coverage, scoring populations and shared pairs",
        "A, A protein counts once if it has a predicted partner in another species. Circles show pooled "
        "coverage of 984,137 proteins. Lines and bars show the range and middle 50% of coverage across "
        "78 proteomes, not confidence intervals. B, Numbers of submitted pairs and pairs scored for GO, "
        "EC and FAS. FAS samples pairs independently and its scored fraction is not annotation "
        "coverage. C, EC similarity among pairs scored in both phylogenetic runs, in just the indicated "
        "run, or in either subset combined. OrthoHMM2-Phy appears above OrthoFinder-Phy. The two runs "
        "had identical values for every shared pair. Protein coverage is not reference recall.",
        "Coverage ranged from 55.57% to 76.22%. OrthoHMM2-Phy and OrthoFinder-Phy shared 107,080 EC "
        "scores. The higher pooled mean for OrthoHMM2-Phy reflected a larger fraction of shared, "
        "high-scoring pairs."
    ),
    "S3": (
        "Family-level uncertainty on OrthoBench",
        "A, OrthoHMM2-Phy with recovery minus OrthoFinder-Phy, with nominal 95% percentile intervals "
        "from 20,000 paired resamples of 70 reference groups. The F1 interval includes zero. B, Each "
        "point represents one family. Weighted F1 is not the mean of family F1 scores. C, Recalculating "
        "weighted F1 without each family in turn left the smallest difference after omission of "
        "RefOG025. Both methods recovered its 78 pairs, but OrthoFinder-Phy added 624 extra pairs. The "
        "sensitivity analysis leaves the primary scores unchanged. Intervals do not account for prior "
        "tuning on OrthoBench.",
        "OrthoHMM2-Phy scored higher on 26 families and lower on 34, with 10 ties. The difference in "
        "weighted F1 was +1.99 percentage points overall and +0.12 points without RefOG025."
    ),
    "S4": (
        "Sequence-only versus phylogenetic F1",
        "A, The four proteins in Family0022538 yield four cross-species pairs by group membership and "
        "two after reconciliation. Letters distinguish species and numbers distinguish copies. This "
        "example illustrates output rules, not benchmark accuracy. B, F1 for each configuration. C, Phy "
        "minus Seq, calculated before rounding. Both OrthoHMM2 modes used family recovery. "
        "OrthoFinder-Seq uses the clustering checkpoint of OrthoFinder v3.1.5. On QfO, Seq uses "
        "group-derived pairs and Phy uses native pair predictions. The contrasts compare pipelines, not "
        "tree inference alone. TreeFam-A provides supporting evidence and Three Kingdoms covers only "
        "BUSCO markers.",
        "The switch from Seq to Phy increased F1 on four of five benchmarks for each tool. OrthoHMM2 "
        "lost 2.32 points on TreeFam-A. OrthoFinder lost 0.09 points on Three Kingdoms."
    ),
    "S5": (
        "Candidate expansion and family recovery",
        "A, F1 from group membership without gene trees (left) and after reconciliation (right). "
        "Original families are the sequence groups before expansion. Provisional groups combine "
        "candidates without reconciliation; they are a diagnostic, not a separate inference mode. Bold "
        "values give the OrthoHMM2-Seq and OrthoHMM2-Phy results with recovery. B, Expanded minus "
        "original Phy, both without recovery. After restricting calls to the same root group, switching "
        "the family set and species tree in both orders gives their average contributions. Detachment "
        "separates unsupported satellites. Terms sum before rounding. C, Expansion contrasts the two "
        "Phy controls. Recovery contrasts the bold values with original Seq or expanded Phy. Lines give "
        "Bonferroni-adjusted intervals across 48 contrasts per endpoint (100,000 paired resamples, "
        "familywise level 95%). VGNC and pooled TreeFam-A have no intervals.",
        "Expansion improved Phy F1 by 4.50 points on SwissTrees and 0.79 points on OrthoBench. The "
        "inferred species tree accounted for 1.28 points on SwissTrees. Family recovery yielded "
        "additional gains."
    ),
    "S7": (
        "Computational cost in two shared-host studies",
        "A, OrthoHMM2 without family recovery and OrthoFinder v3.1.5. B, The same OrthoHMM2 controls "
        "and the frozen recovery implementation in a later, busier period. Each study comprised three "
        "sequential blocks on nested inputs of 4, 8 and 12 OrthoBench proteomes (73,266, 165,168 and "
        "251,378 proteins). Circles from top to bottom show individual blocks on logarithmic axes. "
        "Numbers are medians. Runs used 32 physical cores and a 128 GiB memory limit. Wall time "
        "includes required preprocessing and inference. CPU time sums work across processes. Peak "
        "memory is the task control group's maximum charge. Compare configurations within a study only. "
        "Supplementary Table S1 reports individual runs and host activity.",
        "Control wall times increased between studies. In the recovery study, median elapsed time on 12 "
        "proteomes was 10.40 minutes for OrthoHMM2-Seq and 53.30 minutes for OrthoHMM2-Phy. All three "
        "runs of each configuration appear separately."
    ),
    "S8": (
        "Where true relationships were lost and recovered",
        "A, Raw counts of reference pairs at successive stages. Circles show fractions of the input "
        "totals on a 0-100% scale. Rows are not nested. A direct hit is not required to group two "
        "genes. B, Misses of the Phy control classified once by the latest shared evidence. The "
        "numerator counts pairs recovered in each class. New losses were present in the control but "
        "absent after recovery. The ineligible pairs are within species. For disconnected pairs without "
        "a direct hit, forced HMM scoring distinguishes passing candidates from insufficient scores. C, "
        "Contributions to the recall difference in percentage points with each benchmark's weights and "
        "smoothing. Blue indicates a contribution favoring OrthoHMM2-Phy, red favors OrthoFinder-Phy. "
        "Ineligible pairs contribute zero. These descriptive differences do not estimate the gain from "
        "changing a threshold.",
        "Most VGNC pairs regained came from genes previously grouped together. On OrthoBench, connected "
        "but separately clustered pairs accounted for 10.09 of the 12.17 points of lower recall than "
        "OrthoFinder-Phy."
    ),
    "S9": (
        "Pairwise F1 in simulations generated after method selection",
        "A, Phy. B, Seq. The first two columns compare the OrthoHMM2 control and recovery. The third "
        "gives OrthoFinder v3.1.5 in the corresponding mode. Circles and lines show the mean difference "
        "from each comparator and the paired 95% interval, in percentage points. The main series used "
        "ten seeds for seven conditions. High turnover increases duplication and loss rates. Both high "
        "combines high turnover with high divergence. Two subsampling conditions retained five or six "
        "of the original eight species. A separate series used five other seeds with 16 species. "
        "Summary rows average conditions within each seed. Interval estimates resample seeds, not "
        "individual pairs.",
        "Mean Phy F1 rose from 91.08% to 92.97% in the main series, compared with 93.62% for "
        "OrthoFinder-Phy. Recovery improved both modes most under high sequence divergence."
    ),
    "S10": (
        "Sensitivity to the number of species in the input",
        "A, Mean F1 for the same 48 species across eight simulated histories. Within each history, "
        "one species was added at a time without changing the original sequences. Dashed lines and "
        "open circles denote controls. Solid lines and filled circles denote recovery or OrthoFinder "
        "v3.1.5. The vertical scales differ. Shading in A and B marks the two input sizes at which "
        "OrthoHMM2 applies the large-copy split during refinement. B, Recovery minus control. "
        "C, Effect of disabling this split with recovery enabled, a post hoc diagnostic. Circles and "
        "lines in B and C give mean differences and paired 95% intervals from 20,000 resamples of "
        "histories. Nested inputs are not independent replicates.",
        "At 50 input species, recovery gained 11.60 points of recall and lost 1.21 points of precision "
        "in OrthoHMM2-Phy. Omitting the large-copy split increased Phy F1 by 5.55 points but decreased "
        "Seq precision by 5.91 points."
    ),
    "S11": (
        "HMM and DIAMOND searches at similar homology recall",
        "A, Mean scores on five reporting seeds in each of seven conditions. Each search supplied "
        "hits to the same clustering procedure. Homology recall includes paralogs. Ortholog scores "
        "use the resulting groups. B, HMM minus DIAMOND. Lines show paired 95% intervals from 20,000 "
        "resamples of the five seeds with adjustment for eight F1 comparisons. Both high denotes high "
        "divergence and high turnover. C, Pooled counts of pairs predicted with only one search. Rows "
        "classify the first path available before refinement, starting with edges and hits shared by "
        "both searches. A shared hit need not give a shared edge. Other edges lack a direct hit in the "
        "corresponding search. The last column partitions the mean F1 difference by pair class within "
        "datasets before averaging. Paths describe the observed graphs, not the effect of removing a hit.",
        "Homology recall was 76.80% with HMMs and 77.09% with DIAMOND. Ortholog F1 was 3.09 points "
        "higher with HMM hits. Pairs connected only through paths requiring search-specific hits "
        "accounted for 3.06 points of this difference."
    ),
    "S12": (
        "Precision and recall during method development",
        "A and B, Highest mean recall and F1 observed at each limit on precision loss. In 136 screens, "
        "1,969 Seq and 8,554 Phy settings had all five scores. The plots retain settings that matched "
        "or exceeded the F1 of both initial controls on every benchmark. Loss is the largest shortfall "
        "from the higher control precision on any benchmark. Steps preserve observed scores without "
        "interpolation. Circles mark zero loss and the smallest loss giving the highest mean. Dashed "
        "lines give the frozen recovery result. Vertical scales differ in B. C, Unrestricted removes "
        "only the precision constraint. Omission min. is its lowest maximum after removing one screen "
        "at a time. The final column gives the smallest loss at the unrestricted maximum. Screens "
        "overlap. Maxima need not represent the same settings or meet other acceptance criteria.",
        "For Phy, allowing a 4.22-point loss of TreeFam-A precision increased the best observed mean "
        "F1 from 82.98% to 84.69%. For Seq, removing the precision constraint did not raise the best "
        "observed mean F1 of 77.14%."
    ),
    "S13": (
        "OrthoHMM2 with recovery versus OrthoFinder",
        "A, The same 73,266 proteins were analyzed in each run with 32 physical cores and 128 GiB. "
        "A to D identify blocks and 1 to 4 give the order within a block. Host activity is the mean "
        "number of busy logical CPUs outside the task, out of 192. OrthoFinder v3.1.5 stopped at clustering (Seq) "
        "or completed phylogenetic inference (Phy). Both OrthoHMM2 modes used recovery. B, Ratios of "
        "elapsed time, CPU time and peak task memory within each block. Color identifies the denominator. "
        "These technical repeats on one selected input were separate from the studies in Supplementary "
        "Figure S7. Backups overlapped A3, B4, D2 and D3. No adjustment for host load (Supplementary Table S15).",
        "Four blocks compare elapsed time and host activity. With recovery, OrthoHMM2-Seq finished before OrthoFinder-Seq every time. OrthoHMM2-Phy took longer and used less peak memory than OrthoFinder-Phy in every block."
    ),
    "GA": (
        "Graphical abstract",
        "A schematic example of recovery and paired changes in mean F1 on the five benchmarks.",
        "A second HMM search links two groups of three and two proteins, adding six pairs. Mean F1 "
        "increased from 69.75% to 75.12% for OrthoHMM2-Seq and from 79.25% to 82.41% for OrthoHMM2-Phy."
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
