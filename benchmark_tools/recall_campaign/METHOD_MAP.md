# From a protein sequence to an ortholog call

The links below point to application revision
`967f2b39a245eccf7f3b0a963c7071162ae4e53a`, not the current branch.
[R138](R138_frozen.json) records separate hashes for source and installed
files. [Reproduction](REPRODUCE.md) gives the inputs and CLI. The two
high-sensitivity configurations are study settings, not the default CLI.
[Examples](R1007_examples.tsv) use artificial scores, not labels.

## Shared search and grouping

1. **Search.** [High sensitivity](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/accuracy.py#L90) fixes four-residue words,
   100 candidates and Leiden seed 4. [The primary search](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/engine.py#L149)
   uses the full alphabet. The frequency cap is the maximum of 100, the
   number of target proteins divided by 200 and the 99.5th percentile of
   nonzero target word counts (both rounded down). The
   [mask](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/prefilter.py#L230) excludes words *above* the cap.
   The [compiled filter](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/csrc/kmer_prefilter.c#L593) requires at
   least four matching occurrences, keeps up to 5,000 by count, and
   reranks with an [ungapped local score](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/csrc/kmer_prefilter.c#L374)
   on three diagonals. These limits apply per query and target proteome.
   The [non-native fallback](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/prefilter.py#L686) does not do that
   reranking. Do not substitute it in the primary runs.
2. **Score.** [BLOSUM62 rows and gap costs](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/profile.py#L109)
   specify a single-query profile. The [Viterbi recurrence](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/viterbi.py#L302)
   searches locally in a band. At query position i the center is the
   integer part of i times target length divided by query length.
   The [compiled search](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/csrc/hmm_viterbi.c#L129)
   includes up to 64 residues on each side. Opening, extension
   and closing cost 12, 3 and 1; insertion emissions cost another 1.
   The [matrix constants](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/matrices.py#L392) give the filter
   `0.134 m N exp(-0.3176 S) < 0.0001` for positive raw score S, query
   length m and proteome length N. This is a [heuristic](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/evalue.py#L1),
   not a calibration to this recurrence. Retained sequence hits use
   [S divided by the geometric mean of the protein lengths](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/engine.py#L289).
3. **Graph.** [Canonical order](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/orthohmm.py#L212) sorts the search results
   by proteome pair. The [initial graph](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/accuracy.py#L363) excludes self
   hits, not all hits within a species. The first top hit per target
   species wins a tie. For each reciprocal match, average the directional
   scores; the smallest such average is the threshold for that gene
   (infinity if none). A hit meeting either threshold is eligible.
   [Two Leiden passes](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/orthohmm.py#L813) use the initial edges, then add
   [singleton edges](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/accuracy.py#L430).
4. **Profile expansion.** [Groups of 3 to 200 genes](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/profile_expansion.py#L163)
   are eligible for [center-star alignment](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/msa_center_star.py#L80)
   and [position-specific scores](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/msa_profile.py#L153). This step
   uses the original projection, not the opt-in residue-preserving one.
   Columns with at least half gaps do not supply match states. In
   the rest, five substitution-based pseudocounts supplement equally
   weighted residue counts. The [consensus filter](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/profile_expansion.py#L359)
   selects at most 20 group profiles per protein before Viterbi scoring.
   The [profile search](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/profile_expansion.py#L428) uses the full
   database length. A candidate for an outside profile must score at
   least as well as its [weakest member](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/profile_expansion.py#L504).
   To add a graph edge, the [best eligible profile](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/profile_expansion.py#L652)
   must also have a member with sequence support. The next two
   [Leiden passes](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/orthohmm.py#L911) start from initial edges plus
   profile edges, then recalculate singleton edges.
5. **Refinement.** The [branch at 50 species](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/orthohmm.py#L299) changes
   both merge decisions and copy handling. The [numerical settings](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/refinement.py#L35)
   refer to the default refinement profile, not the profile named qfo.
   [Large groups](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/refinement.py#L248) (at least 150 genes, at least ten
   from one species, at least 50 input species) split into singletons.
   At ten or more input species, 70 to 149 genes and at least 14 from
   one species, a different [component rule](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/refinement.py#L1352)
   uses within-group [edges of weight at least 1.5](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/refinement.py#L1265).
   At 50 or more species it retains a group if every resulting component
   would be a singleton. This is not the only copy rule.
   [The saved partitions](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/orthohmm.py#L958) distinguish the last
   clustering from the sequence groups after refinement.

## Phy before joining families

- [Candidate expansion](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/orthohmm.py#L89) precedes tree inference.
  In each direction [sum normalized hits and divide by the geometric
  mean of group sizes](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/refinement.py#L726); require at least 0.03, and
  at least 0.5 hits per member of the smaller group. The [runner-up
  comparison](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/refinement.py#L841) considers partners with evidence in
  both directions. The moving seed's best support must be unique and
  at least 1.5 times the next positive score (twice in round two).
  An intact seed has at most 12 genes and 75% of the recipient's size;
  each recipient takes at most four attachments per round. No new
  component can exceed 500 genes. These are not the recovery limits.
- [Marker selection](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny_pipeline.py#L139) uses single-copy
  candidates ordered by occupancy and then median length. Up to 200
  core markers cover at least half the species each; additional
  markers can place absent species. [MAFFT and FastTree](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny_pipeline.py#L480)
  align the individual markers and estimate a species tree from the
  concatenation. [Minimum-variance rooting](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny.py#L360) restricts
  the search to internal edges for at least four taxa.
- [Gene trees](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny_pipeline.py#L127) require at least three genes,
  two species and a repeated species. Other families contribute
  [all cross-species pairs at high confidence](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny_pipeline.py#L837)
  **without a tree**. The reference gene tree root minimizes
  [duplications then losses](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny.py#L228). With recovery, an
  [alternative midpoint root](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny_pipeline.py#L747) can replace
  it only if the partitions after attachment checks agree. Pair
  decisions need not agree. This is a separate step from the joins below.
- [Species overlap](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny.py#L555) excludes pairs spanning a duplication.
  A mapping conflict alone permits medium-confidence calls. With
  neither conflict nor overlap, pairs receive high confidence.
  The [root-group split](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny.py#L626) uses
  duplications with overlap mapping to the **species-tree root**, not
  every duplication in the tree. [Attachments](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny_pipeline.py#L925)
  require a direct high-confidence pair linking source and target.
  High confidence is a rule, not a probability or a guarantee of a tree.

## Optional family recovery

- [Query selection](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/family_recovery.py#L36) uses the refined sequence
  groups in **both** modes, even though Phy has already made expanded
  candidates when [the search runs](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/orthohmm.py#L1005). Up to three
  members nearest the upper median length (ties by gene index) query
  only [missing proteomes](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/missing_taxa.py#L52). Unlike profile
  expansion, this is a second *single-sequence* search.
- The [secondary filter](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/secondary.py#L110) uses six-residue
  words in [nine classes](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/prefilter.py#L130), skipping words
  with unknown residues or more than 32 occurrences in a target
  proteome. For a given target, count query positions h with a match,
  using the first target position at each. Count successive matches c
  advancing in the target with spacing differing by at most eight.
  Require c > 0. [Choose one](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/csrc/kmer_prefilter.c#L86) by
  maximizing `(4c + h)^2 / (target length + 40)`, ties by target index.
  [Rescoring](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/search/missing_taxa.py#L38) uses the primary HMM and
  original target proteome size, not the size of the short list.
- [Leaders](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/recovery_evidence.py#L90) rank positive nonself matches from
  both searches in each target species. A repeated winner is not
  its own competitor. [Link evidence](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/recovery_evidence.py#L191)
  requires a reverse leader to agree when present. Use s, the lesser
  available directional score, and g, one minus the largest ratio
  of runner-up to top score (zero for a missing ratio). The
  [compact path](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/compact_recovery.py#L11) uses the same definitions.
- [Complementary groups](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/family_recovery.py#L110) must both be
  [intact](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/family_recovery.py#L220), with no species in common.
  Require g >= 0.15 and short/long >= 0.50 (Seq) or 0.75 (Phy).
  Seq also excludes stronger same-species competitors and initial
  group pairs averaging more than three genes per represented species.
  Sum `s (1 + g)`, doubled for reciprocal links, and divide by the
  geometric mean of the two group sizes. In decreasing strength,
  [recheck species and the 200-gene cap](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/family_recovery.py#L50) after
  accounting for earlier joins. In Phy, [multiple duplicated groups](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/family_recovery.py#L88)
  must have at least as many directed votes as species, or votes
  from at least half the species. [Votes](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/family_recovery.py#L74) are
  best hits between constituent candidates with runner-up at most 85%
  of the top score. These need not be reciprocal links.
- [Isolated copies](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/recovery_evidence.py#L243) are candidate singletons
  from the same earlier, nonsingleton cluster. This is a distinct
  procedure. Rank reciprocal links by
  `s (1 + g) (1 + ln(1 + u)) / (1 + v)` using
  [third-species agreements and confident disagreements](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/recovery_evidence.py#L172).
  [Phy](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/family_recovery.py#L187) requires s >= 1, g >= 0.05 and no
  stronger same-species competitor. [Either mode](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/family_recovery.py#L143)
  allows only one gene per species per component; Phy requires at
  least half the possible links between the two components.
- **Seq:** [reciprocal components](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/reciprocal_cores.py#L9) use g >= 0.15
  within groups. [Separation](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/reciprocal_cores.py#L70) requires overlap
  with the largest taxon set in at least ten species and at least half
  the component's own species. [Other genes](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/reciprocal_cores.py#L41)
  follow their strongest available cross-species leader in a selected
  component within the group or remain with the main component.
- **Phy:** [projection](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/recovery_output.py#L24) preserves the selected
  within-tree pairs and adds all cross-source pairs in each joined
  group at medium confidence. [The audit file](https://github.com/JLSteenwyk/orthohmm/blob/967f2b39a245eccf7f3b0a963c7071162ae4e53a/orthohmm/phylogeny_pipeline.py#L1075)
  lists the source families and their members, **not one row per
  pair**. Medium confidence alone does not identify a recovery pair.
  Use source membership to distinguish additions from calls inside
  trees. A shared final group is not sufficient evidence for an
  ortholog pair in a reconciled tree.
