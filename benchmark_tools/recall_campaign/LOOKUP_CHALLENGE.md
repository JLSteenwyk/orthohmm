# R891. Secondary HMM scoring, deployment challenge

Registration after R836 and R889b. R836 had four substitutions
among discarded Seq nominations and the Phy worker rightly rejected
one contradictory repeated hit. The other 99,043 repeated hits and
all 569,944 accepted identities agreed, but 99 scores differed in
Phy. All ten affected queries lie within a 58-row span. Input hashes
on entry do not prove continued equality. This is not an independent
accuracy benchmark or a claim of causation.

Hypothesis: the R855 direct table with a neutral final row for
unknown residues implements the same profiles in the long, stock
installed workflow, not just short isolated replays. It avoids a
second full-size indexed write. Prior evidence is not proof that
this will prevent any of the observed discrepancies.

- Before submission: freeze receipt sources, test exact profile
  arrays including ambiguous residues and inherited gap behavior.
  Use one sequential pair (Seq then Phy), stock R724 interpreter,
  4 physical cores, 32 GiB, 8 h, preserve 220 GiB free at launch,
  allow 12 GiB, no intervening selection. Check input order and
  archive the stock R836 observer boundaries. Only change the
  recovery search profile generator. Additionally hash query and
  database residues and offsets, lengths and search sizes around
  **each** scoring pass, including successive passes. Compare
  the profile inputs and emission fingerprints across same slices.
- R892 uses the R743 input, clustering, acceptance, ordering and
  product checks, including all primary hits supplied by R144 and
  R139 and reuse of unrooted trees only. No timing interpretation.
  The normal repeated-hit rejection and all counters stay active.
  Never supply earlier secondary scores. Monitor both workflows.
- R893 independently replay the R837 comparison for each available
  trace. Require equality to R809/R810 (all candidates, normalized
  scores, E-values and hit arrays), bind to the process, verify
  profile and per-pass accounting. Compare against R889b's earlier
  failed observations. No full pass if either worker fails or a
  nomination differs; retain partial measurements and failure.
  A passing pair would support feasibility only; the controls too
  have passed on occasion. Do not pool into stock or select a
  production release by this result.
