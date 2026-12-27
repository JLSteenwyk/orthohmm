# R818. Separate changes in family inputs from changes in the species tree

This explanatory study follows R796 (e5c, no family recovery,
development-exposed QfO). R795 predicts that disabling the
large-copy split alters the 25-marker panel while disabling the
medium split does not. R663/664 established that a different
guide can alter reconciliation even without any change to
candidate families. Test this pathway on the split comparison.
At specification the observed-guide problem is known, R797 is
still in progress and R798 has not started. This study cannot
select a setting, establish a more accurate species phylogeny,
or support promotion. No re-use of held-out data or new seeds.

Within **each** medium-split setting separately:

- Use the two R796 native cells as endpoints. Keep the medium
  setting fixed. Call the inferred species trees A (large split
  active) and B (large split inactive). Compare rooted clades,
  reference taxa, marker and tree hashes; do not assume A or B
  is common across medium settings.
- For a positive control (R819) supply the intact guide back to
  its own families; require the original native outputs including
  confidences, event labels, root groups and memberships. Require
  exact raw gene trees, matching inference settings and complete
  coverage for every replay.
- For R820-823 swap A and B. Use e5c with identical candidate
  inputs, satellite constraints and unrooted trees, regenerate
  rooting, reconciliation, pair assignment and memberships.
  No rerunning gene trees or selecting a favorable donor. If
  the two guide files are byte-identical, omit both swaps in
  that stratum, record the identity and the zero guide contrast.
  If their clades match but their bytes differ, still replay.
- Recompute delivered TP, FP, FN and metric changes using local
  VGNC, SwissTrees and TreeFam-A definitions. Verify the native
  endpoints against R800. Check new, lost and retained labels
  against the matched partner and account for all calls. Count
  unlabelled calls separately. These are not official QfO
  submissions; the latter evaluate only the unmodified design
  in R802-805.
- If the four cells are complete, report both changes at fixed
  guide, both changes at fixed families, their interaction, and
  the mean of each pair of changes. The two means must sum to
  the original R796 change. Use precision, recall and F1 as
  separate outcomes. For SwissTrees use the 18 paired units and
  20,000 shared resamples, seed 61818. Do not bootstrap VGNC or
  pooled TreeFam-A by pair. This comparison separates the guide
  input, not a pure gene-tree effect: family changes include
  eligibility, sequence alignment, gene trees and constraints.

Check the R819 positive control before any swaps; run at most one
replay at a time, after R799 for the swaps. Use Slurm, up to four
physical cores, 32 GiB and two hours per replay. Allow 16 GiB new
storage, retain a 220 GiB free-space floor. Archive failures;
diagnose and retry only with the same evidence and method. If
a control fails do not use incomplete results. Keep these costs
separate from production timing.
