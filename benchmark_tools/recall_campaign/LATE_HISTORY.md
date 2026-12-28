# R980. Connecting the later decisions to their source

Keep the original R681b, R682, R686 and receipt follow-ups unchanged.
This is a reproducibility inventory of the records that postdate those
checks, not an additional accuracy experiment or a new denominator
for the earlier success rates. It is not a selection gate. Keep
the failed launches and the replay exclusions.

## R981. First-parent history

After the application checks, record the complete application and
research revision names **before** launching the inventory. Use
experiment_history.py with those explicit arguments. Require the
original R681b application and research snapshots in the respective
histories, and resolve the older 7f3a9e40 fixed-graph comparison
separately. Resolve every declared research base. Unlike R681b also
index named protocol documents, including entries without code.
Distinguish first committed text, revisions of the ledger entry,
the first version of each named script committed alongside that
entry and the version at the snapshot. A non-launch is not
evidence of execution. Keep all explicit qualifiers (in particular
those on application fields not naming a revision). Never infer
a version actually run solely from ancestry, filenames, or the
best current code. Use a checkout with the application branch and
all relevant history available.

## R982. Match recorded drivers

Use all direct results/R*/verified.json receipts with job >109775
(the R682 cutoff) through a fixed last job ID recorded at the time
of the R981 snapshot. Do not select by status or favorable outcome.
This scope omits timed production manifests, local calculations,
failed jobs without receipts and moved-aside failures. The separate
allocation ledger covers recorded Slurm attempts, not just these
receipts. Reconcile R982 log hashes against that ledger before
reporting coverage. Limit each job to one counted receipt.

Require both the script's name in the command from GNU time and
a matching SHA-256 for a committed version of that same file in
the individual receipt or one of the bounded metadata children
from R686. Distinguish a direct digest from a nested match. Report
all matching revisions, not just the newest one, and failures to
match. No substitution of imports, adjacent files or ledger names
for a command. Conflicting matches require investigation. Check
that earlier version records and asset origins persist. Published
coverage refers to these records alone, not the full dependency
set or a guarantee of identical scientific output.

Run each on the local Slurm host with one CPU, 8 GiB, one hour,
200 GiB free. Expected new storage <32 MiB. Do not count these
inventory commands in their own snapshot. Preserve logs and add
their resource accounting at closeout.

For these untimed checks the output and scratch volume can be
separate from the volume with the earlier records. Use the R1043
procedure in REPRODUCE.md section 7. The 200 GiB reserve applies
to output and scratch; the input and log volume must still have
190 GiB free. Check both on every launch.
