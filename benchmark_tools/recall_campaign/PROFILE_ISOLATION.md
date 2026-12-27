# R878. Does the held reference change without a live Viterbi call?

Post hoc mechanistic check after R861a..i. R861e and R861i stopped
at profile assembly before the observed np.take operation; the
first archived discrepancy affected scores in an independently held
reference, not observed changes to accepted predictions. R853a
completed a previous small archived-score check. Do not combine
these attempts with the following cohort, and keep R861 unchanged.
No change to R138, release01, scoring criteria or benchmarks.

R879: twelve fresh sequential Python processes on a single Slurm CPU,
12 GiB, limit three hours. Require >220 GiB free. Each process uses
the first reversed 17 columns in R846, two passes of 52 blocks apiece
unless a stop occurs. Replace every Viterbi batch call with a copy of
the corresponding exact archived integer slice as in R853a. Other
stages still execute. Verify complete outputs against R863. Preserve
all attempts including commands returning an error. Stop the affected
process at its first disagreement. Do not count a stage mismatch as
a valid inference, silently omit an event or schedule replacements
for disagreements. Save every outcome and log outside git.

Compare the packaged profile builder, an equivalent direct np.take
return followed by the original unknown-symbol handling, and the
zero-row builder from R855. The design has four blocks of three methods, in these orders:

1. stock / direct / sentinel
2. sentinel / direct / stock
3. direct / stock / sentinel
4. sentinel / stock / direct

Every arm is tested four times and precedes each other arm twice.
Verify held references at block, profile, lookup and scoring
boundaries. This is a numerical consistency study on one repeated
dataset, not a speed benchmark or proof that a faster method fixes
the original failures. R880 checks all child records and the hashes
of reported outputs against R863. A failure with archived scores
would show that a live Viterbi call is not necessary for that
particular failure. Negative results cannot establish its cause.
