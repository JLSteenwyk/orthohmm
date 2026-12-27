# R860. Is the difference in profile assembly associated with replay consistency?

Numerical diagnosis after selection, not a new biological method. Keep R138
and release01 immutable. R845, R847, R850b, R851, R852 and R837a showed
discrepancies in held arrays, execution or proposed candidates. They cannot
by themselves assign a cause or a frequency. In particular, there is no
evidence that changing only one vector width solves the problem. The
archived and observed trials with additional checks sometimes passed.
R855 shows a setup saving using a zero row. It does not measure stability.
At registration R856a had passed and R856b and R859 were in progress.
None of those attempts are included in the following comparison.

Use precisely the first reversed block from R846: 3,720,187 proposal
scores in 52 chunks. Compare complete existing and research emission
builders within each of four fixed CPU implementations (the packaged
library, batch32 disabled, VBMI disabled, same native source at -O2).
Do not switch prefilter, weights, k-mer order, significance threshold,
integer calculation or biological interpretation. Use identical indices
for paired observations. R809 and R810 remain the external score anchor.
The counterfactual emissions in this experiment are from emission_pair.py,
not a modified installed package.

Run 16 fresh processes (R861a..p), consecutively, at four physical CPU
cores on the shared host. First the four builds in the order above, then
the four in reverse order. In each build alternate which builder runs
first, reversing the order within each build on the second appearance.
Start with stock for the first build. Two consecutive passes in each
process unless interrupted or a check fails. Append a step label before
each block. Check held arrays immediately before and after production
profile assembly, immediately after the NumPy take operation when
available, and before and after the native scoring call. Check the
arrays at return, the entire raw integer vector against R809, normalized
scores, E-values, proposal positions and denominators. No eligibility
exclusions for disagreements or signals. Keep the first disagreement
in the local archive and identify the last successful boundary. Do not
use data from a failed job as an eligible score or fill missing results.
No replacement trials for discrepancies. Correct script issues in fresh
IDs. Maximum 60 min, 12 GiB per job. Require 220 GiB available; plan
under 1 GiB of new observations normally, <3 GiB even with saved
disagreements. Do not interrupt other work.

Count paired processes passing both complete identical replays,
discordant pass/fail outcomes, first observed differences by boundary,
and signals. Report application and scheduler failures separately. Relate
a result to actual retained-hit differences only with independent
evidence. No model selection, estimates of the rate on unseen datasets
or end-to-end speedup claims from this repeated single-input diagnostic.
Even zero observed changes is not proof of stability. Do not promote
a lookup on timing alone or attenuate the exact agreement tests.
