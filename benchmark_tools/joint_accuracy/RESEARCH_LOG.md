# Joint accuracy work log

2026-12-28 21:36 UTC. J000: checked both branch tips, R138 native build
and Leiden hashes, the no-recovery inventory, R493, R993, R393,
R494, R563-569, R911 and the earlier handoff. No inference yet.
The original volume is nearly full. Store new raw data separately
on the local system disk. No changes to prior run records or defaults.

21:51 UTC J001/J002: 873bf830 pushed and verified. The production
driver checked both installed inventories. Five tests passed with
ResourceWarning treated as an error after replacing the inherited
adapter with a checked input reader which closes each file. Slurm
112967 (D0) and 112968_[1-7%3] (D1-D7 after D0 succeeds) submitted
at four physical CPUs and 7 GiB per task. Both queued as of this
entry. All four arms and all four views in each history.

J003 fixed before outputs. Independent scoring, common-gene audit
and leave-target-out eligibility. Six further tests passed, including
32 random checks of metrics against the established scorer. Predicted
species presence is a proxy, not a label. Run joint_audit.py J003-D0
J002-D0 after the pilot and joint_audit.py J003-main J002-D0 ...
J002-D7 in a separate readback after all histories. Do not count
the pilot readback as an independent observation.

21:58 UTC. The commit 8d6f2e29 passed 11 tests locally. Separate audit
allocations 112990 (D0) and 112991 (all). J004-J006 registered while
112967 and 112968 still pending. Prior calibration R391..396 saw
oracle scope; the new design deliberately operates on inferred groups
and includes both retained and uncalled pairs. Preserve the ablations.

22:10 UTC. 8346fc9f pushed. D0 started about 21:59 UTC. J004 passed
18 tests including exact swap and tie checks. A technical read of
completed intact Seq+Phy arms confirmed 23,304 and 7,680 candidate
rows respectively, no non-finite values or swaps. No fitting yet.
The number of eligible interactions is not the number of new pairs.
J004 exports label-free evidence, scoped to observed proteomes and
the indicated R138 arm. Run witness_extract.py J004-Dn J002-Dn. Keep
the J004 code fixed while waiting for and running these jobs.
