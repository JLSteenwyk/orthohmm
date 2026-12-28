# OrthoHMM2: joint precision and recall experiments

Read [the registered design](GOAL.md) before the results. Raw data and
production executables stay outside both git checkouts. The previous
study in [recall_campaign](../recall_campaign/README.md) is closed.
No inference code in this directory is the public application.

## Local reproduction

Use the archived Python 3.10 environment, MAFFT and FastTree documented
in [the earlier verification](../recall_campaign/REPRODUCE.md). Supply
OH_ARCHIVE if not using the original input layout. Set OH_JOINT to a
new private directory with tmp, cache and logs subdirectories on a volume
with over 200 GiB free. Keep those on the compute host. From this
directory, with the historical working directory in WORK:

```sh
export PYTHONPATH="$WORK/recall_20261225/frozen01:$WORK/speed_20261221/head35/new:$PWD/../..:$PWD/../recall_campaign:$PWD"
export PYTHONHASHSEED=0 PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES= NUMPY_MADVISE_HUGEPAGE=0
export TMPDIR="$OH_JOINT/tmp" NUMBA_CACHE_DIR="$OH_JOINT/cache"
python -B -W error::ResourceWarning -m unittest -v test_design
python -u joint_runs.py D0 J002-D0
```

Only the last line is an inference run. Run D0..D7 separately in
four-physical-core Slurm allocations, with matching J002 names. The
driver pins the CPU budget, checks R138 and the original control
against retained hashes, increases native thread limits in the child
only, and refuses validation/confirmation histories. It does not require
a GPU. The generated `verified.json` includes script identifiers, costs,
input/history evidence and package versions. The checkpoint rollup
covers primary hits, not the separate recovery search. Wall time includes
the scientific CLI but is not an eligible primary speed measurement.

The initial benchmark summary copies the full-precision original and
recovery rates from R493. The unit test independently binds every row.
Do not compare numbers pooled across native ortholog calls and simulated
co-membership or count the four views as independent histories.

Follow RESEARCH_LOG.md, EXPERIMENTS.tsv, J003.md through J017.md
and the named script arguments. For fresh recomputation use suffixes
J008b-Dn, J012b-Dn and J013b-Dn for the three numeric input stages
(5ed451cd); J008-mode-fold for the learned tables. The optional
stability_audit.py compares the 160 completed original bundles
from c1ecd4de. It requires the historical evidence directories and
is not a source of training data. The independent J013-main audit
compares all 8 new histories with exhaustive HMM scores. The raw
output folder of `development_diagnostics.py J017-tables` includes
the compact [development records](D_BASELINES.md).
