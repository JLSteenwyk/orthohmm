<p align="center">
  <img src="https://raw.githubusercontent.com/JLSteenwyk/orthohmm/main/docs/_static/img/logo.png" alt="OrthoHMM" width="400">
</p>

# OrthoHMM

HMM-centered orthology inference from protein FASTA files.

[Documentation](https://jlsteenwyk.com/orthohmm/) |
[Report an issue](https://github.com/JLSteenwyk/orthohmm/issues) |
[CI](https://github.com/JLSteenwyk/orthohmm/actions) |
[Coverage](https://codecov.io/gh/JLSteenwyk/orthohmm)

OrthoHMM combines a built-in k-mer prefilter and profile-HMM scoring with
Leiden clustering. High-sensitivity inference and phylogenetic reconciliation
are optional. The default built-in search does not require HMMER or MCL.

## Install From Source

Python 3.10 or newer is required. A C compiler with OpenMP support builds the
native CPU kernels during installation. Without it, standard search can use
the slower Numba fallback; high-sensitivity profile expansion requires the
native alignment kernel. Linux users can install GCC and its development
runtime through their system package manager. On macOS, GNU GCC/OpenMP must
be configured before installation for native kernels.

```sh
git clone --depth 1 https://github.com/JLSteenwyk/orthohmm.git
cd orthohmm
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install .
orthohmm --help
```

This installs the checked-out revision, which may differ from the published
PyPI release. For a generic-CPU source build rather than a host-optimized
build, use `ORTHOHMM_CPU_TARGET=baseline python -m pip install .`.
Built wheels remain platform-specific. CUDA compilation is optional when
`nvcc` is available; GPU hardware is not required for CPU inference.

Host-optimized CPU builds select the scoring kernel at compile time. With
AVX-512 VBMI, VL and BW support they score up to 64 targets in parallel.
The kernel centers targets of different lengths within each batch.
For sufficiently long profiles and varied target lengths, the 8-bit
kernel recenters targets in four or eight blocks of profile rows.
It moves the existing scores along with the targets to skip unused
columns without changing any target's alignment band.
The 16-bit path requires the standard insertion score, nonpositive gap
transitions and compatible lengths. Banded searches split long candidate
lists into blocks of at most 256 targets per profile. With compatible
gap costs, batches of 33 to 64 targets use 8-bit arithmetic. Scores
reaching 255 are recomputed at higher precision. Frequent saturation
switches the remainder of that block to 16-bit batches. Saturated
16-bit batches are rescored with
32-bit arithmetic, also used for other models. Compatible targets left
over after batching can use a 32-column, 16-bit scan on AVX-512, with a
32-bit scalar retry if the score saturates. AVX2 builds without AVX-512
VBMI can score 16 compatible targets at a time using 16-bit arithmetic.
Saturated batches and other models use the eight-target 32-bit kernel.
Unsupported tails and baseline builds
use scalar scoring. Rebuild on the destination machine or use a baseline
build when moving between CPUs with different instruction sets.

The k-mer prefilter ranks candidates by ungapped extension on three
diagonals. AVX-512 VBMI and BW builds can score 64 targets together;
AVX2 builds without those instructions can score 32.
Shorter targets of similar length share a padded buffer of at most
132 KiB per worker. If that buffer is unavailable, the prefilter scores
those targets individually. Batching changes neither the candidate
limits nor the target-ID tie break.

During profile expansion, the center-star aligner retains two score rows
and the traceback directions. AVX-512 F, BW and VL builds can process
16 independent cells at once in full alignments of sequences at least
64 residues long. With VBMI, the aligner processes 32 cells at a time
using 16-bit scores and recomputes the full traceback in 32-bit
arithmetic if a score reaches either limit. Shorter or banded alignments
use the row-wise algorithm on every CPU. This does not replace the
phylogenetic stage's aligner.

### Optional Faster Leiden Build (Linux)

OrthoHMM streams indexed graphs into igraph in the original edge order.
For repeated runs on Linux CPython, a release build of the native Leiden
optimizer can further reduce clustering time. It uses the same Leiden
algorithm, weights, seed and iteration count. Skip this step to keep the
standard installation.

Run these commands in the activated virtual environment after installing
OrthoHMM. The build needs a C and C++ toolchain, Make, Python development
headers and internet access. The helper downloads checksum-pinned sources
for igraph 1.0.0, libleidenalg 0.12.0 and leidenalg 0.11.0, and builds a
local wheel without installing it. Use the wheel only on compatible systems.

```sh
python -m pip install 'cmake>=3.23,<4'
python scripts/build_leiden_wheel.py --jobs 4
python -m pip install --force-reinstall --no-deps dist/leiden/leidenalg-0.11.0-*.whl
python -m pip check
```

Use this wheel with Python igraph 1.0.0. To restore the standard package,
run `python -m pip install --force-reinstall --no-deps --only-binary=:all: leidenalg==0.11.0`.

## Run

Choose sequence-only inference or optional phylogenetic refinement in the same
application. Phylogenetics is never enabled automatically.

| Configuration | Accuracy profile | Phylogeny | Family-profile recruitment | External tree tools |
| --- | --- | --- | --- | --- |
| Standard sequence-only (default) | `standard` | `off` | No | None |
| High-sensitivity sequence-only | `high_sensitivity` | `off` | Yes | None |
| High sensitivity with phylogenetics | `high_sensitivity` | `reconcile` | Yes | MAFFT or FAMSA, and FastTree |

Sequence-only inference still produces orthogroups: HMM-based sequence search,
clustering, and refinement are retained. It omits gene-tree inference and
species-tree reconciliation, not clustering. The standard profile also omits
the additional family-profile recruitment used by high sensitivity.

Place one protein FASTA file per species in a directory. Accepted extensions
are `.fa`, `.faa`, `.fas`, `.fasta`, `.pep`, and `.prot`. Sequence identifiers
must be unique within each file. Create the output directory before running.

```sh
mkdir results
orthohmm proteomes/ -o results/ -c 8 --accuracy_profile standard --phylogeny off
```

Outputs include `orthohmm_orthogroups.txt`, per-group FASTA files, gene counts,
and working files. Input FASTA files are not modified. The command above uses
the defaults; both flags can be omitted. To increase search sensitivity without
building trees:

```sh
mkdir results-sensitive
orthohmm proteomes/ -o results-sensitive/ -c 8 \
  --accuracy_profile high_sensitivity --search_result_order canonical --phylogeny off
```

For reproducible hit order, use `--search_result_order canonical` on fresh
built-in high-sensitivity runs, with or without phylogeny. It collects
comparisons by query and target species, preserving the order within each
comparison. The default (`arrival`) follows worker completion order, which
can affect how tied hits are resolved. Omit this option when restarting a run.

Use `--metrics_json run.json` to record stage timings and resource use.
On Linux, the monitor samples resident memory (RSS) at stage boundaries
and after each 50 ms wait, including subprocesses launched by worker threads.
The peak is a sampled sum: shared pages can count more than once and brief
spikes can be missed. Sampling adds overhead and is off by default.

MCL clustering and legacy sequence search remain available when their external
programs are installed:

```sh
mkdir results-mcl results-phmmer
orthohmm proteomes/ -o results-mcl/ --clustering mcl --inflation_value 1.5
orthohmm proteomes/ -o results-phmmer/ --search_mode phmmer
```

## Optional Phylogeny

With `--phylogeny reconcile`, OrthoHMM infers a species tree from single-copy
families in the input proteomes unless you supply a tree. Install the
tree-parser dependency and provide MAFFT and FastTree on PATH.

```sh
python -m pip install '.[phylogeny]'
mkdir results-phylogeny
orthohmm proteomes/ -o results-phylogeny/ -c 8 \
  --accuracy_profile high_sensitivity --search_result_order canonical --phylogeny reconcile
```

To use a known rooted Newick tree, add `--species_tree species_tree.nwk`.
Leaf names must match proteome filenames without FASTA extensions. The
explicit modes `--species_tree_mode supplied` and `--species_tree_mode infer`
remain available to require a file or forbid one, respectively. Report the
tree source recorded in `orthohmm_phylogeny/provenance_manifest.json`.
Without `--phylogeny reconcile`, inference remains sequence-only.

MAFFT remains the default aligner. To evaluate FAMSA instead, install
FAMSA separately and pass `--aligner famsa` or a path to the `famsa`
executable. Each alignment uses one thread. This selection applies to both
species-tree markers and gene families. Switching aligners can change the
trees, orthogroups and ortholog pairs; it is not a result-preserving shortcut.

By default, each sequence-derived group is a separate candidate family
(`--phylogeny_candidates seed`). With high sensitivity, add
`--phylogeny_candidates satellite_v2` to provisionally join smaller groups
to larger ones before tree inference. An attachment survives reconciliation
only if a high-confidence ortholog pair connects the original groups.

Runtime depends on dataset size, family composition, and resources. In the
archived three-proteome comparison (6432 proteins, three repeats per
configuration), median elapsed time was 20.6 seconds for high-sensitivity
sequence-only inference and 41.4 seconds with inferred phylogenetic refinement.
These shared-host observations are not an isolated speedup or an equal-accuracy
comparison, and do not measure the standard profile. The exact configurations,
timing boundaries, and all attempts are preserved in the
[timing protocol](https://github.com/JLSteenwyk/orthohmm/blob/research-archive-20261029/manuscript/hmm_frontier_20261020/assets_speed/PROTOCOL.md).

Optional HMMER profile-control Python helpers require
`python -m pip install '.[hmmer]'` and the corresponding HMMER executables.
See the [advanced documentation](https://jlsteenwyk.com/orthohmm/advanced/)
and `orthohmm --help` for supported options and experimental-mode restrictions.

## Optional Family Recovery

Add `--family_recovery` to a fresh, canonical high-sensitivity run with
the built-in search, Leiden and default refinement. This is opt-in: it
changes predictions, costs an extra targeted HMM search, and is not
compatible with restarting from a checkpoint. No new tools are required.

```sh
mkdir recovered-seq recovered-phy
orthohmm proteomes/ -o recovered-seq/ -c 8 \
  --accuracy_profile high_sensitivity --search_result_order canonical --family_recovery
orthohmm proteomes/ -o recovered-phy/ -c 8 \
  --accuracy_profile high_sensitivity --search_result_order canonical --family_recovery \
  --phylogeny reconcile --species_tree_mode infer --species_tree_rooting min_variance \
  --phylogeny_candidates satellite_v2 --phylogeny_root_rule species_overlap \
  --phylogeny_pair_rule positive_paralogy
```

The second search looks for missing taxa in incomplete groups. Sequence-only
inference can also separate recurrent copies supported by reciprocal hits.
With phylogeny, the settings above are required. Reconciliation still uses
the inferred species tree. Joins between intact families are recorded in
`orthohmm_phylogeny/orthohmm_recovery.tsv`. The added cross-family pairs
carry medium confidence and HMM evidence, not a speciation event inferred
from a joint gene tree. The evidence supports the family join, not
necessarily each pair. Different lineages can retain different copies
after a duplication, so use the recovery table to distinguish these
calls from within-tree predictions.

## Development

```sh
python -m pip install . -r tests/requirements.txt
make kernels
make test
make test.coverage
```

The [test guide](tests/README.md) explains optional external tools, native
kernel preparation, and coverage. CI checks Linux/macOS, Python 3.10-3.13,
source installation, native CPU kernels, and built-wheel inference.

## Research Materials

The application branch does not include manuscripts, benchmark datasets,
analysis outputs, or historical reproduction workflows. Those materials and
their tests remain on
[research-archive-20261029](https://github.com/JLSteenwyk/orthohmm/tree/research-archive-20261029),
preserved at commit `ebfa635ca786796287c9ff2a3caba1c2618f016e`.
The repository's published history has not been rewritten. A normal clone also
checks out only the application, but downloads historical objects; the shallow
clone above avoids downloading that research history.

## Citation And License

Please cite the original method: Steenwyk et al. (2024), *OrthoHMM: Improved
Inference of Ortholog Groups using Hidden Markov Models*, bioRxiv,
[doi:10.1101/2024.12.07.627370](https://www.biorxiv.org/content/10.1101/2024.12.07.627370).
Machine-readable metadata is in [CITATION.cff](CITATION.cff). Report the exact
software revision and inference settings; a paper citation does not identify
a development configuration or establish superiority on arbitrary datasets.

OrthoHMM is distributed under the [MIT license](LICENSE.md).
