Advanced Usage
==============

OrthoHMM output
---------------
All OrthoHMM outputs have the prefix *orthohmm* so that they are easy to find.

- orthohmm_gene_count.txt
	- A gene count matrix per taxa for each orthogroup.
- orthohmm_orthogroups.txt
	- Genes present in each orthogroup.
- orthohmm_single_copy_orthogroups.txt
	- A single-column list of single-copy orthologs.
- orthohmm_orthogroups
	- A directory of FASTA files wherein each file is an orthogroup.
- orthohmm_single_copy_orthogroups
	- A directory of FASTA files wherein each file is a single-copy ortholog.
	- Headers are modified to have taxon names come before the gene identifier.
	- Taxon names are the file name excluding the extension.
	- Taxon name and gene identifier are separated by a pipe symbol "|".
	- This aims to help streamline phylogenomic workflows wherein sequences will be concatenated downstream based on taxon names.
- orthohmm_working_res
	- A directory of intermediate files, such as all-by-all search results, network edges, and clusters inferred from network edges.

^^^^^

This remaining sections describe the various features and options of OrthoHMM.

- `Input Directory`_
- `Output Directory`_
- `Search Mode`_
- Phmmer_
- `E-value Threshold`_
- `Substitution Matrix`_
- CPU_
- `Single-Copy Threshold`_
- Clustering_
- `CPM Resolution`_
- `Family Recovery`_
- MCL_
- `Inflation Value`_
- `Stop`_
- `Start`_
- `All Options`_

Family Recovery
---------------

Use ``--family_recovery`` only on fresh runs with the built-in search,
Leiden, default refinement and ``--accuracy_profile high_sensitivity
--search_result_order canonical``. It is off by default.

Up to three representatives near the median protein length of a
multi-gene group search proteomes missing from that group. Reduced-alphabet
seeds nominate targets, but the built-in HMM scorer and significance
filter evaluate the nominations. Complementary families must have
disjoint taxon sets at every join. Sequence-only inference also checks
for distinct reciprocal cores shared across many taxa.

For phylogenetic refinement, use:

.. code-block:: shell

   mkdir recovered-phy
   orthohmm proteomes/ -o recovered-phy/ -c 8 \
     --accuracy_profile high_sensitivity --search_result_order canonical --family_recovery \
     --phylogeny reconcile --species_tree_mode infer --species_tree_rooting min_variance \
     --phylogeny_candidates satellite_v2 --phylogeny_root_rule species_overlap \
     --phylogeny_pair_rule positive_paralogy

Keep the default gene-tree support and high-confidence satellite rule.
With ``satellite_v2``, final pair predictions stay within the reported
root groups, even when the candidate search finds no satellite merges.
The reconciliation table retains the original gene-tree events. In the
provenance manifest, ``membership_reconciliation.ortholog_pairs_removed``
includes pairs excluded by root splits as well as satellite detachment.

For unrooted gene trees, midpoint rooting can change pair decisions only
when it preserves all leaves and the reconciled groups after satellite
filtering. A candidate split by reconciliation cannot be rejoined.
When two or more source families each have repeated copies in a species,
a complementary join needs additional support. A vote is a cross-source
best HMM hit for a query and target species, with the runner-up scoring
at most 85% as high. Require as many votes as taxa in the proposed parent,
or votes originating from at least half its taxa.
The source trees retain their own annotations. The recovery table
(``orthohmm_phylogeny/orthohmm_recovery.tsv``) maps intact sources to a
new parent labeled ``hmm_island`` or ``hmm_complement``.

The HMM evidence supports the join at the family level. Joining sources
of two and three genes adds all six cross-source pairs, even when only a
subset has direct HMM hits. These are medium-confidence predictions, not
speciation events inferred from a tree spanning both sources. Pairs
within a source still follow that source's tree. The provenance manifest
reports cross-source counts separately from the rooting decisions.

After an ancestral duplication, different lineages can lose different
copies. The remaining copies can then look complementary even though
they are paralogs. For analyses sensitive to this error, inspect the
source assignments in the recovery table. To identify cross-source
pairs, match genes assigned to the same recovery parent but different
sources. Confidence alone does not distinguish these pairs from other
medium-confidence calls.

For reproducible comparisons, keep the protein identifiers, FASTA
record order and species filenames fixed. Canonical search order does
not make results independent of these choices. Gene names can break
ties in representative selection and gene-tree rooting. The order of
aligned sequences supplied to FastTree can also affect the tree.

When ranking recovery hits, the same positive, non-self hit in the
same direction must have exactly the same score each time, even if
another target ranks higher. If scores disagree, recovery stops with
``Inconsistent score for repeated HMM hit``. Keep the run log and
inputs for diagnosis. This check does not compare opposite directions
or validate hits seen only once.

.. _`Input Directory`:

|

Input Directory
---------------
A directory that contains FASTA files of protein sequences that
also have the extensions .fa, .faa, .fas, .fasta, .pep, or .prot.
OrthoHMM will automatically identify files with these extensions
and use them for analyses. This directory must be the first argument.

.. code-block:: shell

	# specifying output directory
	orthohmm <path_to_directory_of_FASTA_files>

.. _`Output Directory`:

|

Output directory
----------------
Output directory name to store OrthoHMM results. This directory should already exist.
By default, results files will be written to the same directory as the input
directory of FASTA files. (-o, --output_directory)

.. code-block:: shell

	# specifying output directory
	orthohmm <path_to_directory_of_FASTA_files> -o <output_directory>

.. _`Search Mode`:

|

Search Mode
-----------
Selects which sequence search engine OrthoHMM uses for the all-vs-all
homology step. Two choices:

* ``builtin`` *(default)*: a built-in profile HMM + k-mer prefilter
  scorer. No external HMMER dependency. Faster on bacterial proteomes
  and the recommended path for large datasets.
* ``phmmer``: legacy path that shells out to the ``phmmer`` binary from
  the HMMER suite. Requires HMMER to be installed and reachable on
  ``PATH`` (or via ``-p``).

.. code-block:: shell

	# default — uses the built-in engine
	orthohmm <path_to_directory_of_FASTA_files>

	# opt into the legacy phmmer pipeline
	orthohmm <path_to_directory_of_FASTA_files> --search_mode phmmer

.. _Phmmer:

|

Phmmer
------
Path to phmmer executable from HMMER suite. Only consulted when
``--search_mode phmmer`` is set. By default, phmmer is assumed to be
in the PATH variable; in other words, phmmer can be evoked by typing
``phmmer``.

.. code-block:: shell

	# specify path to phmmer executable
	orthohmm <path_to_directory_of_FASTA_files> --search_mode phmmer -p /path/to/phmmer

.. _`E-value Threshold`:

|

E-value Threshold
-----------------
E-value threshold to use when filtering phmmer results. E-value
thresholds are applied after searches are made. This is done so
that users can change the e-value threshold if they are using
the --start argument. The default is 0.0001.

.. code-block:: shell

	# specify e-value threshold
	orthohmm <path_to_directory_of_FASTA_files> -e 0.0001

|

.. _`Substitution Matrix`:

Substitution Matrix
-------------------
Residue alignment probabilities will be determined from the
specified substitution matrix. Supported substitution matrices
include: BLOSUM45, BLOSUM50, BLOSUM62, BLOSUM80, BLOSUM90,
PAM30, PAM70, PAM120, PAM240, WAG, and LG. The default is BLOSUM62.

.. code-block:: shell

	# specify using the BLOSUM80 substitution matrix 
	orthohmm <path_to_directory_of_FASTA_files> -x BLOSUM80

|

.. _CPU:

CPU
---
Number of CPU workers for multithreading during sequence search.
This argument is used by phmmer during all-vs-all comparisons.
By default, the number of CPUs available will be auto-detected.

.. code-block:: shell

	# run orthohmm using 8 CPUs 
	orthohmm <path_to_directory_of_FASTA_files> -c 8

|

.. _`Single-Copy Threshold`:

Single-Copy Threshold
---------------------
Taxon occupancy threshold when identifying single-copy orthologs.
By default, the threshold is 50% taxon occupancy, which is specified
as a fraction - that is, 0.5.

.. code-block:: shell

	# specify single-copy threshold as a fraction 
	orthohmm <path_to_directory_of_FASTA_files> -s 0.5

|

.. _Clustering:

|

Clustering
----------
Selects which clustering algorithm groups RBNH edges into orthogroups.
Two choices:

* ``leiden`` *(default)*: Leiden community detection with the Constant Potts Model.
  Via ``igraph`` and ``leidenalg`` with native library code; no external
  clustering executable required. ``cpm_resolution=0.1`` is the development
  default, selected using development-exposed benchmarks, not an established
  optimum for arbitrary datasets. ``--cpm_resolution auto`` is an alternative
  adaptive setting, not a guarantee of cross-kingdom accuracy.
* ``mcl``: Markov Cluster algorithm with inflation=1.5, via the external
  ``mcl`` binary. Available as a conservative robustness option.

.. code-block:: shell

	# default — Leiden CPM at resolution 0.1
	orthohmm <path_to_directory_of_FASTA_files>

	# Leiden with auto-tuned CPM resolution
	orthohmm <path_to_directory_of_FASTA_files> --clustering leiden --cpm_resolution auto

.. _`CPM Resolution`:

|

CPM Resolution
--------------
Resolution parameter for Leiden CPM clustering. Lower values produce
larger, more permissive orthogroups; higher values produce smaller,
stricter ones. The development default is ``0.1``. Dataset-specific tuning
must be distinguished from independent validation.

.. code-block:: shell

	# tighter clustering
	orthohmm <path_to_directory_of_FASTA_files> --cpm_resolution 0.3

.. _MCL:

|

MCL
---
Path to mcl executable. Only consulted when ``--clustering mcl`` is set.
By default, mcl is assumed to be in the PATH variable; in other words,
mcl can be evoked by typing ``mcl``.

.. code-block:: shell

	# specify path to mcl executable 
	orthohmm <path_to_directory_of_FASTA_files> -m /path/to/mcl

|


.. _`Inflation Value`:

Inflation Value
---------------
MCL inflation parameter for clustering genes into orthologous groups.
Lower values are more permissive resulting in larger orthogroups.
Higher values are stricter resulting in smaller orthogroups.
The default value is 1.5.

.. code-block:: shell

	# use an inflation value of 1.5 during mcl clustering 
	orthohmm <path_to_directory_of_FASTA_files> -i 1.5

|


.. _Stop:

Stop
----
Similar to other ortholog calling algorithms, different steps in the
OrthoHMM workflow can be cpu or memory intensive. Thus, users may
want to stop OrthoHMM at certain steps, to faciltiate more
practical resource allocation. There are three choices for when to
stop the analysis: prepare, infer, and write.

* prepare: Stop after preparing input files for the all-by-all search
* infer: Stop after inferring the orthogroups
* write: Stop after writing sequence files for the orthogroups. Currently, this is synonymous with not specifying a step to stop the analysis at.

.. code-block:: shell

	# stop orthohmm after preparing the all-by-all search commands 
	orthohmm <path_to_directory_of_FASTA_files> --stop prepare

|

.. _Start:

Start
-----
Start analysis from a specific intermediate step. Currently, this
can only be applied to the results from the all-by-all search.

* search_res: Start analysis from all-by-all search results.

.. code-block:: shell

	# start orthohmm from after the all-by-all searches are complete
	orthohmm <path_to_directory_of_FASTA_files> --start search_res

|


.. _`All Options`:

All options
-----------


+------------------------------+--------------------------------------------------------------------------------+
| Option                       | Usage and meaning                                                              |
+==============================+================================================================================+
| -h/\-\-help                  | Print help message                                                             |
+------------------------------+--------------------------------------------------------------------------------+
| -v/\-\-version               | Print software version                                                         |
+------------------------------+--------------------------------------------------------------------------------+
| -o/\-\-output_directory      | Output directory name. Default: same directory as directory of FASTA files     |
+------------------------------+--------------------------------------------------------------------------------+
| -p/\-\-phhmer                | Path to phmmer from HMMER suite. Default: phmmer                               |
+------------------------------+--------------------------------------------------------------------------------+
| \-\-search_mode              | Search engine: ``builtin`` (default) or ``phmmer``                             |
+------------------------------+--------------------------------------------------------------------------------+
| \-\-clustering               | Clustering algorithm: ``leiden`` (default) or ``mcl``                          |
+------------------------------+--------------------------------------------------------------------------------+
| \-\-cpm_resolution           | Leiden CPM resolution: float or ``auto``. Default: 0.1                         |
+------------------------------+--------------------------------------------------------------------------------+
| -x/\-\-substitution_matrix   | Specify substitution matrix to use for generating the HMMs. Default: BLOSUM62  |
+------------------------------+--------------------------------------------------------------------------------+
| -c/\-\-cpu                   | Number of parallel CPU workers to use for multithreading. Default: auto detect |
+------------------------------+--------------------------------------------------------------------------------+
| -s/\-\-single_copy_threshold | Taxon occupancy threshold for single-copy orthologs. Default 0.5               |
+------------------------------+--------------------------------------------------------------------------------+
| -m/\-\-mcl                   | Path to mcl software. Default: mcl                                             |
+------------------------------+--------------------------------------------------------------------------------+
| -i/\-\-inflation_value       | MCL inflation parameter. Default: 1.5                                          |
+------------------------------+--------------------------------------------------------------------------------+
| \-\-stop                     | Stop OrthoHMM run at a specific step. Default: None                            |
+------------------------------+--------------------------------------------------------------------------------+
| \-\-start                    | Start OrthoHMM run at a specific step. Default: None                           |
+------------------------------+--------------------------------------------------------------------------------+
