import sys
import textwrap

from argparse import (
    ArgumentParser,
    SUPPRESS,
    RawDescriptionHelpFormatter,
)

from .helpers import (
    StartStep,
    StopStep,
    SubstitutionMatrix,
)
from .version import __version__
from .search.sequence_weights import PROFILE_SEQUENCE_WEIGHTING
from .search.msa_center_star import PROFILE_PROJECTION_POLICIES


def create_parser() -> ArgumentParser:
    # Console-script imports also run in spawned profile workers.
    from .search.profile_spans import PROFILE_ALIGNMENT_POLICIES

    parser = ArgumentParser(
        add_help=False,
        formatter_class=RawDescriptionHelpFormatter,
        usage=SUPPRESS,
        description=textwrap.dedent(
            f"""\
          ____       _   _           _    _ __  __ __  __ 
         / __ \     | | | |         | |  | |  \/  |  \/  |
        | |  | |_ __| |_| |__   ___ | |__| | \  / | \  / |
        | |  | | '__| __| '_ \ / _ \|  __  | |\/| | |\/| |
        | |__| | |  | |_| | | | (_) | |  | | |  | | |  | |
         \____/|_|   \__|_| |_|\___/|_|  |_|_|  |_|_|  |_|

        
        Version: {__version__}
        Citation: Steenwyk et al. YEAR, JOURNAL. doi: DOI
        LINK

        HMM-based inference of orthologous groups.

        Usage: orthohmm <input> [optional arguments]
        """  # noqa
        ),
    )

    # if no arguments are given, print help and exit
    if len(sys.argv) == 1:
        parser.print_help(sys.stderr)
        sys.exit()

    # required arguments
    required = parser.add_argument_group(
        "required argument",
        description=textwrap.dedent(
            """\
        <input_directory>                           Directory of FASTA files ending in
                                                    .fa, .faa, .fas, .fasta, .pep, or .prot
                                                    (must be the first argument)
        """
        ),
    )

    required.add_argument("fasta_directory", type=str, help=SUPPRESS)

    # optional arguments
    optional = parser.add_argument_group(
        "optional arguments",
        description=textwrap.dedent(
            """\
        -o, --output_directory <path>               output directory name 
                                                    (default: same directory as
                                                    directory of FASTA files)

        -p, --phmmer <path>                         path to phmmer from HMMER suite
                                                    (default: phmmer)

        -e, --evalue <float>                        e-value threshold to use for
                                                    phmmer search results
                                                    (default: 0.0001)
                                                    
        -x, --substitution_matrix <subs. matrix>    substitution matrix to use for
                                                    residue probabilities
                                                    (default: BLOSUM62)

        -c, --cpu <integer>                         number of parallel CPU workers
                                                    to use for multithreading
                                                    (default: auto detect)
        
        -s, --single_copy_threshold <float>         taxon occupancy threshold
                                                    for single-copy orthologs
                                                    (default: 0.5)
        
        -m, --mcl <path>                            path to mcl software
                                                    when using
                                                    --clustering mcl
                                                    (default: mcl)

        -i, --inflation_value <float>               mcl inflation parameter
                                                    (default: 1.5)
    
        --stop <prepare, infer, write>              options for stopping
                                                    an analysis at a specific
                                                    intermediate step

        --start <search_res>                        start analysis from
                                                    completed all-vs-all
                                                    search results

        --accuracy_profile <standard, high_sensitivity>
                                                    sequence inference profile
                                                    (default: standard)

        --phylogeny <off, reconcile>                optional gene-tree/species-tree
                                                    reconciliation; off keeps inference
                                                    sequence-only (default: off)

        --species_tree <path>                       use a rooted Newick tree instead
                                                    of inferring one

        --species_tree_mode <supplied, infer>       tree source (default: infer unless
                                                    --species_tree is provided)

        --aligner <command>                         mafft, famsa or protein aligner path
                                                    (default: mafft)
        --mafft_gene_strategy <strategy>             auto or retree2 for gene trees only
                                                    (default: auto)

        --tree_builder <command>                    protein tree-builder command or path
                                                    (default: FastTree)

        --phylogeny_root_rule <rule>                root-HOG duplication evidence rule
                                                    (default: supported_children)

        --phylogeny_pair_rule <rule>                pairwise orthology evidence rule
                                                    (default: lca)

        --phylogeny_candidates <seed, satellite_v1, satellite_v2> candidate-family expansion policy
        --satellite_membership_rule <high_confidence_pair, high_confidence_path> satellite support policy (path is experimental)
                                                    (default: seed)

        --species_tree_rooting <policy>              internally inferred tree rooting policy
                                                    (default: midpoint)

        --gene_tree_support_mode <mode>              gene-tree support transport: legacy or bipartition
                                                    (default: legacy)

        --search_result_order <arrival, canonical>   high-sensitivity hit collection order
                                                    (default: arrival)

        -------------------------------------
        | Detailed explanation of arguments | 
        -------------------------------------
        Input Directory (first argument)
            A directory that contains FASTA files of protein sequences that
            also have the extensions .fa, .faa, .fas, .fasta, .pep, or .prot.
            OrthoHMM will automatically identify files with these extensions
            and use them for analyses.
            
        Output Directory (-o, --output_directory)
            Output directory name to store OrthoHMM results. This directory
            should already exist. By default, results files will be written
            to the same directory as the input directory of FASTA files.

        Accuracy Profile (--accuracy_profile)
            standard uses built-in HMM-based sequence search, clustering,
            and refinement. high_sensitivity adds family-profile HMM
            recruitment at additional computational cost. Both profiles
            remain sequence-only unless --phylogeny reconcile is selected.

        Phylogeny (--phylogeny)
            off skips gene-tree inference and species-tree reconciliation;
            MAFFT, FastTree, and a species tree are not required.
            reconcile infers a species tree from single-copy families unless
            --species_tree supplies a rooted Newick tree. This stage requires
            the optional phylogeny dependencies and tree tools.

        Phmmer (-p, --phmmer) 
            Path to phmmer executable from HMMER suite. By default, phmmer
            is assumed to be in the PATH variable; in other words, phmmer
            can be evoked by typing `phmmer`.

        E-value Threshold (-e, --evalue)
            E-value threshold to use when filtering phmmer results. E-value
            thresholds are applied after searches are made. This is done so
            that users can change the e-value threshold if they are using
            the --start argument.

        Substitution Matrix (-x, --substitution_matrix)
            Residue alignment probabilities will be determined from the
            specified substitution matrix. Supported substitution matrices
            include: BLOSUM45, BLOSUM50, BLOSUM62, BLOSUM80, BLOSUM90,
            PAM30, PAM70, PAM120, PAM240, WAG, and LG. The default is
            BLOSUM62.

        CPU (-c, --cpu) 
            Number of CPU workers for multithreading during sequence search.
            This argument is used by phmmer during all-by-all comparisons.
            By default, the number of CPUs available will be auto-detected.
        
        Single-Copy Threshold (-s, --single_copy_threshold)
            Taxon occupancy threshold when identifying single-copy orthologs.
            By default, the threshold is 50% taxon occupancy, which is specified
            as a fraction - that is, 0.5.
        
        MCL (-m, --mcl)
            Path to mcl executable from MCL software. MCL is optional and
            only required when using --clustering mcl. By default, mcl is
            assumed to be in the PATH variable when that mode is selected.

        Inflation Value (-i, --inflation_value)
            MCL inflation parameter for clustering genes into orthologous groups.
            Lower values are more permissive resulting in larger orthogroups.
            Higher values are stricter resulting in smaller orthogroups.
            The default value is 1.5.
        
        Stop (--stop)
            Similar to other ortholog calling algorithms, different steps in the
            OrthoHMM workflow can be cpu or memory intensive. Thus, users may
            want to stop OrthoHMM at certain steps, to faciltiate more
            practical resource allocation. There are three choices for when to
            stop the analysis: prepare, infer, and write.
            - prepare: Stop after preparing input files for the all-by-all search
            - infer: Stop after inferring the orthogroups
            - write: Stop after writing sequence files for the orthogroups.
                    Currently, this is synonymous with not specifying a step
                    to stop the analysis at.

        Start (--start)
            Start analysis from a specific intermediate step. Currently, this
            can only be applied to the results from the all-by-all search.
            - search_res: Start analysis from all-by-all search results.
                          
        -------------------
        | OrthoHMM output | 
        -------------------
        All OrthoHMM outputs have the prefix `orthohmm` so that they are easy to find.

        orthohmm_gene_count.txt
            A gene count matrix per taxa for each orthogroup. Space delimited.
        
        orthohmm_orthogroups.txt
            Genes present in each orthogroup. Space delimited.
        
        orthohmm_single_copy_orthogroups.txt
            A single-column list of single-copy orthologs.
        
        orthohmm_orthogroups
            A directory of FASTA files wherein each file is an orthogroup.
        
        orthohmm_single_copy_orthogroups
            A directory of FASTA files wherein each file is a single-copy ortholog.
            Headers are modified to have taxon names come before the gene identifier.
            Taxon names are the file name excluding the extension. Taxon name and gene
            identifier are separated by a pipe symbol "|". This aims to help streamline
            phylogenomic workflows wherein sequences will be concatenated downstream
            based on taxon names.
        
        orthohmm_working_res
            Various intermediate results files that help OrthoHMM start analyses
            from an intermediate step in the analysis. This includes outputs
            from phmmer searches, initial edges inputted to MCL, and the 
            output from MCL clustering.
        """  # noqa
        ),
    )

    optional.add_argument(
        "-o",
        "--output_directory",
        help=SUPPRESS,
        metavar="output_directory"
    )

    substitution_matrix_choices = [matrix.value for matrix in SubstitutionMatrix]
    optional.add_argument(
        "-x",
        "--substitution_matrix",
        type=str,
        required=False,
        help=SUPPRESS,
        metavar="substitution_model",
        choices=substitution_matrix_choices,
    )

    optional.add_argument(
        "-e",
        "--evalue",
        type=float,
        required=False,
        help=SUPPRESS,
        metavar="e-value threshold",
    )

    optional.add_argument(
        "-s",
        "--single_copy_threshold",
        type=float,
        required=False,
        help=SUPPRESS,
        metavar="single_copy_threshold",
    )

    stop_choices = [step.value for step in StopStep]
    optional.add_argument(
        "--stop",
        type=str,
        required=False,
        help=SUPPRESS,
        metavar="stop step",
        choices=stop_choices
    )

    start_choices = [step.value for step in StartStep]
    optional.add_argument(
        "--start",
        type=str,
        required=False,
        help=SUPPRESS,
        metavar="start step",
        choices=start_choices
    )

    optional.add_argument(
        "-c",
        "--cpu",
        help=SUPPRESS,
        metavar="cpu"
    )

    optional.add_argument(
        "-p",
        "--phmmer",
        help=SUPPRESS,
        metavar="phmmer"
    )

    optional.add_argument(
        "-m",
        "--mcl",
        help=SUPPRESS,
        metavar="mcl"
    )

    optional.add_argument(
        "-i",
        "--inflation_value",
        type=float,
        required=False,
        help=SUPPRESS,
        metavar="inflation_value",
    )

    optional.add_argument(
        "--search_mode",
        type=str,
        required=False,
        choices=["builtin", "phmmer"],
        default="builtin",
        help=SUPPRESS,
        metavar="search_mode",
    )

    optional.add_argument(
        "--refinement_profile",
        type=str,
        required=False,
        default="default",
        choices=["default", "qfo", "phylogeny_deferred", "phylogeny_deferred_large", "phylogeny_deferred_medium", "phylogeny_components"],
        help=SUPPRESS,
        metavar="refinement_profile",
    )

    optional.add_argument(
        "--accuracy_profile",
        type=str,
        required=False,
        default="standard",
        choices=["standard", "high_sensitivity"],
        help=SUPPRESS,
        metavar="accuracy_profile",
    )

    optional.add_argument(
        "--search_max_candidates_per_query",
        type=int,
        default=None,
        help=SUPPRESS,
        metavar="search_max_candidates_per_query",
    )
    optional.add_argument("--search_min_total_hits", type=int, default=4, help=SUPPRESS)
    optional.add_argument("--search-candidate-policy", "--search_candidate_policy",
        choices=["single", "protected_union"], default="single", help=SUPPRESS)
    optional.add_argument("--profile-sequence-weighting", "--profile_sequence_weighting",
        choices=PROFILE_SEQUENCE_WEIGHTING, default="none", help=SUPPRESS)
    optional.add_argument("--profile-alignment-policy", "--profile_alignment_policy",
        choices=PROFILE_ALIGNMENT_POLICIES, default="off", help=SUPPRESS)
    optional.add_argument("--profile-projection-policy", "--profile_projection_policy",
        choices=PROFILE_PROJECTION_POLICIES, default="legacy", help=SUPPRESS)

    optional.add_argument(
        "--clustering",
        type=str,
        required=False,
        choices=["leiden", "mcl"],
        default="leiden",
        help=SUPPRESS,
        metavar="clustering",
    )

    optional.add_argument(
        "--cpm_resolution",
        type=str,
        required=False,
        default="0.1",
        help=SUPPRESS,
        metavar="cpm_resolution",
    )

    optional.add_argument(
        "--metrics_json",
        type=str,
        required=False,
        help=SUPPRESS,
        metavar="metrics_json",
    )

    optional.add_argument(
        "--threads_per_worker",
        type=int,
        required=False,
        default=8,
        help=SUPPRESS,
        metavar="threads_per_worker",
    )

    optional.add_argument(
        "--phylogeny",
        choices=["off", "reconcile"],
        default="off",
        help=SUPPRESS,
        metavar="phylogeny",
    )

    optional.add_argument(
        "--species_tree",
        help=SUPPRESS,
        metavar="species_tree",
    )

    optional.add_argument(
        "--species_tree_mode",
        choices=["supplied", "infer"],
        help=SUPPRESS,
        metavar="species_tree_mode",
    )

    optional.add_argument(
        "--aligner",
        default="mafft",
        help=SUPPRESS,
        metavar="aligner",
    )

    optional.add_argument(
        "--mafft_gene_strategy", choices=["auto", "retree2"], default="auto", help=SUPPRESS
    )

    optional.add_argument(
        "--tree_builder",
        default="FastTree",
        help=SUPPRESS,
        metavar="tree_builder",
    )

    optional.add_argument(
        "--phylogeny_root_rule",
        choices=[
            "supported_children", "confidence", "species_overlap", "mapped_event"
        ],
        default="supported_children",
        help=SUPPRESS,
        metavar="phylogeny_root_rule",
    )

    optional.add_argument(
        "--phylogeny_pair_rule",
        choices=["lca", "positive_paralogy"],
        default="lca",
        help=SUPPRESS,
        metavar="phylogeny_pair_rule",
    )

    optional.add_argument(
        "--phylogeny_candidates",
        choices=["seed", "satellite_v1", "satellite_v2"],
        default="seed",
        help=SUPPRESS,
        metavar="phylogeny_candidates",
    )

    optional.add_argument(
        "--satellite_membership_rule",
        choices=["high_confidence_pair", "high_confidence_path"],
        default="high_confidence_pair",
        help=SUPPRESS,
        metavar="satellite_membership_rule",
    )

    optional.add_argument(
        "--species_tree_rooting",
        choices=["midpoint", "min_variance"],
        default="midpoint",
        help=SUPPRESS,
        metavar="species_tree_rooting",
    )

    optional.add_argument(
        "--search_result_order", choices=["arrival","canonical"], default="arrival", help=SUPPRESS,
    )
    optional.add_argument(
        "--singleton_tie_policy", choices=["first_hit", "defer_ambiguous"], default="first_hit", help=SUPPRESS,
    )

    optional.add_argument(
        "--gene_tree_support_mode",
        choices=["legacy", "bipartition"],
        default="legacy",
        help=SUPPRESS,
        metavar="gene_tree_support_mode",
    )

    optional.add_argument(
        "-h",
        "--help",
        action="help",
        help=SUPPRESS,
    )

    optional.add_argument(
        "-v",
        "--version",
        action="version",
        version=f"orthohmm v{__version__}",
        help=SUPPRESS,
    )

    return parser
