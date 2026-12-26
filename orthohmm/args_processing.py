import shutil
import logging
import multiprocessing
import os.path
import sys

# distutils.spawn was removed in Python 3.12; shutil.which is the
# standard-library replacement that's been available since Python 3.3.
find_executable = shutil.which

from .helpers import (
    StartStep,
    StopStep,
    SubstitutionMatrix,
)
from .files import fetch_fasta_files
from .accuracy import resolve_accuracy_profile, resolve_search_candidate_cap, validate_search_result_order, resolve_search_min_total_hits, validate_singleton_tie_policy
from .accuracy import resolve_search_candidate_policy, validate_family_recovery
from .search.sequence_weights import validate_profile_sequence_weighting
from .refinement import PHYLOGENY_CANDIDATE_REFINEMENT_PROFILES
from .phylogeny import (
    PhylogenyConfig,
    PhylogenyConfigurationError,
    validate_phylogeny_config,
)


logger = logging.getLogger(__name__)


def process_args(args) -> dict:
    """
    Process args from argparser and set defaults
    """
    from .search.profile_spans import validate_profile_alignment_policy

    # required argument
    fasta_directory = args.fasta_directory

    if not os.path.isdir(fasta_directory):
        logger.warning("Input directory does not exist")
        sys.exit()

    # assign optional arguments
    output_directory = args.output_directory or args.fasta_directory
    if not os.path.isdir(output_directory):
        logger.warning("Output directory does not exist")
        sys.exit()

    search_mode = getattr(args, "search_mode", None) or "builtin"

    # Only require phmmer when using phmmer search mode
    phmmer = None
    if search_mode == "phmmer":
        if args.phmmer:
            phmmer = args.phmmer
            if not shutil.which(phmmer):
                logger.warning(f"phmmer can't be found at {phmmer}.")
                sys.exit()
        else:
            if find_executable("phmmer"):
                phmmer = "phmmer"
            else:
                logger.warning("phmmer can't be found. Provide path with the -p argument or add path to PATH variable")
                sys.exit()
    else:
        # Built-in mode: phmmer path is optional
        if args.phmmer:
            phmmer = args.phmmer
        elif find_executable("phmmer"):
            phmmer = "phmmer"
        else:
            phmmer = "builtin"

    if args.cpu:
        cpu = int(args.cpu)
        if cpu < 1:
            logger.warning("CPU count must be at least 1.")
            sys.exit()
        if cpu > multiprocessing.cpu_count():
            logger.warning(f"{cpu} CPUs requested exceeds {multiprocessing.cpu_count()} CPUs available.")
            logger.warning(f"Changing CPUs to {multiprocessing.cpu_count()}.")
            cpu = multiprocessing.cpu_count()
    else:
        cpu = multiprocessing.cpu_count()

    single_copy_threshold = float(args.single_copy_threshold) if args.single_copy_threshold is not None else 0.5

    clustering = getattr(args, "clustering", None) or "leiden"
    cpm_resolution = getattr(args, "cpm_resolution", None)
    if cpm_resolution is None:
        cpm_resolution = "0.1"
    # Pass-through string. The library accepts a float or "auto"; we
    # validate/coerce here so downstream sees a clean value.
    if isinstance(cpm_resolution, str) and cpm_resolution.lower() != "auto":
        try:
            cpm_resolution = float(cpm_resolution)
        except ValueError:
            logger.warning(f"--cpm_resolution must be a float or 'auto', got {cpm_resolution!r}")
            sys.exit()

    # MCL is only required when the user explicitly opts into it. The default
    # `leiden` clustering uses Python igraph + leidenalg (pip-installed).
    if clustering == "mcl":
        if args.mcl:
            mcl = args.mcl
            if not shutil.which(mcl):
                logger.warning(f"mcl can't be found at {mcl}.")
                sys.exit()
        else:
            if find_executable("mcl"):
                mcl = "mcl"
            else:
                logger.warning("mcl can't be found. Provide path with the -m argument or add path to PATH variable")
                sys.exit()
    else:
        # Leiden mode: mcl is optional. Resolve it if available so legacy
        # callers passing --mcl still get a sensible value back.
        if args.mcl:
            mcl = args.mcl
        elif find_executable("mcl"):
            mcl = "mcl"
        else:
            mcl = "mcl"  # placeholder; never invoked in leiden mode

    inflation_value = args.inflation_value or 1.5
    refinement_profile = getattr(args, "refinement_profile", None) or "default"
    family_recovery = getattr(args, "family_recovery", False) is True
    accuracy_profile = getattr(args, "accuracy_profile", None) or "standard"
    search_cap_override = getattr(args, "search_max_candidates_per_query", None)
    try:
        profile_sequence_weighting = validate_profile_sequence_weighting(
            getattr(args, "profile_sequence_weighting", "none")
        )
        profile_alignment_policy = validate_profile_alignment_policy(getattr(args, "profile_alignment_policy", "off"))
        from .search.msa_center_star import validate_profile_projection_policy, validate_profile_projection_combination
        profile_projection_policy = validate_profile_projection_policy(getattr(args, "profile_projection_policy", "legacy"))
        if profile_projection_policy != "legacy" and (
            accuracy_profile != "high_sensitivity" or search_mode != "builtin" or args.start
        ):
            raise ValueError("Profile projection repair requires fresh built-in high_sensitivity inference")
        validate_profile_projection_combination(profile_projection_policy, profile_sequence_weighting, profile_alignment_policy)
        if profile_alignment_policy != "off" and (
            accuracy_profile != "high_sensitivity" or search_mode != "builtin" or args.start
        ):
            raise ValueError("Profile alignment guard requires fresh built-in high_sensitivity inference")
        if profile_alignment_policy != "off" and profile_sequence_weighting != "none":
            raise ValueError("Combined profile weighting and alignment guards require a separate experiment")
        if profile_sequence_weighting != "none" and (
            accuracy_profile != "high_sensitivity" or search_mode != "builtin" or args.start
        ):
            raise ValueError("Profile sequence weighting requires fresh built-in high_sensitivity inference")
        singleton_tie_policy = validate_singleton_tie_policy(getattr(args, "singleton_tie_policy", "first_hit"))
        if singleton_tie_policy != "first_hit" and (
            accuracy_profile != "high_sensitivity" or search_mode != "builtin" or args.start
        ):
            raise ValueError("Singleton tie deferral requires fresh built-in high_sensitivity inference")
        search_result_order = validate_search_result_order(getattr(args,"search_result_order","arrival"))
        if search_result_order!="arrival" and (
            accuracy_profile!="high_sensitivity" or search_mode!="builtin" or args.start
        ):
            raise ValueError("Canonical search result collection requires fresh built-in high_sensitivity inference")
    except ValueError as exc:
        logger.warning(str(exc))
        sys.exit(1)
    if search_cap_override is not None:
        try:
            search_cap_override = resolve_search_candidate_cap(
                resolve_accuracy_profile(accuracy_profile), search_cap_override
            )
            if search_mode != "builtin" or args.start:
                raise ValueError(
                    "--search_max_candidates_per_query requires fresh built-in search"
                )
        except ValueError as exc:
            logger.warning(str(exc))
            sys.exit(1)
    try:
        search_min_total_hits = resolve_search_min_total_hits(getattr(args, "search_min_total_hits", 4))
        if search_min_total_hits != 4 and (
            accuracy_profile != "high_sensitivity" or search_mode != "builtin" or args.start
            or resolve_search_candidate_cap(resolve_accuracy_profile(accuracy_profile), search_cap_override) <= 0
        ):
            raise ValueError("Nondefault shared-hit thresholds require fresh built-in high_sensitivity and a fixed positive cap")
        search_candidate_policy = resolve_search_candidate_policy(getattr(args, "search_candidate_policy", "single"),
            min_total_hits=search_min_total_hits,
            max_candidates_per_query=resolve_search_candidate_cap(resolve_accuracy_profile(accuracy_profile), search_cap_override))
        if search_candidate_policy != "single" and (
            accuracy_profile != "high_sensitivity" or search_mode != "builtin" or args.start
            or search_result_order != "canonical"
        ):
            raise ValueError("Protected union requires fresh built-in high_sensitivity with canonical result collection")
    except ValueError as exc:
        logger.warning(str(exc))
        sys.exit(1)
    if family_recovery and (accuracy_profile != "high_sensitivity" or clustering != "leiden"):
        logger.warning("--family_recovery requires --accuracy_profile high_sensitivity and Leiden.")
        sys.exit(1)
    if accuracy_profile == "high_sensitivity" and search_mode != "builtin":
        logger.warning("--accuracy_profile high_sensitivity requires --search_mode builtin.")
        sys.exit()
    if accuracy_profile == "high_sensitivity" and clustering != "leiden":
        logger.warning("--accuracy_profile high_sensitivity requires --clustering leiden.")
        sys.exit()
    if accuracy_profile == "high_sensitivity" and args.start:
        logger.warning("--accuracy_profile high_sensitivity cannot resume from --start search_res.")
        sys.exit()
    phylogeny_candidates = (
        getattr(args, "phylogeny_candidates", "seed") or "seed"
    )
    if phylogeny_candidates.startswith("satellite_") and accuracy_profile != "high_sensitivity":
        logger.warning(
            f"--phylogeny_candidates {phylogeny_candidates} requires "
            "--accuracy_profile high_sensitivity."
        )
        sys.exit()
    metrics_json = getattr(args, "metrics_json", None)
    threads_per_worker = int(getattr(args, "threads_per_worker", 8) or 8)
    if threads_per_worker < 1:
        logger.warning("--threads_per_worker must be at least 1.")
        sys.exit()

    phylogeny_config = PhylogenyConfig(
        mode=getattr(args, "phylogeny", "off") or "off",
        species_tree_mode=getattr(args, "species_tree_mode", None),
        species_tree=getattr(args, "species_tree", None),
        aligner=getattr(args, "aligner", "mafft") or "mafft",
        tree_builder=getattr(args, "tree_builder", "FastTree") or "FastTree",
        root_duplication_rule=(
            getattr(args, "phylogeny_root_rule", "supported_children")
            or "supported_children"
        ),
        pair_orthology_rule=(
            getattr(args, "phylogeny_pair_rule", "lca") or "lca"
        ),
        species_tree_rooting=(
            getattr(args, "species_tree_rooting", "midpoint") or "midpoint"
        ),
        satellite_membership_rule=(
            getattr(args, "satellite_membership_rule", "high_confidence_pair")
            or "high_confidence_pair"
        ),
        gene_tree_support_mode=getattr(args, "gene_tree_support_mode", "legacy") or "legacy",
    )
    try:
        if refinement_profile.lower() in PHYLOGENY_CANDIDATE_REFINEMENT_PROFILES and (
            accuracy_profile != "high_sensitivity" or phylogeny_config.mode != "reconcile"
            or phylogeny_candidates != "satellite_v2"
            or phylogeny_config.root_duplication_rule != "species_overlap"
            or phylogeny_config.pair_orthology_rule != "positive_paralogy"
        ):
            raise PhylogenyConfigurationError(
                ("phylogeny_components" if refinement_profile.lower() == "phylogeny_components"
                 else "phylogeny_deferred") + " refinement requires high_sensitivity accuracy, "
                "phylogeny reconcile, satellite_v2 candidates, species_overlap rooting, "
                "and positive_paralogy pair inference."
            )
        if refinement_profile.lower() == "phylogeny_components" and (
            args.start is not None or phylogeny_config.satellite_membership_rule != "high_confidence_pair"
            or phylogeny_config.species_tree_mode != "infer"
            or phylogeny_config.species_tree_rooting != "min_variance"
        ):
            raise PhylogenyConfigurationError(
                "phylogeny_components refinement requires fresh inference, high_confidence_pair "
                "satellite membership and an inferred min_variance species tree."
            )
        if phylogeny_config.satellite_membership_rule != "high_confidence_pair" and (
            phylogeny_config.mode != "reconcile" or phylogeny_candidates != "satellite_v2"
        ):
            raise PhylogenyConfigurationError(
                "Experimental satellite membership requires --phylogeny reconcile "
                "and --phylogeny_candidates satellite_v2."
            )
        if family_recovery:
            validate_family_recovery(
                accuracy_profile, search_result_order, refinement_profile, search_mode, args.start,
                phylogeny_candidates, phylogeny_config,
            )
        phylogeny_config = validate_phylogeny_config(
            phylogeny_config,
            fetch_fasta_files(fasta_directory),
        )
    except ValueError as exc:
        logger.warning(str(exc))
        sys.exit(1)

    start = StartStep(args.start) if args.start else None
    stop = StopStep(args.stop) if args.stop else None

    substitution_matrix = SubstitutionMatrix(args.substitution_matrix) if args.substitution_matrix else SubstitutionMatrix.blosum62

    evalue_threshold = args.evalue or 0.0001

    return dict(
        fasta_directory=fasta_directory,
        output_directory=output_directory,
        phmmer=phmmer,
        cpu=int(cpu),
        single_copy_threshold=single_copy_threshold,
        mcl=mcl,
        inflation_value=float(inflation_value),
        start=start,
        stop=stop,
        substitution_matrix=substitution_matrix,
        evalue_threshold=evalue_threshold,
        search_mode=search_mode,
        clustering=clustering,
        cpm_resolution=cpm_resolution,
        refinement_profile=refinement_profile,
        accuracy_profile=accuracy_profile,
        metrics_json=metrics_json,
        threads_per_worker=threads_per_worker,
        phylogeny=phylogeny_config.mode,
        species_tree_mode=phylogeny_config.species_tree_mode,
        species_tree=phylogeny_config.species_tree,
        aligner=phylogeny_config.aligner,
        tree_builder=phylogeny_config.tree_builder,
        phylogeny_root_rule=phylogeny_config.root_duplication_rule,
        phylogeny_pair_rule=phylogeny_config.pair_orthology_rule,
        phylogeny_candidates=phylogeny_candidates,
        species_tree_rooting=phylogeny_config.species_tree_rooting,
        satellite_membership_rule=phylogeny_config.satellite_membership_rule,
        gene_tree_support_mode=phylogeny_config.gene_tree_support_mode,
        **({"family_recovery": True} if family_recovery else {}),
        **({"search_result_order":search_result_order} if search_result_order!="arrival" else {}),
        **({"singleton_tie_policy": singleton_tie_policy} if singleton_tie_policy != "first_hit" else {}),
        **({"search_min_total_hits": search_min_total_hits} if search_min_total_hits != 4 else {}),
        **({"search_candidate_policy": search_candidate_policy} if search_candidate_policy != "single" else {}),
        **({"profile_sequence_weighting": profile_sequence_weighting} if profile_sequence_weighting != "none" else {}),
        **({"profile_alignment_policy": profile_alignment_policy} if profile_alignment_policy != "off" else {}),
        **({"profile_projection_policy": profile_projection_policy} if profile_projection_policy != "legacy" else {}),
        **({"search_max_candidates_per_query": search_cap_override}
           if search_cap_override is not None else {}),
    )
