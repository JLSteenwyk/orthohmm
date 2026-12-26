#!/usr/bin/env python

import json
import logging
import os
import sys
import time
from typing import Union

import numpy as np

from .accuracy import (
    build_rbnh_edges,
    build_singleton_assignment_edges,
    combine_edges,
    read_index_clusters,
    resolve_accuracy_profile,
    resolve_search_candidate_cap,
    resolve_search_candidate_policy,
    resolve_search_min_total_hits,
    validate_family_recovery,
    validate_search_result_order,
    validate_singleton_tie_policy,
    write_accuracy_checkpoint,
)
from .args_processing import process_args
from .externals import (
    execute_leiden,
    execute_mcl,
    execute_phmmer_search,
)
from .files import fetch_fasta_files
from .helpers import (
    determine_edge_thresholds,
    determine_network_edges,
    generate_orthogroup_clusters_file,
    generate_orthogroup_files,
    generate_phmmer_cmds,
    get_sequence_lengths,
    IndexedEdges,
    StartStep,
    StopStep,
    SubstitutionMatrix,
    write_indexed_edges,
)
from .parser import create_parser
from .metrics import PipelineMetrics
from .refinement import (
    PHYLOGENY_DEFERRED_PROFILES,
    PHYLOGENY_CANDIDATE_REFINEMENT_PROFILES,
    DEFAULT_PANEL_COPY_COMPONENT_MIN_EDGE_WEIGHT,
    DEFAULT_COPY_SPLIT_MIN_DATASET_SPECIES,
    merge_supported_satellite_candidate_clusters,
    resolve_refinement_profile,
    refine_cluster_indices,
)
from .writer import (
    write_user_args,
    write_output_stats
)

logger = logging.getLogger(__name__)


def _expand_phylogeny_candidates(
    output_directory,
    gene_names,
    gene_to_species,
    accuracy_hits,
    profile="satellite_v1",
):
    """Apply a frozen satellite profile and record seed provenance."""

    profiles = {
        "satellite_v1": {
            "max_component_genes": 500,
            "max_satellite_genes": 8,
            "max_satellite_to_anchor_ratio": 0.75,
            "min_margin": 1.5,
            "iteration_margin_increment": 0.0,
            "max_satellites_per_anchor": 2,
            "max_species_overlap_fraction": 1.0,
            "min_avg_score": 0.0,
            "min_max_score": 0.0,
            "min_coverage": 0.5,
            "min_norm": 0.02,
            "max_iterations": 1,
        },
        "satellite_v2": {
            "max_component_genes": 500,
            "max_satellite_genes": 12,
            "max_satellite_to_anchor_ratio": 0.75,
            "min_margin": 1.5,
            "iteration_margin_increment": 0.5,
            "max_satellites_per_anchor": 4,
            "max_species_overlap_fraction": 1.0,
            "min_avg_score": 0.0,
            "min_max_score": 0.0,
            "min_coverage": 0.5,
            "min_norm": 0.03,
            "max_iterations": 2,
        },
    }
    if profile not in profiles:
        raise ValueError(f"Unsupported phylogeny candidate profile: {profile}")
    parameters = profiles[profile]

    cluster_path = os.path.join(
        output_directory,
        "orthohmm_working_res",
        "orthohmm_edges_clustered.txt",
    )
    seed_clusters = read_index_clusters(cluster_path, gene_names)
    gene_to_seed = np.full(len(gene_names), -1, dtype=np.int32)
    for seed_id, cluster in enumerate(seed_clusters):
        gene_to_seed[np.asarray(cluster, dtype=np.int64)] = seed_id
    merge_trace = [] if profile == "satellite_v2" else None
    candidates, merges, relations, iterations = (
        merge_supported_satellite_candidate_clusters(
            seed_clusters,
            *accuracy_hits,
            gene_to_species,
            merge_trace=merge_trace,
            **parameters,
        )
    )
    temporary = cluster_path + ".candidates.tmp"
    candidate_checkpoint = os.path.join(
        output_directory,
        "orthohmm_working_res",
        "phylogeny_candidate_superfamilies.txt",
    )
    candidate_checkpoint_temporary = candidate_checkpoint + ".tmp"
    sidecar = os.path.join(
        output_directory,
        "orthohmm_working_res",
        "phylogeny_candidate_seeds.tsv",
    )
    sidecar_temporary = sidecar + ".tmp"
    with (
        open(temporary, "w") as handle,
        open(candidate_checkpoint_temporary, "w") as candidate_handle,
        open(sidecar_temporary, "w") as seed_handle,
    ):
        seed_handle.write("candidate_family\tseed_families\n")
        for candidate_id, cluster in enumerate(candidates):
            genes = sorted(gene_names[gene] for gene in cluster)
            candidate_line = " ".join(genes) + "\n"
            handle.write(candidate_line)
            candidate_handle.write(candidate_line)
            seed_ids = sorted({int(gene_to_seed[gene]) for gene in cluster})
            seed_handle.write(
                f"Family{candidate_id:07d}\t"
                + ",".join(f"Seed{seed_id:07d}" for seed_id in seed_ids)
                + "\n"
            )
    os.replace(temporary, cluster_path)
    os.replace(candidate_checkpoint_temporary, candidate_checkpoint)
    os.replace(sidecar_temporary, sidecar)
    result = {
        "profile": profile,
        "parameters": parameters,
        "seed_families": len(seed_clusters),
        "candidate_families": len(candidates),
        "merges": merges,
        "directed_relations": relations,
        "iterations": iterations,
        "candidate_checkpoint": os.path.abspath(candidate_checkpoint),
        "seed_sidecar": os.path.abspath(sidecar),
    }
    if merge_trace is not None:
        named_trace = []
        for record in merge_trace:
            named_record = dict(record)
            for field in ("source_genes", "target_genes"):
                named_record[field] = tuple(
                    gene_names[int(gene)] for gene in record[field]
                )
            named_trace.append(named_record)
        trace_path = os.path.join(
            output_directory,
            "orthohmm_working_res",
            "phylogeny_candidate_merges.json",
        )
        trace_temporary = trace_path + ".tmp"
        with open(trace_temporary, "w") as handle:
            json.dump(named_trace, handle, indent=2, sort_keys=True)
            handle.write("\n")
        os.replace(trace_temporary, trace_path)
        result["membership_policy"] = "high_confidence_pair"
        result["merge_trace_sidecar"] = os.path.abspath(trace_path)
        result["_membership_constraints"] = named_trace
    return result


def _collect_search_hit_arrays(search_results, evalue_threshold, gene_to_id, *, result_order="arrival"):
    from .search.engine import IndexedSearchResults

    validate_search_result_order(result_order)
    if isinstance(search_results, IndexedSearchResults):
        query_chunks = []
        target_chunks = []
        score_chunks = []
        species_global_ids = {
            species: np.fromiter(
                (gene_to_id[gene] for gene in names),
                dtype=np.int32,
                count=len(names),
            )
            for species, names in search_results.species_ids.items()
        }
        items = search_results.items()
        if result_order=="canonical":
            items = sorted(items,key=lambda item:item[0])
        for (query_species, target_species), result in items:
            mask = result.evalues < evalue_threshold
            if not mask.any():
                continue
            query_chunks.append(
                species_global_ids[query_species][result.query_indices[mask]]
            )
            target_chunks.append(
                species_global_ids[target_species][result.target_indices[mask]]
            )
            score_chunks.append(result.scores[mask])
        if not query_chunks:
            return (
                np.empty(0, dtype=np.int32),
                np.empty(0, dtype=np.int32),
                np.empty(0, dtype=np.float64),
            )
        return (
            np.concatenate(query_chunks),
            np.concatenate(target_chunks),
            np.concatenate(score_chunks),
        )

    if result_order!="arrival":
        raise ValueError("Canonical collection requires indexed built-in search results")
    hit_queries = []
    hit_targets = []
    hit_scores = []
    for result in search_results.values():
        for query, target, evalue, score in zip(
            result.query_names,
            result.target_names,
            result.evalues,
            result.scores,
        ):
            if evalue < evalue_threshold:
                query_id = gene_to_id.get(str(query))
                target_id = gene_to_id.get(str(target))
                if query_id is None or target_id is None:
                    continue
                hit_queries.append(query_id)
                hit_targets.append(target_id)
                hit_scores.append(float(score))
    return hit_queries, hit_targets, hit_scores


def _collect_edge_arrays(edges, gene_to_id):
    if isinstance(edges, IndexedEdges):
        return edges.sources, edges.targets, edges.weights

    edge_queries = []
    edge_targets = []
    edge_scores = []
    for edge, score in edges.items():
        if len(edge) != 2:
            continue
        gene_a, gene_b = tuple(edge)
        gene_a_id = gene_to_id.get(str(gene_a))
        gene_b_id = gene_to_id.get(str(gene_b))
        if gene_a_id is None or gene_b_id is None:
            continue
        edge_queries.append(gene_a_id)
        edge_targets.append(gene_b_id)
        edge_scores.append(float(score))
    return edge_queries, edge_targets, edge_scores


def _refine_cluster_file(output_directory, gene_lengths, search_results, edges,
                         evalue_threshold, refinement_profile="default", search_result_order="arrival", **kwargs):
    validate_search_result_order(search_result_order)
    if search_results is None:
        return {}

    started = time.perf_counter()

    cluster_path = f"{output_directory}/orthohmm_working_res/orthohmm_edges_clustered.txt"
    gene_names = [str(row["name"]) for row in gene_lengths]
    gene_to_id = {gene: idx for idx, gene in enumerate(gene_names)}
    species_to_id = {}
    gene_to_species = []
    for row in gene_lengths:
        species = str(row["spp"])
        species_to_id.setdefault(species, len(species_to_id))
        gene_to_species.append(species_to_id[species])
    broad_copy_only = (
        len(species_to_id) >= DEFAULT_COPY_SPLIT_MIN_DATASET_SPECIES
    )

    clusters = []
    with open(cluster_path, "r") as handle:
        for line in handle:
            genes = line.strip().split()
            if genes:
                cluster_ids = [
                    gene_to_id[gene]
                    for gene in genes
                    if gene in gene_to_id
                ]
                if cluster_ids:
                    clusters.append(cluster_ids)
    setup_finished = time.perf_counter()

    if broad_copy_only:
        hit_queries = []
        hit_targets = []
        hit_scores = []
        edge_queries, edge_targets, edge_scores = _collect_edge_arrays(
            edges,
            gene_to_id,
        )
    else:
        hit_queries, hit_targets, hit_scores = _collect_search_hit_arrays(
            search_results,
            evalue_threshold,
            gene_to_id,
            **({"result_order":search_result_order} if search_result_order!="arrival" else {}),
        )
        edge_queries, edge_targets, edge_scores = _collect_edge_arrays(edges, gene_to_id)
    collection_finished = time.perf_counter()
    refinement_kwargs = resolve_refinement_profile(refinement_profile)
    refinement_kwargs.update(kwargs)
    refined = refine_cluster_indices(
        clusters,
        hit_queries,
        hit_targets,
        hit_scores,
        edge_queries,
        edge_targets,
        gene_to_species,
        rbnh_scores=edge_scores,
        **refinement_kwargs,
    )
    refinement_finished = time.perf_counter()

    with open(cluster_path, "w") as handle:
        for cluster in refined:
            if cluster:
                handle.write(" ".join(sorted(gene_names[i] for i in cluster)) + "\n")
    write_finished = time.perf_counter()
    return {
        "setup_and_cluster_read": round(setup_finished - started, 6),
        "hit_and_edge_collection": round(
            collection_finished - setup_finished, 6
        ),
        "numeric_refinement": round(
            refinement_finished - collection_finished, 6
        ),
        "cluster_write": round(write_finished - refinement_finished, 6),
    }


def execute(
    fasta_directory: str,
    output_directory: str,
    phmmer: str,
    cpu: int,
    single_copy_threshold: float,
    mcl: str,
    inflation_value: float,
    start: Union[StartStep, None],
    stop: Union[StopStep, None],
    substitution_matrix: SubstitutionMatrix,
    evalue_threshold: float,
    search_mode: str = "builtin",
    clustering: str = "leiden",
    cpm_resolution=0.1,
    refinement_profile: str = "default",
    accuracy_profile: str = "standard",
    **kwargs,
) -> None:
    metrics_json = kwargs.pop("metrics_json", None)
    threads_per_worker = kwargs.pop("threads_per_worker", 8)
    with PipelineMetrics(metrics_json) as metrics:
        return _execute(
            fasta_directory=fasta_directory,
            output_directory=output_directory,
            phmmer=phmmer,
            cpu=cpu,
            single_copy_threshold=single_copy_threshold,
            mcl=mcl,
            inflation_value=inflation_value,
            start=start,
            stop=stop,
            substitution_matrix=substitution_matrix,
            evalue_threshold=evalue_threshold,
            search_mode=search_mode,
            clustering=clustering,
            cpm_resolution=cpm_resolution,
            refinement_profile=refinement_profile,
            accuracy_profile=accuracy_profile,
            metrics=metrics,
            threads_per_worker=threads_per_worker,
            **kwargs,
        )


def _execute(
    fasta_directory: str,
    output_directory: str,
    phmmer: str,
    cpu: int,
    single_copy_threshold: float,
    mcl: str,
    inflation_value: float,
    start: Union[StartStep, None],
    stop: Union[StopStep, None],
    substitution_matrix: SubstitutionMatrix,
    evalue_threshold: float,
    search_mode: str,
    clustering: str,
    cpm_resolution,
    refinement_profile: str,
    accuracy_profile: str,
    metrics: PipelineMetrics,
    threads_per_worker: int,
    **kwargs,
) -> None:
    # for reporting runtime duration to user
    start_time = time.time()

    # make working dir
    working_dir = f"{output_directory}/orthohmm_working_res/"
    os.makedirs(working_dir, exist_ok=True)

    files = fetch_fasta_files(fasta_directory)
    phylogeny = kwargs.pop("phylogeny", "off")
    species_tree = kwargs.pop("species_tree", None)
    aligner = kwargs.pop("aligner", "mafft")
    tree_builder = kwargs.pop("tree_builder", "FastTree")
    phylogeny_root_rule = kwargs.pop(
        "phylogeny_root_rule", "supported_children"
    )
    phylogeny_pair_rule = kwargs.pop("phylogeny_pair_rule", "lca")
    phylogeny_candidates = kwargs.pop("phylogeny_candidates", "seed")
    species_tree_rooting = kwargs.pop("species_tree_rooting", "midpoint")
    gene_tree_support_mode = kwargs.pop("gene_tree_support_mode", "legacy")
    from .phylogeny import PhylogenyConfig, validate_gene_tree_support_mode
    validate_gene_tree_support_mode(gene_tree_support_mode)
    if gene_tree_support_mode != "legacy" and phylogeny != "reconcile":
        raise ValueError("Gene-tree support mapping requires phylogeny reconcile")
    satellite_membership_rule = kwargs.pop(
        "satellite_membership_rule", "high_confidence_pair"
    )
    phylogeny_config = PhylogenyConfig(
        mode=phylogeny,
        species_tree_mode=kwargs.pop("species_tree_mode", None),
        species_tree=species_tree,
        aligner=aligner,
        tree_builder=tree_builder,
        root_duplication_rule=phylogeny_root_rule,
        pair_orthology_rule=phylogeny_pair_rule,
        species_tree_rooting=species_tree_rooting,
        gene_tree_support_mode=gene_tree_support_mode,
        satellite_membership_rule=satellite_membership_rule,
    )
    if satellite_membership_rule != "high_confidence_pair" and (
        phylogeny != "reconcile" or phylogeny_candidates != "satellite_v2"
    ):
        raise ValueError(
            "Experimental satellite membership requires phylogeny reconcile "
            "and satellite_v2 candidates"
        )
    accuracy_config = resolve_accuracy_profile(accuracy_profile)
    from .search.sequence_weights import validate_profile_sequence_weighting
    profile_sequence_weighting = validate_profile_sequence_weighting(
        kwargs.pop("profile_sequence_weighting", "none")
    )
    from .search.profile_spans import validate_profile_alignment_policy
    profile_alignment_policy = validate_profile_alignment_policy(kwargs.pop("profile_alignment_policy", "off"))
    from .search.msa_center_star import validate_profile_projection_policy, validate_profile_projection_combination
    profile_projection_policy = validate_profile_projection_policy(kwargs.pop("profile_projection_policy", "legacy"))
    if profile_projection_policy != "legacy" and (
        accuracy_config.name != "high_sensitivity" or search_mode != "builtin" or start is not None
    ):
        raise ValueError("Profile projection repair requires fresh built-in high_sensitivity inference")
    validate_profile_projection_combination(profile_projection_policy, profile_sequence_weighting, profile_alignment_policy)
    if profile_alignment_policy != "off" and (
        accuracy_config.name != "high_sensitivity" or search_mode != "builtin" or start is not None
    ):
        raise ValueError("Profile alignment guard requires fresh built-in high_sensitivity inference")
    if profile_alignment_policy != "off" and profile_sequence_weighting != "none":
        raise ValueError("Combined profile weighting and alignment guards require a separate experiment")
    if profile_sequence_weighting != "none" and (
        accuracy_config.name != "high_sensitivity" or search_mode != "builtin" or start is not None
    ):
        raise ValueError("Profile sequence weighting requires fresh built-in high_sensitivity inference")
    singleton_tie_policy = validate_singleton_tie_policy(kwargs.pop("singleton_tie_policy", "first_hit"))
    if singleton_tie_policy != "first_hit" and (
        accuracy_config.name != "high_sensitivity" or search_mode != "builtin" or start is not None
    ):
        raise ValueError("Singleton tie deferral requires fresh built-in high_sensitivity inference")
    search_result_order = validate_search_result_order(kwargs.pop("search_result_order","arrival"))
    family_recovery = kwargs.pop("family_recovery", False)
    if family_recovery:
        validate_family_recovery(
            accuracy_config.name, search_result_order, refinement_profile,
            search_mode, start, phylogeny_candidates, phylogeny_config,
        )
        metrics.add_metadata(family_recovery=True)
    if search_result_order!="arrival" and (
        accuracy_config.name!="high_sensitivity" or search_mode!="builtin" or start is not None
    ):
        raise ValueError("Canonical search result collection requires fresh built-in high_sensitivity inference")
    deferred_copy_splitting = (
        isinstance(refinement_profile, str) and refinement_profile.lower() in PHYLOGENY_DEFERRED_PROFILES
    )
    component_copy_splitting = (
        isinstance(refinement_profile, str) and refinement_profile.lower() == "phylogeny_components"
    )
    guarded_candidate_refinement = (
        isinstance(refinement_profile, str) and refinement_profile.lower() in PHYLOGENY_CANDIDATE_REFINEMENT_PROFILES
    )
    if guarded_candidate_refinement and (
        accuracy_config.name != "high_sensitivity" or phylogeny != "reconcile"
        or phylogeny_candidates != "satellite_v2" or phylogeny_root_rule != "species_overlap"
        or phylogeny_pair_rule != "positive_paralogy" or start is not None
    ):
        raise ValueError(
            ("phylogeny_components" if component_copy_splitting else "phylogeny_deferred")
            + " refinement requires fresh high_sensitivity accuracy, "
            "phylogeny reconcile, satellite_v2 candidates, species_overlap rooting, "
            "and positive_paralogy pair inference"
        )
    if component_copy_splitting and (
        satellite_membership_rule != "high_confidence_pair" or phylogeny_config.species_tree_mode != "infer"
        or species_tree_rooting != "min_variance"
    ):
        raise ValueError(
            "phylogeny_components refinement requires high_confidence_pair satellite membership "
            "and an inferred min_variance species tree"
        )
    search_cap_override = kwargs.pop("search_max_candidates_per_query", None)
    search_candidate_cap = resolve_search_candidate_cap(
        accuracy_config, search_cap_override
    )
    search_min_total_hits = resolve_search_min_total_hits(kwargs.pop("search_min_total_hits", 4))
    if search_min_total_hits != 4 and (
        accuracy_config.name != "high_sensitivity" or search_mode != "builtin" or start is not None
        or search_candidate_cap <= 0
    ):
        raise ValueError("Nondefault shared-hit thresholds require fresh built-in high_sensitivity and a fixed positive cap")
    search_candidate_policy = resolve_search_candidate_policy(kwargs.pop("search_candidate_policy", "single"),
        min_total_hits=search_min_total_hits, max_candidates_per_query=search_candidate_cap)
    if search_candidate_policy != "single" and (
        accuracy_config.name != "high_sensitivity" or search_mode != "builtin" or start is not None
        or search_result_order != "canonical"
    ):
        raise ValueError("Protected union requires fresh built-in high_sensitivity with canonical result collection")
    if search_cap_override is not None and (
        search_mode != "builtin" or start is not None
    ):
        raise ValueError(
            "search_max_candidates_per_query requires fresh built-in search"
        )
    if accuracy_config.multipass_graph and (
        search_mode != "builtin" or clustering != "leiden"
    ):
        raise ValueError(
            "high_sensitivity accuracy requires built-in search and Leiden clustering"
        )
    metrics.add_metadata(
        fasta_directory=os.path.abspath(fasta_directory),
        output_directory=os.path.abspath(output_directory),
        search_mode=search_mode,
        clustering=clustering,
        cpm_resolution=cpm_resolution,
        substitution_matrix=substitution_matrix.value,
        evalue_threshold=evalue_threshold,
        accuracy_profile=accuracy_config.name,
        search_kmer_k=accuracy_config.kmer_k,
        search_max_candidates_per_query=search_candidate_cap,
        search_min_total_hits=search_min_total_hits,
        search_candidate_policy=search_candidate_policy,
        search_result_order=search_result_order,
        singleton_tie_policy=singleton_tie_policy,
        profile_sequence_weighting=profile_sequence_weighting,
        profile_alignment_policy=profile_alignment_policy,
        profile_projection_policy=profile_projection_policy,
        leiden_seed=accuracy_config.leiden_seed,
        cpu_budget=cpu,
    )
    metrics.add_counts(species=len(files), species_pairs=len(files) ** 2)
    if deferred_copy_splitting:
        deferred_parameters = resolve_refinement_profile(refinement_profile)
        metrics.add_metadata(
            refinement_profile=refinement_profile.lower(),
            defer_copy_split_max_size=deferred_parameters["defer_copy_split_max_size"],
            defer_copy_split_scope=deferred_parameters.get("defer_copy_split_scope", "both"),
        )
    if component_copy_splitting:
        component_parameters = resolve_refinement_profile(refinement_profile)
        metrics.add_metadata(
            refinement_profile=refinement_profile.lower(),
            retain_large_copy_components_max_size=component_parameters["retain_large_copy_components_max_size"],
            large_copy_component_min_edge_weight=DEFAULT_PANEL_COPY_COMPONENT_MIN_EDGE_WEIGHT,
            oversized_large_copy_component_policy="singletons",
        )
    if phylogeny != "off":
        metrics.add_metadata(
            phylogeny=phylogeny,
            species_tree_mode=phylogeny_config.species_tree_mode,
            species_tree=species_tree,
            aligner=aligner,
            tree_builder=tree_builder,
            phylogeny_root_rule=phylogeny_root_rule,
            phylogeny_pair_rule=phylogeny_pair_rule,
            phylogeny_candidates=phylogeny_candidates,
            species_tree_rooting=species_tree_rooting,
            gene_tree_support_mode=gene_tree_support_mode,
            satellite_membership_rule=satellite_membership_rule,
        )

    search_results = None

    if start != StartStep.search_res and search_mode == "phmmer":
        phmmer_cmds = generate_phmmer_cmds(
            files,
            phmmer,
            output_directory,
            fasta_directory,
            cpu,
            substitution_matrix,
        )

    # print phmmer cmds and exit is users only want to prepare phmmer cmds
    if stop == StopStep.prepare:
        if search_mode == "builtin":
            print("--stop prepare is only supported with --search_mode phmmer")
            sys.exit(1)
        for cmd in phmmer_cmds:
            print(cmd)
        sys.exit()

    # display to user what args are being used in stdout
    write_user_args(
        fasta_directory,
        output_directory,
        phmmer,
        mcl,
        cpu,
        single_copy_threshold,
        files,
        start,
        stop,
        substitution_matrix,
        evalue_threshold,
        inflation_value,
        search_mode,
        clustering,
        cpm_resolution,
        accuracy_config.name,
    )

    # set current step and determine the total number of
    # steps that will be used in the run
    current_step = 1
    if stop == StopStep.infer:
        total_steps = 4
    else:
        total_steps = 5

    if start == StartStep.search_res:
        total_steps -= 1
    elif search_mode == "builtin":
        print(f"Step {current_step}/{total_steps}: Conducting all-to-all comparisons (built-in search).")
        from .search.engine import execute_builtin_search
        from .search.engine import resolve_parallelism
        search_workers, worker_threads = resolve_parallelism(
            cpu, len(files) ** 2, threads_per_worker
        )
        metrics.add_metadata(
            search_workers=search_workers,
            search_threads_per_worker=worker_threads,
            search_total_threads=search_workers * worker_threads,
        )
        with metrics.stage("search"):
            search_results = execute_builtin_search(
                files,
                fasta_directory,
                output_directory,
                cpu,
                substitution_matrix,
                kmer_k=accuracy_config.kmer_k,
                max_candidates_per_query=search_candidate_cap,
                evalue_threshold=evalue_threshold,
                threads_per_worker=threads_per_worker,
                **({"min_total_hits": search_min_total_hits} if search_min_total_hits != 4 else {}),
                **({"candidate_policy": search_candidate_policy} if search_candidate_policy != "single" else {}),
            )
        metrics.add_counts(
            search_candidates=sum(
                result.candidate_count for result in search_results.values()
            ),
            significant_hits=sum(
                len(result.scores) for result in search_results.values()
            ),
        )
        print("\r          Completed!      \n")
        current_step += 1
    else:
        print(f"Step {current_step}/{total_steps}: Conducting all-to-all comparisons.")
        with metrics.stage("search"):
            execute_phmmer_search(
                phmmer_cmds,
                cpu,
            )
        print("\r          Completed!      \n")
        current_step += 1

    print(f"Step {current_step}/{total_steps}: Determining edge thresholds")
    with metrics.stage("edge_thresholds"):
        if accuracy_config.multipass_graph:
            gene_lengths = get_sequence_lengths(fasta_directory, files)
            gene_order = np.argsort(
                np.asarray([str(row["name"]) for row in gene_lengths]),
                kind="stable",
            )
            gene_lengths = gene_lengths[gene_order]
            reciprocal_best_hit_thresholds = None
            pairwise_rbh_corr = None
        else:
            gene_lengths, reciprocal_best_hit_thresholds, pairwise_rbh_corr = \
                determine_edge_thresholds(
                files,
                fasta_directory,
                output_directory,
                cpu,
                evalue_threshold,
                search_results=search_results,
            )
    metrics.add_counts(genes=len(gene_lengths))
    print("\r          Completed!      \n")
    current_step += 1

    print(f"Step {current_step}/{total_steps}: Identifying network edges")
    accuracy_hits = None
    with metrics.stage("network_edges"):
        if accuracy_config.multipass_graph:
            if search_results is None:
                raise ValueError(
                    "high_sensitivity accuracy requires in-memory built-in search results"
                )
            gene_names = [str(row["name"]) for row in gene_lengths]
            gene_to_id = {gene: idx for idx, gene in enumerate(gene_names)}
            species_to_id = {}
            gene_to_species = []
            for row in gene_lengths:
                species = str(row["spp"])
                species_to_id.setdefault(species, len(species_to_id))
                gene_to_species.append(species_to_id[species])
            accuracy_hits = _collect_search_hit_arrays(
                search_results,
                evalue_threshold,
                gene_to_id,
                **({"result_order":search_result_order} if search_result_order!="arrival" else {}),
            )
            checkpoint_path = write_accuracy_checkpoint(
                output_directory,
                gene_names,
                gene_to_species,
                *accuracy_hits,
                **({"search_candidate_policy": search_candidate_policy} if search_candidate_policy != "single" else {}),
            )
            metrics.add_metadata(
                high_sensitivity_checkpoint=str(checkpoint_path.resolve())
            )
            edges = build_rbnh_edges(
                gene_names,
                gene_to_species,
                *accuracy_hits,
            )
            rbnh_edges = edges
            write_indexed_edges(edges, output_directory)
        else:
            edges = determine_network_edges(
                files,
                output_directory,
                gene_lengths,
                pairwise_rbh_corr,
                reciprocal_best_hit_thresholds,
                evalue_threshold,
                cpu,
                search_results=search_results,
            )
    metrics.add_counts(network_edges=len(edges))
    print("\r          Completed!      \n")
    current_step += 1

    print(f"Step {current_step}/{total_steps}: Conducting clustering")
    with metrics.stage("clustering"):
        if clustering == "mcl":
            execute_mcl(
                mcl,
                inflation_value,
                cpu,
                output_directory,
            )
        else:
            execute_leiden(
                cpm_resolution,
                output_directory,
                edges=edges,
                include_isolates=accuracy_config.multipass_graph,
                seed=accuracy_config.leiden_seed,
            )
            if accuracy_config.multipass_graph:
                cluster_path = (
                    f"{output_directory}/orthohmm_working_res/"
                    "orthohmm_edges_clustered.txt"
                )
                initial_clusters = read_index_clusters(
                    cluster_path,
                    edges.gene_names,
                )
                singleton_edges = build_singleton_assignment_edges(
                    edges.gene_names,
                    initial_clusters,
                    *accuracy_hits,
                    **({"tie_policy": singleton_tie_policy} if singleton_tie_policy != "first_hit" else {}),
                )
                metrics.add_counts(
                    high_sensitivity_rbnh_edges=len(edges),
                    high_sensitivity_singleton_edges=len(singleton_edges),
                )
                edges = combine_edges(edges, singleton_edges)
                write_indexed_edges(edges, output_directory)
                execute_leiden(
                    cpm_resolution,
                    output_directory,
                    edges=edges,
                    include_isolates=True,
                    seed=accuracy_config.leiden_seed,
                )
                metrics.add_counts(network_edges=len(edges))
    if accuracy_config.profile_expansion:
        from .search.profile_expansion import expand_profiles

        with metrics.stage("profile_expansion"):
            if family_recovery:
                from .search.sequences import SequenceStore
                sequence_store = SequenceStore.from_fasta_directory(fasta_directory, list(files))
            seed_clusters = read_index_clusters(
                cluster_path,
                edges.gene_names,
            )
            profile_result = expand_profiles(
                seed_clusters,
                edges.gene_names,
                fasta_directory,
                files,
                substitution_matrix.value,
                cpu,
                evalue_threshold,
                *accuracy_hits,
                **({"sequence_weighting": profile_sequence_weighting,
                    "gene_to_species": gene_to_species}
                   if profile_sequence_weighting != "none" else {}),
                **({"alignment_policy": profile_alignment_policy} if profile_alignment_policy != "off" else {}),
                **({"projection_policy": profile_projection_policy} if profile_projection_policy != "legacy" else {}),
                **({"sequence_store": sequence_store} if family_recovery else {}),
            )
            if profile_projection_policy != "legacy":
                metrics.add_counts(high_sensitivity_residue_preserving_profiles=profile_result.profiles_built)
            if profile_alignment_policy != "off":
                alignment_path = os.path.join(working_dir, "profile_alignment_evidence.json")
                with open(alignment_path, "w") as handle:
                    json.dump({"policy": profile_alignment_policy,
                        "profiles": [{"cluster_id": cluster, "member_ids": list(members)}
                                     for cluster, members in profile_result.alignment_profiles],
                        "anchors": list(profile_result.alignment_evidence)}, handle, indent=2)
                    handle.write("\n")
                metrics.add_metadata(profile_alignment_evidence=alignment_path)
                metrics.add_counts(
                    high_sensitivity_alignment_traced=len(profile_result.alignment_evidence),
                    high_sensitivity_alignment_rejected=sum(
                        not row["passes_guard"] for row in profile_result.alignment_evidence),
                )
            if profile_sequence_weighting != "none":
                diagnostics_path = os.path.join(working_dir, "profile_sequence_weighting.json")
                with open(diagnostics_path, "w") as handle:
                    json.dump({
                        "mode": profile_sequence_weighting,
                        "profiles": [
                            {"cluster_id": cluster, "effective_sequence_count": count}
                            for cluster, count in profile_result.profile_effective_counts
                        ],
                        **({"projection_policy": profile_projection_policy,
                            "construction_policies": list(profile_result.profile_construction_policies)}
                           if profile_projection_policy != "legacy" else {}),
                    }, handle, indent=2)
                    handle.write("\n")
                metrics.add_metadata(profile_sequence_weighting_diagnostics=diagnostics_path)
                metrics.add_counts(high_sensitivity_weighted_profiles=profile_result.profiles_built)
                if profile_projection_policy != "legacy":
                    metrics.add_counts(high_sensitivity_weighted_residue_preserving_profiles=
                                      len(profile_result.profile_construction_policies))
            profile_base_edges = combine_edges(
                rbnh_edges,
                profile_result.edges,
            )
            execute_leiden(
                cpm_resolution,
                output_directory,
                edges=profile_base_edges,
                include_isolates=True,
                seed=accuracy_config.leiden_seed,
            )
            profile_base_clusters = read_index_clusters(
                cluster_path,
                edges.gene_names,
            )
            final_singleton_edges = build_singleton_assignment_edges(
                edges.gene_names,
                profile_base_clusters,
                *accuracy_hits,
                **({"tie_policy": singleton_tie_policy} if singleton_tie_policy != "first_hit" else {}),
            )
            edges = combine_edges(
                profile_base_edges,
                final_singleton_edges,
            )
            write_indexed_edges(edges, output_directory)
            execute_leiden(
                cpm_resolution,
                output_directory,
                edges=edges,
                include_isolates=True,
                seed=accuracy_config.leiden_seed,
            )
        metrics.add_counts(
            high_sensitivity_profiles=profile_result.profiles_built,
            high_sensitivity_profile_candidates=(
                profile_result.profile_candidates
            ),
            high_sensitivity_profile_hits=(
                profile_result.significant_profile_hits
            ),
            high_sensitivity_profile_edges=len(profile_result.edges),
            high_sensitivity_final_singleton_edges=(
                len(final_singleton_edges)
            ),
            network_edges=len(edges),
        )
    with metrics.stage("refinement"):
        if family_recovery:
            from .recovery_pipeline import read_labels, recover_families
            previous = read_labels(cluster_path, gene_names)
        refinement_substages = _refine_cluster_file(
            output_directory,
            gene_lengths,
            search_results,
            edges,
            evalue_threshold,
            refinement_profile=refinement_profile,
            **({"search_result_order":search_result_order} if search_result_order!="arrival" else {}),
        )
    metrics.add_metadata(refinement_substages_s=refinement_substages)
    if family_recovery:
        # Retain only the small indexed partitions and significant hits during
        # the second search. Do not keep the first-pass graph copies alive.
        del search_results, rbnh_edges, singleton_edges, initial_clusters, seed_clusters
        del profile_base_edges, profile_base_clusters, profile_result, final_singleton_edges
        sequence = read_labels(cluster_path, gene_names)
    candidate_membership_constraints = None
    if phylogeny == "reconcile" and phylogeny_candidates in {
        "satellite_v1", "satellite_v2"
    }:
        if accuracy_hits is None:
            raise ValueError(
                f"{phylogeny_candidates} phylogeny candidates require "
                "high_sensitivity accuracy"
            )
        with metrics.stage("phylogeny_candidates"):
            candidate_result = _expand_phylogeny_candidates(
                output_directory,
                gene_names,
                gene_to_species,
                accuracy_hits,
                profile=phylogeny_candidates,
            )
        candidate_membership_constraints = candidate_result.pop(
            "_membership_constraints", None
        )
        if "membership_policy" in candidate_result:
            candidate_result["membership_policy"] = satellite_membership_rule
        metrics.add_metadata(phylogeny_candidate_profile=candidate_result)
        metrics.add_counts(
            phylogeny_seed_families=candidate_result["seed_families"],
            phylogeny_candidate_merges=candidate_result["merges"],
        )
    recovery = None
    if family_recovery:
        print("          Searching for complementary gene families")
        recovery = recover_families(
            previous=previous, sequence=sequence, cluster_path=cluster_path,
            gene_names=gene_names, gene_ids=gene_to_id, sp=gene_to_species,
            lengths=gene_lengths["length"], store=sequence_store, hits=accuracy_hits,
            matrix=substitution_matrix.value, threshold=evalue_threshold, threads=cpu,
            phylogenetic=phylogeny == "reconcile", metrics=metrics,
        )
        del sequence_store, previous, sequence, accuracy_hits
    if phylogeny == "reconcile":
        from .phylogeny_pipeline import run_phylogeny_stage

        print("          Reconciling ambiguous families with the species tree")
        with metrics.stage("phylogeny"):
            phylogeny_result = run_phylogeny_stage(
                fasta_directory=fasta_directory,
                output_directory=output_directory,
                files=files,
                config=phylogeny_config,
                cpu=cpu,
                membership_constraints=candidate_membership_constraints,
                **({"recovery": recovery} if recovery is not None else {}),
            )
        metrics.add_counts(
            phylogeny_candidate_families=phylogeny_result.candidate_families,
            phylogeny_reconciled_families=phylogeny_result.reconciled_families,
            phylogeny_bypassed_families=phylogeny_result.bypassed_families,
            phylogeny_checkpoint_hits=phylogeny_result.checkpoint_hits,
            phylogeny_remapped_checkpoint_hits=(
                phylogeny_result.remapped_checkpoint_hits
            ),
            phylogeny_root_hogs=phylogeny_result.root_hogs,
            phylogeny_ortholog_pairs=phylogeny_result.ortholog_pairs,
            phylogeny_duplications=phylogeny_result.duplications,
            phylogeny_speciations=phylogeny_result.speciations,
            phylogeny_uncertain_events=phylogeny_result.uncertain_events,
            phylogeny_species_tree_families=(
                phylogeny_result.species_tree_families
            ),
            phylogeny_species_tree_checkpoint_hit=(
                phylogeny_result.species_tree_checkpoint_hit
            ),
        )
    with metrics.stage("orthogroup_materialization"):
        singletons, og_cn, ogs_dat, single_copy_ogs = \
            generate_orthogroup_clusters_file(
                output_directory,
                gene_lengths,
                files,
                single_copy_threshold,
                fasta_directory,
            )
    metrics.add_counts(
        orthogroups=len(ogs_dat),
        singletons=len(singletons),
        single_copy_orthogroups=len(single_copy_ogs),
    )
    print("          Completed!\n")
    current_step += 1

    # exit if users only want orthogroups to be inferred
    if stop == StopStep.infer:
        sys.exit()

    print(f"Step {current_step}/{total_steps}: Writing orthogroup information")
    with metrics.stage("output"):
        generate_orthogroup_files(
            output_directory,
            gene_lengths,
            og_cn,
            ogs_dat,
            single_copy_ogs,
        )
    print("          Completed!\n")

    write_output_stats(
        start_time,
        single_copy_ogs,
        singletons,
        ogs_dat,
        edges,
        gene_lengths,
    )


def main(argv=None):
    """
    Function that parses and collects arguments
    """
    parser = create_parser()
    args = parser.parse_args()

    execute(**process_args(args))


if __name__ == "__main__":
    main(sys.argv[1:])
