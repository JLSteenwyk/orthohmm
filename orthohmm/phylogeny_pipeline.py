"""Execution layer for optional phylogeny-aware orthogroup inference."""

from __future__ import annotations

from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from threading import Event
from dataclasses import asdict, dataclass, replace
import hashlib
from itertools import pairwise
import json
import math
import os
from pathlib import Path
import subprocess
import time
from typing import Mapping, Sequence
import statistics

from .helpers import get_all_fasta_entries
from .phylogeny import (
    PhylogenyConfig,
    PhylogenyConfigurationError,
    ReconciliationResult,
    canonical_species_name,
    capture_gene_branch_support,
    parse_gene_tree,
    parse_species_tree,
    reconcile_gene_tree,
    restore_gene_branch_support,
    root_gene_tree_midpoint,
    root_gene_tree_min_duplication_loss,
    root_tree_min_variance,
    validate_phylogeny_config,
    validate_gene_tree_support_mode,
    _load_dendropy,
)


@dataclass(frozen=True)
class FamilyOutcome:
    family_id: str
    genes: tuple[str, ...]
    root_groups: tuple[tuple[str, ...], ...]
    ortholog_pairs: tuple[tuple[str, str], ...]
    ortholog_pair_confidence: tuple[tuple[str, str, str], ...]
    reconciliation: ReconciliationResult | None
    checkpoint_hit: bool
    remapped_checkpoint_hit: bool = False
    root_choice: str = "reference"


@dataclass(frozen=True)
class PhylogenyStageResult:
    candidate_families: int
    reconciled_families: int
    bypassed_families: int
    checkpoint_hits: int
    root_hogs: int
    ortholog_pairs: int
    duplications: int
    speciations: int
    uncertain_events: int
    species_tree_families: int
    species_tree_checkpoint_hit: bool
    output_directory: str
    remapped_checkpoint_hits: int = 0


@dataclass(frozen=True)
class _ReusableRawTree:
    family_id: str
    genes: tuple[str, ...]
    tree_input_sha256: str
    raw_tree_sha256: str
    raw_tree_text: str


def _atomic_write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    os.replace(temporary, path)


def _sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _read_clusters(path: Path) -> list[tuple[str, ...]]:
    clusters = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            genes = tuple(sorted(line.split()))
            if genes:
                clusters.append(genes)
    return clusters


def _load_sequence_data(
    fasta_directory: str,
    files: Sequence[str],
) -> tuple[dict[str, str], dict[str, str]]:
    nested = get_all_fasta_entries(fasta_directory, list(files))
    sequences = {}
    gene_species = {}
    for filename in files:
        species = canonical_species_name(filename)
        for gene, sequence in nested[filename].items():
            if gene in sequences:
                raise PhylogenyConfigurationError(
                    f"Gene identifier {gene!r} occurs in more than one proteome. "
                    "Phylogeny-aware inference requires globally unique identifiers."
                )
            sequences[gene] = sequence
            gene_species[gene] = species
    return sequences, gene_species


def family_requires_reconciliation(
    genes: Sequence[str],
    gene_species: dict[str, str],
) -> bool:
    species_counts = Counter(gene_species[gene] for gene in genes)
    return (
        len(genes) >= 3
        and len(species_counts) >= 2
        and max(species_counts.values(), default=0) > 1
    )


def select_species_tree_families(
    family_records: Sequence[tuple[str, tuple[str, ...]]],
    gene_species: dict[str, str],
    sequences: dict[str, str],
    expected_species: Sequence[str],
    max_families: int = 200,
) -> list[tuple[str, tuple[str, ...]]]:
    """Select a high-occupancy core plus sparse single-copy placement markers."""

    minimum_taxa = max(2, min(len(expected_species), math.ceil(
        len(expected_species) * 0.5
    )))
    single_copy = []
    for family_id, genes in family_records:
        species = [gene_species[gene] for gene in genes]
        if len(species) != len(set(species)) or len(species) < 2:
            continue
        median_length = statistics.median(len(sequences[gene]) for gene in genes)
        single_copy.append((family_id, genes, len(species), median_length))
    eligible = [record for record in single_copy if record[2] >= minimum_taxa]
    eligible.sort(key=lambda row: (-row[2], -row[3], row[0], row[1]))
    selected = eligible[:max_families]

    if not selected:
        raise PhylogenyConfigurationError(
            "Cannot infer a species tree: no multi-species single-copy "
            "candidate families passed the occupancy filter."
        )

    represented = {
        gene_species[gene] for _, genes, _, _ in selected for gene in genes
    }
    missing = set(expected_species) - represented
    if missing:
        selected_ids = {family_id for family_id, _, _, _ in selected}
        for record in eligible[max_families:]:
            family_id, genes, _, _ = record
            family_species = {gene_species[gene] for gene in genes}
            if family_id not in selected_ids and family_species & missing:
                selected.append(record)
                selected_ids.add(family_id)
                represented.update(family_species)
                missing = set(expected_species) - represented
                if not missing:
                    break
    if missing:
        selected_ids = {family_id for family_id, _, _, _ in selected}
        placement_pool = [
            record for record in single_copy if record[0] not in selected_ids
        ]
        while missing:
            candidates = [
                record
                for record in placement_pool
                if (
                    {gene_species[gene] for gene in record[1]} & missing
                    and {gene_species[gene] for gene in record[1]} & represented
                )
            ]
            if not candidates:
                raise PhylogenyConfigurationError(
                    "Cannot infer a species tree because no connected "
                    "multi-species single-copy families represent these taxa: "
                    + ", ".join(sorted(missing))
                )
            candidates.sort(
                key=lambda row: (
                    -len({gene_species[gene] for gene in row[1]} & missing),
                    -row[2],
                    -row[3],
                    row[0],
                    row[1],
                )
            )
            selected_record = candidates[0]
            selected.append(selected_record)
            placement_pool.remove(selected_record)
            represented.update(
                gene_species[gene] for gene in selected_record[1]
            )
            missing = set(expected_species) - represented
    return [(family_id, genes) for family_id, genes, _, _ in selected]


def _read_fasta(path: Path) -> dict[str, str]:
    records = {}
    header = None
    parts = []
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records[header] = "".join(parts)
                header = line[1:].split()[0]
                if header in records:
                    raise PhylogenyConfigurationError(f"Duplicate alignment identifier {header}.")
                parts = []
            elif header is not None:
                parts.append(line)
    if header is not None:
        records[header] = "".join(parts)
    return records


def _alignment_mode(executable: str) -> str:
    if Path(executable).name.lower() == "famsa":
        return "famsa_single_thread"
    return "auto_single_thread_anysymbol"


def _check_famsa_alignment(aligned, token_to_gene, sequences):
    widths = {len(seq) for seq in aligned.values()}
    if set(aligned) != set(token_to_gene) or len(widths) != 1 or 0 in widths:
        raise PhylogenyConfigurationError("FAMSA returned invalid identifiers or alignment widths.")
    for token, gene in token_to_gene.items():
        if aligned[token].replace("-", "").upper() != sequences[gene].replace("-", "").upper():
            raise PhylogenyConfigurationError(f"FAMSA changed residues for {gene}.")


def _infer_species_tree(
    family_records: Sequence[tuple[str, tuple[str, ...]]],
    sequences: dict[str, str],
    gene_species: dict[str, str],
    files: Sequence[str],
    config: PhylogenyConfig,
    phylogeny_directory: Path,
    cpu: int,
    markers_done=None,
):
    expected_species = tuple(sorted(canonical_species_name(name) for name in files))
    selected = select_species_tree_families(
        family_records,
        gene_species,
        sequences,
        expected_species,
    )
    minimum_core_taxa = max(2, min(len(expected_species), math.ceil(
        len(expected_species) * 0.5
    )))
    placement_family_ids = [
        family_id for family_id, genes in selected if len(genes) < minimum_core_taxa
    ]
    species_directory = phylogeny_directory / "species_tree_inference"
    rooted_path = phylogeny_directory / "species_tree.rooted.nwk"
    checkpoint_path = species_directory / "checkpoint.json"
    payload = {
        "schema_version": 2,
        "families": [
            [
                family_id,
                [[gene, gene_species[gene], sequences[gene]] for gene in genes],
            ]
            for family_id, genes in selected
        ],
        "taxa": list(expected_species),
        "aligner": config.aligner,
        "tree_builder": config.tree_builder,
        "alignment_mode": _alignment_mode(config.aligner),
        "tree_model": "LG",
        "rooting": config.species_tree_rooting,
        "marker_selection": {
            "strategy": "high_occupancy_core_plus_sparse_taxon_placement",
            "minimum_core_taxa": minimum_core_taxa,
            "placement_family_ids": placement_family_ids,
        },
    }
    input_hash = _sha256_text(
        json.dumps(payload, sort_keys=True, separators=(",", ":"))
    )
    checkpoint_hit = False
    if checkpoint_path.is_file() and rooted_path.is_file():
        try:
            checkpoint = json.loads(checkpoint_path.read_text(encoding="utf-8"))
            checkpoint_hit = (
                checkpoint.get("status") == "complete"
                and checkpoint.get("input_sha256") == input_hash
                and checkpoint.get("species_tree_sha256") == _sha256_file(rooted_path)
            )
        except (OSError, ValueError):
            checkpoint_hit = False
    if checkpoint_hit:
        return parse_species_tree(rooted_path, files), {
            "families": len(selected),
            "checkpoint_hit": True,
            "selected_family_ids": [family_id for family_id, _ in selected],
            "minimum_core_taxa": minimum_core_taxa,
            "placement_families": len(placement_family_ids),
            "placement_family_ids": placement_family_ids,
        }

    def align_family(record):
        family_id, genes = record
        input_path = species_directory / "candidate_fastas" / f"{family_id}.faa"
        alignment_path = species_directory / "alignments" / f"{family_id}.faa"
        token_to_gene = _write_token_fasta(input_path, genes, sequences)
        _run_to_file(
            _aligner_command(config.aligner, input_path),
            alignment_path,
            "species-tree family alignment",
        )
        aligned_tokens = _read_fasta(alignment_path)
        if _alignment_mode(config.aligner) == "famsa_single_thread":
            _check_famsa_alignment(aligned_tokens, token_to_gene, sequences)
        if set(aligned_tokens) != set(token_to_gene):
            raise PhylogenyConfigurationError(
                f"Aligner changed or omitted identifiers for {family_id}."
            )
        widths = {len(sequence) for sequence in aligned_tokens.values()}
        if len(widths) != 1:
            raise PhylogenyConfigurationError(
                f"Aligner returned unequal sequence lengths for {family_id}."
            )
        by_species = {
            gene_species[token_to_gene[token]]: sequence
            for token, sequence in aligned_tokens.items()
        }
        return family_id, next(iter(widths)), by_species

    with ThreadPoolExecutor(max_workers=max(1, min(int(cpu), len(selected)))) as pool:
        alignments = list(pool.map(align_family, selected))

    concatenated = {species: [] for species in expected_species}
    for _, width, by_species in alignments:
        for species in expected_species:
            concatenated[species].append(by_species.get(species, "-" * width))
    species_token_map = {
        f"s{index:08d}": species
        for index, species in enumerate(expected_species)
    }
    supermatrix_lines = []
    for token, species in species_token_map.items():
        sequence = "".join(concatenated[species])
        if not sequence.strip("-"):
            raise PhylogenyConfigurationError(
                f"Species-tree supermatrix contains no residues for {species}."
            )
        supermatrix_lines.extend((f">{token}", sequence))
    supermatrix_path = species_directory / "species_tree_alignment.faa"
    _atomic_write(supermatrix_path, "\n".join(supermatrix_lines) + "\n")
    raw_tree_path = species_directory / "species_tree.raw.nwk"
    if markers_done is not None:
        markers_done.set()
    _run_to_file(
        _tree_command(config.tree_builder, supermatrix_path),
        raw_tree_path,
        "species-tree inference",
    )
    tree = _root_external_gene_tree(
        raw_tree_path.read_text(encoding="utf-8"),
        species_token_map,
        unrooted_rooting=config.species_tree_rooting,
    )
    rooted_newick = tree.as_string(
        schema="newick",
        suppress_rooting=False,
        suppress_internal_node_labels=True,
        preserve_spaces=True,
    ).strip()
    _atomic_write(rooted_path, rooted_newick + "\n")
    checkpoint = {
        "schema_version": 2,
        "status": "complete",
        "input_sha256": input_hash,
        "species_tree_sha256": _sha256_file(rooted_path),
        "selected_family_ids": [family_id for family_id, _ in selected],
        "minimum_core_taxa": minimum_core_taxa,
        "placement_family_ids": placement_family_ids,
        "supermatrix_sha256": _sha256_file(supermatrix_path),
    }
    _atomic_write(
        checkpoint_path,
        json.dumps(checkpoint, indent=2, sort_keys=True) + "\n",
    )
    return parse_species_tree(rooted_path, files), {
        "families": len(selected),
        "checkpoint_hit": False,
        "selected_family_ids": [family_id for family_id, _ in selected],
        "minimum_core_taxa": minimum_core_taxa,
        "placement_families": len(placement_family_ids),
        "placement_family_ids": placement_family_ids,
        "supermatrix_columns": sum(
            len(part) for part in next(iter(concatenated.values()))
        ),
    }


def _write_token_fasta(
    path: Path,
    genes: Sequence[str],
    sequences: dict[str, str],
) -> dict[str, str]:
    token_to_gene = _gene_tokens(genes)
    lines = []
    for token, gene in token_to_gene.items():
        lines.append(f">{token}")
        sequence = sequences[gene]
        lines.extend(sequence[i:i + 80] for i in range(0, len(sequence), 80))
    _atomic_write(path, "\n".join(lines) + "\n")
    return token_to_gene


def _gene_tokens(genes: Sequence[str]) -> dict[str, str]:
    return {
        f"g{index:08d}": gene for index, gene in enumerate(sorted(genes))
    }


def _run_to_file(command: list[str], output_path: Path, role: str) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_suffix(output_path.suffix + ".tmp")
    environment = os.environ.copy()
    environment.update({
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
    })
    with temporary.open("w", encoding="utf-8") as output:
        completed = subprocess.run(
            command,
            stdout=output,
            stderr=subprocess.PIPE,
            text=True,
            env=environment,
            check=False,
        )
    if completed.returncode != 0:
        temporary.unlink(missing_ok=True)
        stderr = completed.stderr.strip()
        raise RuntimeError(
            f"{role} failed with exit code {completed.returncode}: "
            f"{' '.join(command)}\n{stderr}"
        )
    if not temporary.stat().st_size:
        temporary.unlink(missing_ok=True)
        raise RuntimeError(f"{role} produced an empty output: {' '.join(command)}")
    os.replace(temporary, output_path)


def _aligner_command(executable: str, input_path: Path) -> list[str]:
    if _alignment_mode(executable) == "famsa_single_thread":
        return [executable, "-t", "1", str(input_path), "STDOUT"]
    if "mafft" in Path(executable).name.lower():
        return [
            executable,
            "--thread", "1",
            "--auto",
            "--anysymbol",
            str(input_path),
        ]
    return [executable, str(input_path)]


def _tree_command(executable: str, alignment_path: Path) -> list[str]:
    if "fasttree" in Path(executable).name.lower():
        return [executable, "-lg", str(alignment_path)]
    return [executable, str(alignment_path)]


def _root_external_gene_tree(
    newick: str,
    token_to_gene: dict[str, str],
    species_tree=None,
    gene_species: dict[str, str] | None = None,
    unrooted_rooting: str = "midpoint",
    gene_tree_support_mode: str = "legacy",
):
    validate_gene_tree_support_mode(gene_tree_support_mode)
    explicitly_rooted = newick.lstrip().upper().startswith("[&R]")
    if explicitly_rooted:
        tree = parse_gene_tree(newick)
    else:
        dendropy = _load_dendropy()
        try:
            tree = dendropy.Tree.get(
                data=newick,
                schema="newick",
                preserve_underscores=True,
                rooting="default-unrooted",
            )
        except Exception as exc:
            raise PhylogenyConfigurationError(
                f"Could not parse inferred tree: {exc}"
            ) from exc
    observed_tokens = set()
    for leaf in tree.leaf_node_iter():
        token = str(leaf.taxon.label) if leaf.taxon is not None else ""
        if token not in token_to_gene:
            raise PhylogenyConfigurationError(
                f"Tree builder returned unknown sequence identifier {token!r}."
            )
        observed_tokens.add(token)
        leaf.taxon.label = token_to_gene[token]
    missing = sorted(token_to_gene.keys() - observed_tokens)
    if missing:
        raise PhylogenyConfigurationError(
            "Tree builder omitted candidate sequences: " + ", ".join(missing)
        )
    if not explicitly_rooted:
        if species_tree is not None and gene_species is not None:
            tree = root_gene_tree_min_duplication_loss(
                tree,
                species_tree,
                gene_species,
                gene_tree_support_mode=gene_tree_support_mode,
            )
        else:
            snapshot = capture_gene_branch_support(tree) if gene_tree_support_mode == "bipartition" else None
            if unrooted_rooting == "min_variance":
                tree = root_tree_min_variance(tree)
            else:
                tree = root_gene_tree_midpoint(tree)
            if snapshot is not None:
                restore_gene_branch_support(tree, snapshot)
    return tree


def _tool_version(executable: str) -> str:
    basename = Path(executable).name.lower()
    command = [executable, "--version"] if "mafft" in basename else [executable]
    if basename == "famsa":
        command = [executable, "-h"]
    try:
        completed = subprocess.run(
            command,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=10,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return f"version unavailable: {exc}"
    text = "\n".join(part.strip() for part in (completed.stdout, completed.stderr))
    lines = [line for line in text.splitlines() if line.strip()]
    if basename == "famsa":
        for line in lines:
            if line.strip().lower().startswith("version "):
                return line.strip()[:500]
    return lines[0][:500] if lines else "version unavailable"


def _family_tree_input_hash(
    family_id: str,
    genes: Sequence[str],
    sequences: dict[str, str],
    config: PhylogenyConfig,
) -> str:
    """Hash only inputs that can change alignment or unrooted gene inference."""

    payload = {
        "schema_version": 2,
        "family_id": family_id,
        "sequences": [
            [gene, sequences[gene]] for gene in sorted(genes)
        ],
        "aligner": config.aligner,
        "tree_builder": config.tree_builder,
        "alignment_mode": _alignment_mode(config.aligner),
        "tree_model": "LG",
    }
    return _sha256_text(json.dumps(payload, sort_keys=True, separators=(",", ":")))


def _load_reusable_raw_trees(
    phylogeny_directory: Path,
) -> dict[tuple[str, ...], _ReusableRawTree]:
    """Load validated raw trees before candidate IDs can be overwritten."""

    reusable = {}
    checkpoint_directory = phylogeny_directory / "checkpoints"
    tree_directory = phylogeny_directory / "gene_trees"
    if not checkpoint_directory.is_dir() or not tree_directory.is_dir():
        return reusable
    for checkpoint_path in sorted(checkpoint_directory.glob("*.json")):
        try:
            checkpoint = json.loads(checkpoint_path.read_text(encoding="utf-8"))
            if checkpoint.get("status") != "complete":
                continue
            family_id = str(checkpoint["family_id"])
            genes = tuple(sorted(str(gene) for gene in checkpoint["genes"]))
            tree_input_sha256 = str(checkpoint["tree_input_sha256"])
            raw_tree_sha256 = str(checkpoint["raw_tree_sha256"])
            raw_tree_path = tree_directory / f"{family_id}.raw.nwk"
            raw_tree_text = raw_tree_path.read_text(encoding="utf-8")
        except (KeyError, OSError, TypeError, ValueError):
            continue
        if _sha256_text(raw_tree_text) != raw_tree_sha256:
            continue
        reusable.setdefault(
            genes,
            _ReusableRawTree(
                family_id=family_id,
                genes=genes,
                tree_input_sha256=tree_input_sha256,
                raw_tree_sha256=raw_tree_sha256,
                raw_tree_text=raw_tree_text,
            ),
        )
    return reusable


def _prepare_family_tree(
    family_id: str,
    genes: tuple[str, ...],
    sequences: dict[str, str],
    config: PhylogenyConfig,
    phylogeny_directory: Path,
    reusable_raw_trees: dict[tuple[str, ...], _ReusableRawTree],
) -> tuple[str, bool, bool]:
    candidate_path = phylogeny_directory / "candidate_fastas" / f"{family_id}.faa"
    alignment_path = phylogeny_directory / "alignments" / f"{family_id}.faa"
    raw_tree_path = phylogeny_directory / "gene_trees" / f"{family_id}.raw.nwk"
    checkpoint_path = phylogeny_directory / "checkpoints" / f"{family_id}.json"
    tree_input_hash = _family_tree_input_hash(
        family_id,
        genes,
        sequences,
        config,
    )

    checkpoint_hit = False
    if checkpoint_path.is_file() and raw_tree_path.is_file():
        try:
            checkpoint = json.loads(checkpoint_path.read_text(encoding="utf-8"))
            checkpoint_hit = (
                checkpoint.get("status") == "complete"
                and checkpoint.get("tree_input_sha256") == tree_input_hash
                and checkpoint.get("raw_tree_sha256")
                == _sha256_file(raw_tree_path)
            )
        except (OSError, ValueError):
            checkpoint_hit = False

    remapped_checkpoint_hit = False
    if not checkpoint_hit:
        cached = reusable_raw_trees.get(tuple(sorted(genes)))
        if cached is not None:
            cached_input_hash = _family_tree_input_hash(
                cached.family_id,
                genes,
                sequences,
                config,
            )
            if cached.tree_input_sha256 == cached_input_hash:
                _atomic_write(raw_tree_path, cached.raw_tree_text)
                checkpoint_hit = True
                remapped_checkpoint_hit = cached.family_id != family_id

    if not checkpoint_hit:
        token_to_gene = _write_token_fasta(candidate_path, genes, sequences)
        _run_to_file(
            _aligner_command(config.aligner, candidate_path),
            alignment_path,
            "alignment",
        )
        if _alignment_mode(config.aligner) == "famsa_single_thread":
            _check_famsa_alignment(_read_fasta(alignment_path), token_to_gene, sequences)
        _run_to_file(
            _tree_command(config.tree_builder, alignment_path),
            raw_tree_path,
            "gene-tree inference",
        )

    return tree_input_hash, checkpoint_hit, remapped_checkpoint_hit


def _root_partition(outcome, constraints, policy):
    """Membership after any low-confidence satellite has been detached."""
    if constraints:
        outcomes, _ = apply_satellite_membership_constraints([outcome], constraints, policy)
        outcome = outcomes[0]
    return frozenset(map(frozenset, outcome.root_groups))


def _choose_reconciliation(
    raw, family_id, genes, species_tree, species, config, checkpoint_hit,
    remapped_checkpoint_hit, recovery_constraints=None,
):
    """Use branch lengths to resolve pairs only when root membership is invariant."""
    tokens = _gene_tokens(genes)

    def evaluate(tree, choice):
        rooted = tree.as_string(
            schema="newick", suppress_rooting=False,
            suppress_internal_node_labels=False, preserve_spaces=True,
        ).strip()
        result = reconcile_gene_tree(
            tree, species_tree, species, family_id=family_id,
            root_duplication_rule=config.root_duplication_rule,
            pair_orthology_rule=config.pair_orthology_rule,
        )
        return rooted, FamilyOutcome(
            family_id=family_id, genes=genes, root_groups=result.root_groups,
            ortholog_pairs=result.ortholog_pairs,
            ortholog_pair_confidence=result.ortholog_pair_confidence,
            reconciliation=result, checkpoint_hit=checkpoint_hit,
            remapped_checkpoint_hit=remapped_checkpoint_hit, root_choice=choice,
        )

    tree = _root_external_gene_tree(
        raw, tokens, species_tree=species_tree, gene_species=species,
        gene_tree_support_mode=config.gene_tree_support_mode,
    )
    reference = evaluate(tree, "reference")
    if recovery_constraints is None or raw.lstrip().upper().startswith("[&R]"):
        return reference

    # Midpoint rooting a zero-length polytomy can remove a terminal in
    # some DendroPy versions. Never reconcile a pruned or degenerate tree.
    try:
        midpoint = _root_external_gene_tree(
            raw, tokens, unrooted_rooting="midpoint",
            gene_tree_support_mode=config.gene_tree_support_mode,
        )
    except (AssertionError, ZeroDivisionError):
        midpoint = None
    if midpoint is None or sorted(n.taxon.label for n in midpoint.leaf_node_iter()) != sorted(genes):
        return reference[0], replace(reference[1], root_choice="reference_unresolved_midpoint")
    alternative = evaluate(midpoint, "midpoint")
    policy = config.satellite_membership_rule
    if (_root_partition(reference[1], recovery_constraints, policy) ==
            _root_partition(alternative[1], recovery_constraints, policy)):
        return alternative
    return reference


def _local_constraints(families, constraints):
    """Keep the same source order as the final membership pass."""
    if not constraints:
        return {}
    lookup = {gene: name for name, genes in families for gene in genes}
    local = {}
    for record in constraints:
        owners = {lookup[g] for k in ("source_genes", "target_genes") for g in record[k]}
        if len(owners) != 1:
            raise PhylogenyConfigurationError("A satellite constraint crosses candidate families.")
        local.setdefault(owners.pop(), []).append(record)
    return local


def _reconcile_family(
    family_id: str,
    genes: tuple[str, ...],
    sequences: dict[str, str],
    gene_species: dict[str, str],
    species_tree,
    species_tree_sha256: str,
    config: PhylogenyConfig,
    phylogeny_directory: Path,
    reusable_raw_trees: dict[tuple[str, ...], _ReusableRawTree],
    prepared: tuple[str, bool, bool] | None = None,
    recovery_constraints: Sequence[Mapping[str, object]] | None = None,
) -> FamilyOutcome:
    if prepared is None:
        prepared = _prepare_family_tree(
            family_id, genes, sequences, config, phylogeny_directory, reusable_raw_trees
        )
    tree_input_hash, checkpoint_hit, remapped_checkpoint_hit = prepared
    raw_tree_path = phylogeny_directory / "gene_trees" / f"{family_id}.raw.nwk"
    rooted_tree_path = phylogeny_directory / "gene_trees" / f"{family_id}.rooted.nwk"
    annotated_tree_path = phylogeny_directory / "gene_trees" / f"{family_id}.reconciled.nwk"
    checkpoint_path = phylogeny_directory / "checkpoints" / f"{family_id}.json"

    # Rooting and reconciliation depend on the species tree and are cheap
    # relative to alignment and gene-tree inference, so always recompute them.
    rooted_newick, outcome = _choose_reconciliation(
        raw_tree_path.read_text(encoding="utf-8"), family_id, genes, species_tree,
        {gene: gene_species[gene] for gene in genes}, config, checkpoint_hit,
        remapped_checkpoint_hit, recovery_constraints,
    )
    _atomic_write(rooted_tree_path, rooted_newick + "\n")
    _atomic_write(annotated_tree_path, outcome.reconciliation.annotated_newick + "\n")
    checkpoint = {
        "schema_version": 2,
        "status": "complete",
        "family_id": family_id,
        "tree_input_sha256": tree_input_hash,
        "raw_tree_sha256": _sha256_file(raw_tree_path),
        "species_tree_sha256": species_tree_sha256,
        "rooted_tree_sha256": _sha256_file(rooted_tree_path),
        "annotated_tree_sha256": _sha256_file(annotated_tree_path),
        "genes": list(genes),
        "gene_tree_support_mode": config.gene_tree_support_mode,
    }
    if recovery_constraints is not None:
        checkpoint["root_choice"] = outcome.root_choice
    _atomic_write(
        checkpoint_path,
        json.dumps(checkpoint, indent=2, sort_keys=True) + "\n",
    )
    return outcome


def _bypass_family(
    family_id: str,
    genes: tuple[str, ...],
    gene_species: dict[str, str],
) -> FamilyOutcome:
    pairs = tuple(
        sorted(
            tuple(sorted((gene_a, gene_b)))
            for index, gene_a in enumerate(genes)
            for gene_b in genes[index + 1:]
            if gene_species[gene_a] != gene_species[gene_b]
        )
    )
    return FamilyOutcome(
        family_id=family_id,
        genes=genes,
        root_groups=(genes,),
        ortholog_pairs=pairs,
        ortholog_pair_confidence=tuple((*pair, "high") for pair in pairs),
        reconciliation=None,
        checkpoint_hit=False,
        remapped_checkpoint_hit=False,
    )


def _high_confidence_root_components(
    outcomes: Sequence[FamilyOutcome],
) -> dict[str, str]:
    """Index support paths without treating orthology as transitive predictions."""

    parent: dict[str, str] = {}
    size: dict[str, int] = {}

    def find(gene: str) -> str:
        while parent[gene] != gene:
            parent[gene] = parent[parent[gene]]
            gene = parent[gene]
        return gene

    for outcome in outcomes:
        group_by_gene = {
            gene: index
            for index, group in enumerate(outcome.root_groups)
            for gene in group
        }
        predicted = set(outcome.ortholog_pairs)
        for left, right, confidence in outcome.ortholog_pair_confidence:
            if (confidence != "high" or (left, right) not in predicted
                    or left not in group_by_gene or right not in group_by_gene
                    or group_by_gene[left] != group_by_gene[right]):
                continue
            for gene in (left, right):
                if gene not in parent:
                    parent[gene] = gene
                    size[gene] = 1
            left_root, right_root = find(left), find(right)
            if left_root != right_root:
                if size[left_root] < size[right_root]:
                    left_root, right_root = right_root, left_root
                parent[right_root] = left_root
                size[left_root] += size[right_root]
    return {gene: find(gene) for gene in parent}


def apply_satellite_membership_constraints(
    outcomes: Sequence[FamilyOutcome],
    constraints: Sequence[Mapping[str, object]],
    policy: str = "high_confidence_pair",
) -> tuple[list[FamilyOutcome], dict[str, int | str]]:
    """Detach candidate satellites lacking high-confidence tree support."""

    if policy not in {"high_confidence_pair", "high_confidence_path"}:
        raise PhylogenyConfigurationError(
            f"Unsupported satellite-membership rule: {policy!r}"
        )
    high_confidence_pairs = {
        (gene_a, gene_b)
        for outcome in outcomes
        for gene_a, gene_b, confidence in outcome.ortholog_pair_confidence
        if confidence == "high"
    }
    components = (
        _high_confidence_root_components(outcomes)
        if policy == "high_confidence_path" else {}
    )
    detached_sources: list[frozenset[str]] = []
    supported = 0
    path_supported = 0
    for constraint in constraints:
        source = frozenset(str(gene) for gene in constraint["source_genes"])
        target = frozenset(str(gene) for gene in constraint["target_genes"])
        if not source or not target or source & target:
            raise PhylogenyConfigurationError(
                "Satellite membership constraints require disjoint non-empty groups."
            )
        has_support = any(
            tuple(sorted((source_gene, target_gene))) in high_confidence_pairs
            for source_gene in source
            for target_gene in target
        )
        if not has_support and components:
            source_components = {components[gene] for gene in source if gene in components}
            target_components = {components[gene] for gene in target if gene in components}
            has_support = bool(source_components & target_components)
            path_supported += int(has_support)
        if has_support:
            supported += 1
        else:
            detached_sources.append(source)

    detached_gene_group = {}
    for group_index, source in enumerate(detached_sources):
        for gene in source:
            if gene in detached_gene_group:
                raise PhylogenyConfigurationError(
                    f"Satellite gene occurs in multiple constraints: {gene}"
                )
            detached_gene_group[gene] = group_index

    refined = []
    groups_added = 0
    pairs_removed = 0
    for outcome in outcomes:
        root_groups = []
        for root_group in outcome.root_groups:
            partitions: dict[int, list[str]] = {}
            for gene in root_group:
                partition = detached_gene_group.get(gene, -1)
                partitions.setdefault(partition, []).append(gene)
            root_groups.extend(
                tuple(sorted(partition))
                for _, partition in sorted(partitions.items())
            )
            groups_added += max(0, len(partitions) - 1)
        group_by_gene = {
            gene: group_index
            for group_index, root_group in enumerate(root_groups)
            for gene in root_group
        }
        ortholog_pairs = tuple(
            pair
            for pair in outcome.ortholog_pairs
            if group_by_gene[pair[0]] == group_by_gene[pair[1]]
        )
        retained_pairs = set(ortholog_pairs)
        pair_confidence = tuple(
            row
            for row in outcome.ortholog_pair_confidence
            if (row[0], row[1]) in retained_pairs
        )
        pairs_removed += len(outcome.ortholog_pairs) - len(ortholog_pairs)
        refined.append(
            replace(
                outcome,
                root_groups=tuple(root_groups),
                ortholog_pairs=ortholog_pairs,
                ortholog_pair_confidence=pair_confidence,
            )
        )
    audit = {
        "policy": policy,
        "constraints": len(constraints),
        "supported_constraints": supported,
        "detached_constraints": len(detached_sources),
        "detached_genes": len(detached_gene_group),
        "root_hogs_added": groups_added,
        "ortholog_pairs_removed": pairs_removed,
    }

    if policy == "high_confidence_path":
        audit["path_supported_constraints"] = path_supported
    return refined, audit


def _ordered_pair_rows(outcomes: Sequence[FamilyOutcome]) -> list[tuple[str, str, str]]:
    # Reconciliation and bypass both emit parallel, unique records. Sort
    # references to the existing rows instead of rebuilding millions of keys.
    rows = []
    for outcome in outcomes:
        for pair, row in zip(outcome.ortholog_pairs, outcome.ortholog_pair_confidence, strict=True):
            if pair[0] != row[0] or pair[1] != row[1]:
                raise ValueError("Pair and confidence records disagree")
            rows.append(row)
    rows.sort()
    if any(a[0] == b[0] and a[1] == b[1] for a, b in pairwise(rows)):
        # Preserve last-confidence-wins for overlapping inputs. Normal
        # disjoint family partitions never require this lookup.
        by_pair = {row[:2]: row for outcome in outcomes for row in outcome.ortholog_pair_confidence}
        return sorted(by_pair.values())
    return rows


def _write_pair_tables(directory, rows, gene_species):
    """Stream both tables in the same order without buffering all rows."""
    plain = directory / "orthohmm_pairwise_orthologs.tsv"
    detailed = directory / "orthohmm_pairwise_orthologs_confidence.tsv"
    plain_tmp = plain.with_suffix(".tsv.tmp")
    detailed_tmp = detailed.with_suffix(".tsv.tmp")
    try:
        with plain_tmp.open("w", encoding="utf-8") as left, detailed_tmp.open(
            "w", encoding="utf-8"
        ) as right:
            header = "gene_a\tspecies_a\tgene_b\tspecies_b"
            left.write(header + "\n")
            right.write(header + "\tconfidence\n")
            if not rows:
                # The original writer emits one blank row for empty tables.
                left.write("\n")
                right.write("\n")
            for a, b, confidence in rows:
                row = "\t".join((a, gene_species[a], b, gene_species[b]))
                left.write(row + "\n")
                right.write(row + "\t" + confidence + "\n")
        os.replace(plain_tmp, plain)
        os.replace(detailed_tmp, detailed)
    finally:
        plain_tmp.unlink(missing_ok=True)
        detailed_tmp.unlink(missing_ok=True)


def _write_stage_outputs(
    outcomes: Sequence[FamilyOutcome],
    cluster_path: Path,
    phylogeny_directory: Path,
    gene_species: dict[str, str],
    manifest: dict,
    recovery=None,
) -> PhylogenyStageResult:
    root_rows = []
    replacement_clusters = []
    pair_rows = _ordered_pair_rows(outcomes)
    annotations = []
    hierarchical = []
    duplications = 0
    speciations = 0
    uncertain_events = 0
    parents = {}
    events = {}
    records = ((outcome.family_id, group) for outcome in outcomes for group in outcome.root_groups)
    if recovery is not None:
        merged = recovery.project(outcomes)
        records = merged.roots
        parents, events = merged.parent, merged.events
        pair_rows.extend(merged.added_pairs)
        pair_rows.sort()
        _atomic_write(
            phylogeny_directory / "orthohmm_recovery.tsv",
            "recovery_family\tevidence\tsource_family\tgenes\n"
            + "".join("\t".join(record) + "\n" for record in merged.audit),
        )
        manifest["family_recovery"] = {
            "families": len(events),
            "source_families": len(parents),
            "cross_family_pairs": len(merged.added_pairs),
            "evidence": dict(Counter(events.values())),
            "root_choices": dict(Counter(out.root_choice for out in outcomes if out.reconciliation)),
            "cross_family_confidence": "medium",
        }
    for root_index, (family_id, group) in enumerate(records):
        root_id = f"RootHOG{root_index:07d}"
        replacement_clusters.append(group)
        root_rows.append("\t".join((root_id, family_id, ",".join(group))))
        if family_id in events:
            hierarchical.append("\t".join((
                f"{family_id}.root", "", "", family_id, events[family_id], ",".join(group),
            )))
    for outcome in outcomes:
        parent = parents.get(outcome.family_id)
        enclosing = f"{parent}.root" if parent else ""
        result = outcome.reconciliation
        if result is None:
            hierarchical.append(
                "\t".join(
                    (f"{outcome.family_id}.root", enclosing, "", outcome.family_id,
                     "unambiguous", ",".join(outcome.genes))
                )
            )
            continue
        duplications += result.duplication_count
        speciations += result.speciation_count
        uncertain_events += result.uncertain_count
        for node in result.nodes:
            annotations.append(
                "\t".join(
                    (
                        outcome.family_id,
                        node.node_id,
                        node.parent_node_id or "",
                        node.event,
                        node.species_tree_node,
                        ",".join(node.species),
                        ",".join(node.genes),
                        node.pair_event,
                        node.event_confidence,
                        str(node.species_overlap_count),
                        str(node.mapping_conflict).lower(),
                        (
                            f"{node.branch_support:.6f}"
                            if node.branch_support is not None
                            else ""
                        ),
                    )
                )
            )
            if node.event != "leaf":
                hierarchical.append(
                    "\t".join(
                        (
                            f"{outcome.family_id}.{node.node_id}",
                            (
                                f"{outcome.family_id}.{node.parent_node_id}"
                                if node.parent_node_id
                                else enclosing
                            ),
                            node.species_tree_node,
                            outcome.family_id,
                            node.event,
                            ",".join(node.genes),
                        )
                    )
                )

    cluster_text = "".join(
        " ".join(sorted(cluster)) + "\n" for cluster in replacement_clusters
    )
    _atomic_write(cluster_path, cluster_text)
    _atomic_write(
        phylogeny_directory / "orthohmm_root_hogs.tsv",
        "root_hog\tsource_family\tgenes\n" + "\n".join(root_rows) + "\n",
    )
    _write_pair_tables(phylogeny_directory, pair_rows, gene_species)
    _atomic_write(
        phylogeny_directory / "orthohmm_reconciliation_nodes.tsv",
        "source_family\tnode_id\tparent_node_id\tevent\tspecies_tree_node\t"
        "species\tgenes\tpair_event\tevent_confidence\t"
        "species_overlap_count\tmapping_conflict\tbranch_support\n"
        + "\n".join(annotations)
        + "\n",
    )
    _atomic_write(
        phylogeny_directory / "orthohmm_hierarchical_orthogroups.tsv",
        "hog_id\tparent_hog_id\tspecies_tree_node\tsource_family\tevent\tgenes\n"
        + "\n".join(hierarchical)
        + "\n",
    )

    reconciled = sum(outcome.reconciliation is not None for outcome in outcomes)
    checkpoint_hits = sum(outcome.checkpoint_hit for outcome in outcomes)
    remapped_checkpoint_hits = sum(
        outcome.remapped_checkpoint_hit for outcome in outcomes
    )
    result = PhylogenyStageResult(
        candidate_families=len(outcomes),
        reconciled_families=reconciled,
        bypassed_families=len(outcomes) - reconciled,
        checkpoint_hits=checkpoint_hits,
        root_hogs=len(replacement_clusters),
        ortholog_pairs=len(pair_rows),
        duplications=duplications,
        speciations=speciations,
        uncertain_events=uncertain_events,
        species_tree_families=int(
            manifest.get("species_tree_inference", {}).get("families", 0)
        ),
        species_tree_checkpoint_hit=bool(
            manifest.get("species_tree_inference", {}).get(
                "checkpoint_hit", False
            )
        ),
        output_directory=str(phylogeny_directory.resolve()),
        remapped_checkpoint_hits=remapped_checkpoint_hits,
    )
    summary = asdict(result)
    summary["schema_version"] = 1
    _atomic_write(
        phylogeny_directory / "reconciliation_summary.json",
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
    )
    manifest["results"] = summary
    _atomic_write(
        phylogeny_directory / "provenance_manifest.json",
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
    )
    return result


def _infer_with_family_work(pool, cpu, infer, prepare, families):
    """Use idle workers during the single-threaded species tree search."""
    if cpu <= 1 or not families:
        return infer(None), {}
    markers_done = Event()
    species = pool.submit(infer, markers_done)
    # Cached trees and configuration errors skip the alignment step.
    species.add_done_callback(lambda _: markers_done.set())
    markers_done.wait()
    records = iter(families)
    prepared = {}
    pending = set()
    while not species.done():
        while len(pending) < cpu - 1 and not species.done():
            record = next(records, None)
            if record is None:
                break
            future = pool.submit(prepare, record)
            prepared[record[0]] = future
            pending.add(future)
        if not pending:
            break
        finished, _ = wait(pending | {species}, return_when=FIRST_COMPLETED)
        for future in finished:
            future.result()
        pending.difference_update(finished)
    return species.result(), prepared


def run_phylogeny_stage(
    fasta_directory: str,
    output_directory: str,
    files: Sequence[str],
    config: PhylogenyConfig,
    cpu: int,
    membership_constraints: Sequence[Mapping[str, object]] | None = None,
    recovery=None,
) -> PhylogenyStageResult:
    """Run supplied-tree reconciliation and replace clusters atomically."""

    config = validate_phylogeny_config(config, files)
    if config.mode != "reconcile":
        raise PhylogenyConfigurationError(
            "run_phylogeny_stage requires --phylogeny reconcile."
        )
    cluster_path = (
        Path(output_directory)
        / "orthohmm_working_res"
        / "orthohmm_edges_clustered.txt"
    )
    clusters = _read_clusters(cluster_path)
    sequences, gene_species = _load_sequence_data(fasta_directory, files)
    clustered_genes = {gene for cluster in clusters for gene in cluster}
    missing_sequences = sorted(clustered_genes - sequences.keys())
    if missing_sequences:
        raise PhylogenyConfigurationError(
            "Candidate clusters reference genes absent from the input proteomes: "
            + ", ".join(missing_sequences[:20])
        )

    phylogeny_directory = Path(output_directory) / "orthohmm_phylogeny"
    phylogeny_directory.mkdir(parents=True, exist_ok=True)
    family_records = [
        (f"Family{index:07d}", cluster) for index, cluster in enumerate(clusters)
    ]
    reusable_raw_trees = _load_reusable_raw_trees(phylogeny_directory)
    constraints = _local_constraints(family_records, membership_constraints) if recovery is not None else None
    ambiguous = [
        record
        for record in family_records
        if family_requires_reconciliation(record[1], gene_species)
    ]

    def prepare(record):
        family_id, genes = record
        return _prepare_family_tree(
            family_id, genes, sequences, config, phylogeny_directory, reusable_raw_trees
        )

    def infer(markers_done):
        return _infer_species_tree(
            family_records, sequences, gene_species, files, config,
            phylogeny_directory, cpu, markers_done,
        )

    prepared = {}
    with ThreadPoolExecutor(max_workers=max(1, int(cpu))) as pool:
        species_tree_inference = {"families": 0, "checkpoint_hit": False}
        if config.species_tree_mode == "supplied":
            validated_tree = parse_species_tree(str(config.species_tree), files)
            normalized_species_tree = validated_tree.tree.as_string(
                schema="newick",
                suppress_rooting=False,
                preserve_spaces=True,
            ).strip()
            species_tree_path = phylogeny_directory / "species_tree.rooted.nwk"
            _atomic_write(species_tree_path, normalized_species_tree + "\n")
            species_tree_source = str(validated_tree.path)
        else:
            inferred, prepared = _infer_with_family_work(pool, cpu, infer, prepare, ambiguous)
            validated_tree, species_tree_inference = inferred
            species_tree_path = validated_tree.path
            species_tree_source = "internally_inferred_from_orthohmm_single_copy_families"
        species_tree_sha256 = _sha256_file(species_tree_path)

        def worker(record):
            family_id, genes = record
            task = prepared.get(family_id)
            return _reconcile_family(
                family_id, genes, sequences, gene_species, validated_tree.tree,
                species_tree_sha256, config, phylogeny_directory, reusable_raw_trees,
                prepared=task.result() if task is not None else None,
                recovery_constraints=constraints.get(family_id, ()) if constraints is not None else None,
            )

        # Don't occupy workers waiting for long alignments still in flight.
        pending = {name for name, future in prepared.items() if not future.done()}
        ordered = sorted(ambiguous, key=lambda record: record[0] in pending)
        reconciled_outcomes = list(pool.map(worker, ordered))

    ambiguous_ids = {family_id for family_id, _ in ambiguous}
    outcomes_by_id = {
        family_id: _bypass_family(family_id, genes, gene_species)
        for family_id, genes in family_records
        if family_id not in ambiguous_ids
    }
    outcomes_by_id.update(
        {outcome.family_id: outcome for outcome in reconciled_outcomes}
    )
    outcomes = [outcomes_by_id[family_id] for family_id, _ in family_records]

    membership_audit = None
    # satellite_v2 also restricts pairs to final roots. An empty merge
    # trace enables that rule; None means the policy was not requested.
    if membership_constraints is not None:
        outcomes, membership_audit = apply_satellite_membership_constraints(
            outcomes,
            membership_constraints,
            policy=config.satellite_membership_rule,
        )

    manifest = {
        "schema_version": 1,
        "created_at_epoch_s": time.time(),
        "mode": config.mode,
        "species_tree_mode": config.species_tree_mode,
        "species_tree_source": species_tree_source,
        "species_tree_sha256": species_tree_sha256,
        "species_tree_taxa": list(validated_tree.taxa),
        "species_tree_inference": species_tree_inference,
        "input_cluster_sha256": _sha256_file(cluster_path),
        "input_proteomes": [
            {
                "filename": filename,
                "taxon": canonical_species_name(filename),
                "sha256": _sha256_file(Path(fasta_directory) / filename),
            }
            for filename in files
        ],
        "cpu_budget": int(cpu),
        "parallelism": "deterministic_family_order_external_tools_one_thread_each",
        "gene_tree_rooting": "explicit_root_or_min_duplication_loss",
        "gene_tree_support_mode": config.gene_tree_support_mode,
        "root_duplication_rule": config.root_duplication_rule,
        "pair_orthology_rule": config.pair_orthology_rule,
        "species_tree_rooting": config.species_tree_rooting,
        "membership_reconciliation": membership_audit,
        "tools": {
            "aligner": {
                "path": config.aligner,
                "version": _tool_version(config.aligner),
            },
            "tree_builder": {
                "path": config.tree_builder,
                "version": _tool_version(config.tree_builder),
            },
        },
    }
    if recovery is not None:
        manifest["gene_tree_rooting"] = "explicit_root_or_midpoint_if_same_partition_else_min_duplication_loss"
    return _write_stage_outputs(
        outcomes,
        cluster_path,
        phylogeny_directory,
        gene_species,
        manifest,
        recovery=recovery,
    )
