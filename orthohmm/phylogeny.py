"""Configuration and species-tree validation for phylogeny-aware inference."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
import math
from pathlib import Path
import shutil
from typing import Sequence


FASTA_EXTENSIONS = (".fasta", ".prot", ".faa", ".fas", ".pep", ".fa")


class PhylogenyConfigurationError(ValueError):
    """Raised when a phylogeny option, dependency, or tree is invalid."""


@dataclass(frozen=True)
class PhylogenyConfig:
    mode: str = "off"
    species_tree_mode: str | None = None
    species_tree: str | None = None
    aligner: str = "mafft"
    tree_builder: str = "FastTree"
    root_duplication_rule: str = "supported_children"
    pair_orthology_rule: str = "lca"
    species_tree_rooting: str = "midpoint"
    satellite_membership_rule: str = "high_confidence_pair"
    gene_tree_support_mode: str = "legacy"

    def __post_init__(self):
        # Preserve explicit modes so validation can reject contradictory options.
        if self.species_tree_mode is None:
            infer = self.mode == "reconcile" and self.species_tree is None
            object.__setattr__(self, "species_tree_mode", "infer" if infer else "supplied")


@dataclass(frozen=True)
class ValidatedSpeciesTree:
    """A parsed tree plus the canonical taxa used by OrthoHMM."""

    tree: object
    path: Path
    taxa: tuple[str, ...]


@dataclass(frozen=True)
class ReconciledNode:
    node_id: str
    parent_node_id: str | None
    event: str
    species_tree_node: str
    genes: tuple[str, ...]
    species: tuple[str, ...]
    pair_event: str
    event_confidence: str
    species_overlap_count: int
    mapping_conflict: bool
    branch_support: float | None


@dataclass(frozen=True)
class ReconciliationResult:
    family_id: str
    nodes: tuple[ReconciledNode, ...]
    root_groups: tuple[tuple[str, ...], ...]
    ortholog_pairs: tuple[tuple[str, str], ...]
    ortholog_pair_confidence: tuple[tuple[str, str, str], ...]
    paralog_pairs: tuple[tuple[str, str], ...]
    duplication_count: int
    speciation_count: int
    uncertain_count: int
    annotated_newick: str


def canonical_species_name(filename: str) -> str:
    """Return the taxon label represented by an input proteome filename."""

    name = Path(filename).name
    lower_name = name.lower()
    for extension in FASTA_EXTENSIONS:
        if lower_name.endswith(extension):
            return name[: -len(extension)]
    return name


def canonical_species_names(proteome_files: Sequence[str]) -> tuple[str, ...]:
    taxa = tuple(canonical_species_name(filename) for filename in proteome_files)
    duplicates = sorted({taxon for taxon in taxa if taxa.count(taxon) > 1})
    if duplicates:
        raise PhylogenyConfigurationError(
            "Input proteome filenames do not map to unique taxon names: "
            + ", ".join(duplicates)
        )
    return taxa


def _load_dendropy():
    try:
        import dendropy
    except ImportError as exc:
        raise PhylogenyConfigurationError(
            "Phylogeny-aware inference requires the optional 'dendropy' "
            "dependency. Install OrthoHMM with 'orthohmm[phylogeny]'."
        ) from exc
    return dendropy


def parse_gene_tree(newick: str):
    """Parse one rooted gene tree while preserving exact gene identifiers."""

    dendropy = _load_dendropy()
    try:
        trees = dendropy.TreeList.get(
            data=newick,
            schema="newick",
            preserve_underscores=True,
            rooting="default-rooted",
        )
    except Exception as exc:
        raise PhylogenyConfigurationError(f"Invalid Newick gene tree: {exc}") from exc
    if len(trees) != 1:
        raise PhylogenyConfigurationError(
            f"Gene-tree input must contain exactly one tree; found {len(trees)}"
        )
    tree = trees[0]
    if tree.seed_node.num_child_nodes() < 2:
        raise PhylogenyConfigurationError(
            "Gene tree must contain at least two lineages at its root."
        )
    tree.is_rooted = True
    return tree


def _species_node_labels(species_tree) -> dict[object, str]:
    labels = {}
    internal_index = 0
    for node in species_tree.preorder_node_iter():
        if node.is_leaf():
            labels[node] = str(node.taxon.label)
        else:
            labels[node] = f"S{internal_index:04d}"
            internal_index += 1
    return labels


def validate_gene_tree_support_mode(mode: str) -> str:
    if not isinstance(mode, str) or mode not in {"legacy", "bipartition"}:
        raise PhylogenyConfigurationError(f"Unsupported gene-tree support mapping mode: {mode!r}")
    return mode


def _numeric_branch_support(label):
    try:
        value = float(label)
    except (TypeError, ValueError):
        return None
    if 1.0 < value <= 100.0:
        value /= 100.0
    return value if 0.0 <= value <= 1.0 else None


def _gene_tree_split_keys(tree):
    descendants = {}
    leaves = []
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            gene = str(node.taxon.label) if node.taxon is not None else ""
            if not gene:
                raise PhylogenyConfigurationError("Gene support mapping requires named leaves")
            leaves.append(gene)
            descendants[node] = frozenset((gene,))
        else:
            descendants[node] = frozenset().union(*(descendants[c] for c in node.child_node_iter()))
    if len(set(leaves)) != len(leaves):
        raise PhylogenyConfigurationError("Gene support mapping requires unique leaves")
    universe = descendants[tree.seed_node]
    keys = {}
    for node, side in descendants.items():
        if node.parent_node is not None:
            other = universe - side
            keys[node] = min((side, other), key=lambda block: (len(block), tuple(sorted(block))))
    return universe, keys


def capture_gene_branch_support(tree):
    """Capture numeric internal branch support by root-independent split."""
    universe, keys = _gene_tree_split_keys(tree)
    supports = {}
    for node, key in keys.items():
        if node.is_leaf():
            continue
        value = _numeric_branch_support(node.label)
        if value is None:
            continue
        if key in supports and supports[key] != value:
            raise PhylogenyConfigurationError("Conflicting numeric supports for the same gene-tree split")
        supports[key] = value
    return universe, supports


def restore_gene_branch_support(tree, snapshot):
    """Restore only measured support; numeric labels cannot follow node identity."""
    original_universe, supports = snapshot
    universe, keys = _gene_tree_split_keys(tree)
    if universe != original_universe:
        raise PhylogenyConfigurationError("Rerooting changed the gene support leaf universe")
    observed = set()
    for node in tree.preorder_node_iter():
        if node.label is not None:
            try:
                float(node.label)
            except (TypeError, ValueError):
                pass
            else:
                node.label = None
        if not node.is_leaf() and node in keys and keys[node] in supports:
            if node.label is not None:
                raise PhylogenyConfigurationError("Numeric support would overwrite a nonnumeric node identifier")
            node.label = str(supports[keys[node]])
            observed.add(keys[node])
    if observed != set(supports):
        raise PhylogenyConfigurationError("Rerooting lost an original supported internal split")
    return tree


def root_gene_tree_min_duplication_loss(
    gene_tree,
    species_tree,
    gene_to_species: dict[str, str],
    *,
    gene_tree_support_mode: str = "legacy",
):
    """Root an unrooted gene tree by minimizing LCA duplications then losses."""

    validate_gene_tree_support_mode(gene_tree_support_mode)
    support_snapshot = capture_gene_branch_support(gene_tree) if gene_tree_support_mode == "bipartition" else None
    species_leaves = {
        str(node.taxon.label): node for node in species_tree.leaf_node_iter()
    }
    species_depth = {
        node: len(list(node.ancestor_iter()))
        for node in species_tree.preorder_node_iter()
    }
    ancestor_paths = {
        label: (node,) + tuple(node.ancestor_iter())
        for label, node in species_leaves.items()
    }

    def species_lca(species: frozenset[str]):
        unknown = sorted(species - species_leaves.keys())
        if unknown:
            raise PhylogenyConfigurationError(
                "Gene tree references species absent from the species tree: "
                + ", ".join(unknown)
            )
        common = set(ancestor_paths[next(iter(species))])
        for label in species:
            common.intersection_update(ancestor_paths[label])
        return max(common, key=species_depth.__getitem__)

    leaf_species = {}
    leaf_genes = {}
    for leaf in gene_tree.leaf_node_iter():
        gene = str(leaf.taxon.label) if leaf.taxon is not None else ""
        if gene not in gene_to_species:
            raise PhylogenyConfigurationError(
                f"Gene-tree leaf {gene!r} is absent from the candidate family."
            )
        species = canonical_species_name(gene_to_species[gene])
        if species not in species_leaves:
            raise PhylogenyConfigurationError(
                f"Gene-tree leaf {gene!r} maps to unknown species {species!r}."
            )
        leaf_species[leaf] = species
        leaf_genes[leaf] = gene

    if gene_tree.seed_node.num_child_nodes() == 2:
        gene_tree.deroot()
    gene_tree.is_rooted = False
    nodes = list(gene_tree.preorder_node_iter())
    adjacency = {node: [] for node in nodes}
    candidate_edges = []
    for node in nodes:
        parent = node.parent_node
        if parent is None:
            continue
        adjacency[node].append(parent)
        adjacency[parent].append(node)
        candidate_edges.append((parent, node, node.edge))
    if not candidate_edges:
        raise PhylogenyConfigurationError("Gene tree has no edge on which to root.")

    cache = {}

    def orient(node, parent):
        key = (node, parent)
        if key in cache:
            return cache[key]
        children = [neighbor for neighbor in adjacency[node] if neighbor is not parent]
        if not children:
            species = frozenset((leaf_species[node],))
            state = (species, species_lca(species), 0, 0, (leaf_genes[node],))
            cache[key] = state
            return state
        child_states = [orient(child, node) for child in children]
        child_species = [state[0] for state in child_states]
        species = frozenset().union(*child_species)
        mapped = species_lca(species)
        overlap = any(
            left & right for left, right in combinations(child_species, 2)
        )
        duplication = overlap or any(state[1] is mapped for state in child_states)
        duplications = sum(state[2] for state in child_states) + int(duplication)
        losses = sum(state[3] for state in child_states)
        for state in child_states:
            depth_delta = species_depth[state[1]] - species_depth[mapped]
            losses += max(0, depth_delta - (0 if duplication else 1))
        genes = tuple(sorted(gene for state in child_states for gene in state[4]))
        state = (species, mapped, duplications, losses, genes)
        cache[key] = state
        return state

    best = None
    for left, right, edge in candidate_edges:
        left_state = orient(left, right)
        right_state = orient(right, left)
        child_species = (left_state[0], right_state[0])
        species = frozenset().union(*child_species)
        mapped = species_lca(species)
        overlap = bool(child_species[0] & child_species[1])
        duplication = overlap or left_state[1] is mapped or right_state[1] is mapped
        duplications = left_state[2] + right_state[2] + int(duplication)
        losses = left_state[3] + right_state[3]
        for state in (left_state, right_state):
            depth_delta = species_depth[state[1]] - species_depth[mapped]
            losses += max(0, depth_delta - (0 if duplication else 1))
        split = tuple(sorted((left_state[4], right_state[4])))
        score = (duplications, losses, split)
        if best is None or score < best[0]:
            best = (score, edge)

    selected_edge = best[1]
    length = selected_edge.length
    if length is None or length < 0:
        length = 0.0
    gene_tree.reroot_at_edge(
        selected_edge,
        length1=length / 2.0,
        length2=length / 2.0,
        update_bipartitions=False,
    )
    gene_tree.is_rooted = True
    if support_snapshot is not None:
        restore_gene_branch_support(gene_tree, support_snapshot)
    return gene_tree


def _unique_midpoint_edge(tree):
    """Return an interior midpoint as (edge, distance from head), or defer.

    A postorder pass needs only the two largest downward distances per
    subtree. The runner-up detects ties, including those introduced by
    rounding. Match DendroPy's order of additions across a common ancestor.
    """
    paths = {}
    diameter = -1.0
    ends = None
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            paths[node] = (0.0, -math.inf, node)
            continue
        longest = second = -math.inf
        tip = None
        for child in node.child_node_iter():
            length = child.edge.length
            if length is None or length < 0 or not math.isfinite(length):
                return None
            down, runner, leaf = paths.pop(child)
            if tip is not None:
                span = longest + down + length
                if span >= diameter:
                    tied = (
                        span == diameter
                        or second + down + length == span
                        or longest + runner + length == span
                    )
                    ends = None if tied else (tip, leaf, node)
                    diameter = span
            distance = down + length
            if distance > longest:
                second = max(longest, runner + length)
                longest, tip = distance, leaf
            else:
                second = max(second, distance)
        paths[node] = (longest, second, tip)

    if ends is None or not math.isfinite(diameter):
        return None
    left, right, ancestor = ends
    # The first leaf in traversal order wins equal root distances.
    current = max((left, right), key=lambda leaf: leaf.distance_from_root())
    remaining = diameter / 2
    while current is not ancestor:
        length = current.edge.length
        if remaining <= length:
            if 0 < remaining < length:
                return current.edge, remaining
            return None
        remaining -= length
        current = current.parent_node
    return None


def root_gene_tree_midpoint(tree):
    """Use linear space for a unique interior midpoint; retain other cases."""
    location = _unique_midpoint_edge(tree)
    if location is None:
        tree.reroot_at_midpoint(update_bipartitions=False)
    else:
        edge, head = location
        tree.reroot_at_edge(edge, length1=edge.length - head, length2=head,
                            update_bipartitions=False)
    tree.is_rooted = True
    return tree


def root_tree_min_variance(tree):
    """Root on the internal edge minimizing root-to-tip distance variance.

    Terminal edges are excluded when the tree has at least four taxa. Without
    an explicit outgroup, a single fast lineage can otherwise attract the root
    even when the best internal split is substantially more clock-like.
    """

    if tree.seed_node.num_child_nodes() == 2:
        tree.deroot()
    tree.is_rooted = False
    nodes = list(tree.preorder_node_iter())
    adjacency = {node: [] for node in nodes}
    candidate_edges = []
    for node in nodes:
        parent = node.parent_node
        if parent is None:
            continue
        length = max(0.0, float(node.edge.length or 0.0))
        adjacency[node].append((parent, length))
        adjacency[parent].append((node, length))
        candidate_edges.append((parent, node, node.edge, length))
    if not candidate_edges:
        raise PhylogenyConfigurationError("Tree has no edge on which to root.")

    def distances(start, blocked):
        observed = []
        stack = [(start, blocked, 0.0)]
        while stack:
            node, parent, distance = stack.pop()
            if node.is_leaf():
                label = str(node.taxon.label) if node.taxon is not None else ""
                observed.append((label, distance))
            for neighbor, length in adjacency[node]:
                if neighbor is not parent:
                    stack.append((neighbor, node, distance + length))
        return observed

    best = None
    all_labels = {
        str(node.taxon.label) for node in tree.leaf_node_iter()
    }
    for parent, child, edge, length in candidate_edges:
        parent_side = distances(parent, child)
        child_side = distances(child, parent)
        if len(all_labels) >= 4 and (
            len(parent_side) < 2 or len(child_side) < 2
        ):
            continue
        bases = [distance for _, distance in parent_side]
        bases.extend(distance + length for _, distance in child_side)
        signs = [1.0] * len(parent_side) + [-1.0] * len(child_side)
        count = len(bases)
        mean_base = sum(bases) / count
        mean_sign = sum(signs) / count
        coefficient = 1.0 - mean_sign * mean_sign
        covariance = (
            sum(base * sign for base, sign in zip(bases, signs)) / count
            - mean_base * mean_sign
        )
        position = min(length, max(0.0, -covariance / coefficient))
        rooted_distances = [
            base + sign * position for base, sign in zip(bases, signs)
        ]
        mean_distance = sum(rooted_distances) / count
        variance = sum(
            (distance - mean_distance) ** 2 for distance in rooted_distances
        ) / count
        parent_labels = frozenset(label for label, _ in parent_side)
        child_labels = frozenset(all_labels - parent_labels)
        canonical_split = min(
            (tuple(sorted(parent_labels)), tuple(sorted(child_labels))),
            (tuple(sorted(child_labels)), tuple(sorted(parent_labels))),
        )
        score = (variance, canonical_split)
        if best is None or score < best[0]:
            best = (score, edge, position, length - position)

    if best is None:
        raise PhylogenyConfigurationError(
            "Tree has no eligible edge on which to root."
        )
    _, edge, parent_length, child_length = best
    tree.reroot_at_edge(
        edge,
        length1=parent_length,
        length2=child_length,
        update_bipartitions=False,
    )
    tree.is_rooted = True
    return tree


def reconcile_gene_tree(
    gene_tree,
    species_tree,
    gene_to_species: dict[str, str],
    family_id: str = "family",
    root_duplication_rule: str = "supported_children",
    pair_orthology_rule: str = "lca",
) -> ReconciliationResult:
    """Reconcile a rooted gene tree by LCA mapping onto a rooted species tree."""

    valid_root_rules = {
        "supported_children", "confidence", "species_overlap", "mapped_event"
    }
    if root_duplication_rule not in valid_root_rules:
        raise ValueError(
            "root duplication rule must be one of: "
            + ", ".join(sorted(valid_root_rules))
        )
    valid_pair_rules = {"lca", "positive_paralogy"}
    if pair_orthology_rule not in valid_pair_rules:
        raise ValueError(
            "pair orthology rule must be one of: "
            + ", ".join(sorted(valid_pair_rules))
        )

    species_leaves = {
        str(node.taxon.label): node for node in species_tree.leaf_node_iter()
    }
    species_labels = _species_node_labels(species_tree)
    species_depth = {
        node: len(list(node.ancestor_iter()))
        for node in species_tree.preorder_node_iter()
    }
    ancestor_paths = {
        label: (node,) + tuple(node.ancestor_iter())
        for label, node in species_leaves.items()
    }

    def species_lca(species: set[str]):
        unknown = sorted(species - species_leaves.keys())
        if unknown:
            raise PhylogenyConfigurationError(
                "Gene tree references species absent from the species tree: "
                + ", ".join(unknown)
            )
        common = set(ancestor_paths[next(iter(species))])
        for label in species:
            common.intersection_update(ancestor_paths[label])
        return max(common, key=species_depth.__getitem__)

    leaf_gene = {}
    observed_genes = []
    for leaf in gene_tree.leaf_node_iter():
        gene = str(leaf.taxon.label) if leaf.taxon is not None else ""
        if not gene:
            raise PhylogenyConfigurationError(
                "Every gene-tree leaf must have a non-empty gene identifier."
            )
        if gene not in gene_to_species:
            raise PhylogenyConfigurationError(
                f"Gene-tree leaf {gene!r} is absent from the candidate family."
            )
        leaf_gene[leaf] = gene
        observed_genes.append(gene)
    duplicate_genes = sorted(
        {gene for gene in observed_genes if observed_genes.count(gene) > 1}
    )
    if duplicate_genes:
        raise PhylogenyConfigurationError(
            "Gene-tree leaf identifiers are not unique: "
            + ", ".join(duplicate_genes)
        )

    descendant_genes = {}
    descendant_species = {}
    mapped_species_node = {}
    event_by_node = {}
    pair_event_by_node = {}
    event_confidence_by_node = {}
    species_overlap_by_node = {}
    species_overlap_count_by_node = {}
    mapping_conflict_by_node = {}
    branch_support_by_node = {}
    for node in gene_tree.postorder_node_iter():
        branch_support = _numeric_branch_support(node.label) if not node.is_leaf() else None
        if node.is_leaf():
            gene = leaf_gene[node]
            genes = (gene,)
            species = {canonical_species_name(gene_to_species[gene])}
            event = "leaf"
            overlap = False
            overlap_count = 0
            mapping_conflict = False
            pair_event = "leaf"
            event_confidence = "not_applicable"
        else:
            children = node.child_nodes()
            genes = tuple(
                gene
                for child in children
                for gene in descendant_genes[child]
            )
            child_species = [descendant_species[child] for child in children]
            species = set().union(*child_species)
            overlapping_species = set().union(
                *(
                    left & right
                    for left, right in combinations(child_species, 2)
                )
            )
            overlap_count = len(overlapping_species)
            overlap = bool(overlap_count)
            mapped = species_lca(species)
            mapping_conflict = any(
                mapped_species_node[child] is mapped for child in children
            )
            event = (
                "duplication" if overlap or mapping_conflict else "speciation"
            )
            if pair_orthology_rule == "positive_paralogy":
                if overlap:
                    pair_event = "duplication"
                    event_confidence = (
                        "high"
                        if overlap_count >= 2 or (branch_support or 0.0) >= 0.9
                        else "medium"
                    )
                elif mapping_conflict:
                    pair_event = "uncertain"
                    event_confidence = "medium"
                else:
                    pair_event = "speciation"
                    event_confidence = "high"
            else:
                pair_event = event
                event_confidence = "high"
        descendant_genes[node] = tuple(sorted(genes))
        descendant_species[node] = species
        mapped_species_node[node] = species_lca(species)
        event_by_node[node] = event
        pair_event_by_node[node] = pair_event
        event_confidence_by_node[node] = event_confidence
        species_overlap_by_node[node] = bool(overlap)
        species_overlap_count_by_node[node] = overlap_count
        mapping_conflict_by_node[node] = mapping_conflict
        branch_support_by_node[node] = branch_support

    ortholog_pairs = set()
    ortholog_pair_confidence = {}
    paralog_pairs = set()
    for node in gene_tree.postorder_node_iter():
        if node.is_leaf():
            continue
        pair_event = pair_event_by_node[node]
        destination = paralog_pairs if pair_event == "duplication" else ortholog_pairs
        for left, right in combinations(node.child_nodes(), 2):
            for gene_a in descendant_genes[left]:
                for gene_b in descendant_genes[right]:
                    if gene_to_species[gene_a] == gene_to_species[gene_b]:
                        continue
                    pair = tuple(sorted((gene_a, gene_b)))
                    destination.add(pair)
                    if destination is ortholog_pairs:
                        ortholog_pair_confidence[pair] = event_confidence_by_node[node]

    species_root = species_tree.seed_node
    root_duplication_by_node = {}
    contains_root_duplication = {}
    for node in gene_tree.postorder_node_iter():
        root_mapped_children = sum(
            mapped_species_node[child] is species_root
            for child in node.child_node_iter()
        )
        mapped_to_root = mapped_species_node[node] is species_root
        if root_duplication_rule == "supported_children":
            root_duplication = (
                species_overlap_by_node[node]
                and root_mapped_children >= 2
            )
        elif root_duplication_rule == "confidence":
            root_duplication = species_overlap_by_node[node] and (
                root_mapped_children >= 2
                or species_overlap_count_by_node[node] >= 2
                or (branch_support_by_node[node] or 0.0) >= 0.9
            )
        elif root_duplication_rule == "species_overlap":
            root_duplication = species_overlap_by_node[node]
        else:
            root_duplication = event_by_node[node] == "duplication"
        root_duplication_by_node[node] = (
            not node.is_leaf() and mapped_to_root and root_duplication
        )
        contains_root_duplication[node] = (
            root_duplication_by_node[node]
            or any(
                contains_root_duplication[child]
                for child in node.child_node_iter()
            )
        )

    def root_lineages(node) -> list[tuple[str, ...]]:
        if contains_root_duplication[node]:
            groups = []
            for child in node.child_node_iter():
                groups.extend(root_lineages(child))
            return groups
        return [descendant_genes[node]]

    root_groups = tuple(
        sorted(root_lineages(gene_tree.seed_node), key=lambda group: group)
    )
    node_ids = {}
    internal_index = 0
    for node in gene_tree.postorder_node_iter():
        if node.is_leaf():
            node_ids[node] = leaf_gene[node]
        else:
            node_ids[node] = f"G{internal_index:05d}"
            internal_index += 1
    reconciled_nodes = []
    for node in gene_tree.postorder_node_iter():
        node_id = node_ids[node]
        if not node.is_leaf():
            event_code = {
                "duplication": "D",
                "speciation": "S",
                "uncertain": "U",
            }[pair_event_by_node[node]]
            node.label = (
                f"{node_id}|{event_code}@{species_labels[mapped_species_node[node]]}"
            )
        reconciled_nodes.append(
            ReconciledNode(
                node_id=node_id,
                parent_node_id=(
                    node_ids[node.parent_node]
                    if node.parent_node is not None
                    else None
                ),
                event=event_by_node[node],
                species_tree_node=species_labels[mapped_species_node[node]],
                genes=descendant_genes[node],
                species=tuple(sorted(descendant_species[node])),
                pair_event=pair_event_by_node[node],
                event_confidence=event_confidence_by_node[node],
                species_overlap_count=species_overlap_count_by_node[node],
                mapping_conflict=mapping_conflict_by_node[node],
                branch_support=branch_support_by_node[node],
            )
        )

    annotated_newick = gene_tree.as_string(
        schema="newick",
        suppress_rooting=False,
        suppress_internal_node_labels=False,
        preserve_spaces=True,
    ).strip()
    return ReconciliationResult(
        family_id=family_id,
        nodes=tuple(reconciled_nodes),
        root_groups=root_groups,
        ortholog_pairs=tuple(sorted(ortholog_pairs)),
        ortholog_pair_confidence=tuple(
            (*pair, ortholog_pair_confidence[pair])
            for pair in sorted(ortholog_pairs)
        ),
        paralog_pairs=tuple(sorted(paralog_pairs)),
        duplication_count=sum(
            event == "duplication" for event in event_by_node.values()
        ),
        speciation_count=sum(
            event == "speciation" for event in event_by_node.values()
        ),
        uncertain_count=sum(
            event == "uncertain" for event in pair_event_by_node.values()
        ),
        annotated_newick=annotated_newick,
    )


def parse_species_tree(
    path: str | Path,
    proteome_files: Sequence[str],
) -> ValidatedSpeciesTree:
    """Parse and validate a rooted species tree against input proteomes."""

    tree_path = Path(path)
    if not tree_path.is_file():
        raise PhylogenyConfigurationError(
            f"Species tree does not exist or is not a file: {tree_path}"
        )

    try:
        newick = tree_path.read_text(encoding="utf-8").strip()
    except OSError as exc:
        raise PhylogenyConfigurationError(
            f"Could not read species tree {tree_path}: {exc}"
        ) from exc
    if not newick:
        raise PhylogenyConfigurationError(f"Species tree is empty: {tree_path}")

    dendropy = _load_dendropy()
    try:
        trees = dendropy.TreeList.get(
            data=newick,
            schema="newick",
            preserve_underscores=True,
            rooting="default-rooted",
        )
    except (
        dendropy.dataio.newickreader.NewickReader.NewickReaderDuplicateTaxonError
    ) as exc:
        raise PhylogenyConfigurationError(
            f"Species-tree taxon labels are not unique: {exc}"
        ) from exc
    except Exception as exc:
        raise PhylogenyConfigurationError(
            f"Invalid Newick species tree {tree_path}: {exc}"
        ) from exc
    if len(trees) != 1:
        raise PhylogenyConfigurationError(
            f"Species tree file must contain exactly one tree; found {len(trees)}"
        )

    tree = trees[0]
    explicitly_unrooted = newick.lstrip().upper().startswith("[&U]")
    explicitly_rooted = newick.lstrip().upper().startswith("[&R]")
    root_children = tree.seed_node.num_child_nodes()
    if explicitly_unrooted or root_children < 2 or (
        not explicitly_rooted and root_children != 2
    ):
        raise PhylogenyConfigurationError(
            "Species tree must be rooted. Unmarked Newick is accepted only "
            "when the root has exactly two children; explicitly rooted '[&R]' "
            "polytomies are accepted, and '[&U]' trees are not."
        )
    tree.is_rooted = True

    tree_labels = []
    for leaf in tree.leaf_node_iter():
        label = leaf.taxon.label if leaf.taxon is not None else None
        if not label:
            raise PhylogenyConfigurationError(
                "Every species-tree leaf must have a non-empty taxon label."
            )
        canonical_label = canonical_species_name(label)
        leaf.taxon.label = canonical_label
        tree_labels.append(canonical_label)

    duplicates = sorted(
        {label for label in tree_labels if tree_labels.count(label) > 1}
    )
    if duplicates:
        raise PhylogenyConfigurationError(
            "Species-tree taxon labels are not unique: " + ", ".join(duplicates)
        )

    expected = set(canonical_species_names(proteome_files))
    observed = set(tree_labels)
    missing = sorted(expected - observed)
    extra = sorted(observed - expected)
    if missing or extra:
        details = []
        if missing:
            details.append("missing from tree: " + ", ".join(missing))
        if extra:
            details.append("not present in input proteomes: " + ", ".join(extra))
        raise PhylogenyConfigurationError(
            "Species-tree taxa do not match input proteomes ("
            + "; ".join(details)
            + ")."
        )

    return ValidatedSpeciesTree(
        tree=tree,
        path=tree_path.resolve(),
        taxa=tuple(sorted(observed)),
    )


def resolve_executable(command: str, role: str) -> str:
    resolved = shutil.which(command)
    if resolved is None:
        raise PhylogenyConfigurationError(
            f"Phylogeny-aware inference could not find the {role} executable "
            f"{command!r}. Provide its command or path explicitly."
        )
    return str(Path(resolved).resolve())


def validate_phylogeny_config(
    config: PhylogenyConfig,
    proteome_files: Sequence[str],
) -> PhylogenyConfig:
    """Validate enabled phylogeny settings without affecting off-mode runs."""

    validate_gene_tree_support_mode(config.gene_tree_support_mode)
    if config.gene_tree_support_mode != "legacy" and config.mode != "reconcile":
        raise PhylogenyConfigurationError("Gene-tree support mapping requires phylogeny reconcile")
    if config.mode == "off":
        return config
    if config.mode != "reconcile":
        raise PhylogenyConfigurationError(
            f"Unsupported phylogeny mode: {config.mode!r}"
        )
    if config.species_tree_mode not in {"supplied", "infer"}:
        raise PhylogenyConfigurationError(
            f"Unsupported species-tree mode: {config.species_tree_mode!r}"
        )
    if config.root_duplication_rule not in {
        "supported_children", "confidence", "species_overlap", "mapped_event"
    }:
        raise PhylogenyConfigurationError(
            "Unsupported root-duplication rule: "
            f"{config.root_duplication_rule!r}"
        )
    if config.pair_orthology_rule not in {"lca", "positive_paralogy"}:
        raise PhylogenyConfigurationError(
            "Unsupported pair-orthology rule: "
            f"{config.pair_orthology_rule!r}"
        )
    if config.species_tree_rooting not in {"midpoint", "min_variance"}:
        raise PhylogenyConfigurationError(
            "Unsupported species-tree rooting policy: "
            f"{config.species_tree_rooting!r}"
        )
    if config.satellite_membership_rule not in {
        "high_confidence_pair", "high_confidence_path"
    }:
        raise PhylogenyConfigurationError(
            "Unsupported satellite-membership rule: "
            f"{config.satellite_membership_rule!r}"
        )

    canonical_species_names(proteome_files)
    species_tree = config.species_tree
    if config.species_tree_mode == "supplied":
        if not species_tree:
            raise PhylogenyConfigurationError(
                "--species_tree is required when --species_tree_mode supplied."
            )
        parse_species_tree(species_tree, proteome_files)
    elif species_tree:
        raise PhylogenyConfigurationError(
            "--species_tree cannot be used with --species_tree_mode infer."
        )

    return PhylogenyConfig(
        mode=config.mode,
        species_tree_mode=config.species_tree_mode,
        species_tree=species_tree,
        aligner=resolve_executable(config.aligner, "aligner"),
        tree_builder=resolve_executable(config.tree_builder, "tree builder"),
        root_duplication_rule=config.root_duplication_rule,
        pair_orthology_rule=config.pair_orthology_rule,
        species_tree_rooting=config.species_tree_rooting,
        satellite_membership_rule=config.satellite_membership_rule,
        gene_tree_support_mode=config.gene_tree_support_mode,
    )
