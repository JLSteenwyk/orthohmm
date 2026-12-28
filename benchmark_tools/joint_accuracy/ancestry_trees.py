"""Read the observed guide and reconciled event metadata, never latent histories."""
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations,product
import math
from pathlib import Path

from Bio import Phylo,SeqIO
import numpy as np

from common import PHY,read
from joint_scores import tab


@dataclass
class Guide:
    # Leaves 0..n-1; parent of pair i is n+i.
    left: np.ndarray
    right: np.ndarray
    distances: np.ndarray

    def splits(self):
        return zip(self.left,self.right)


def read_guide(t,taxa):
    lookup = {name:i for i,name in enumerate(taxa)}
    n = len(taxa)
    if (n<2 or len(lookup)!=n or sorted(taxa)!=sorted(k.name for k in t.get_terminals())):
        raise ValueError("Guide taxa mismatch")
    heights = t.depths()
    indices,descendants,left,right = {},{},[],[]
    matrix = np.zeros((n,n))
    for node in t.find_clades(order="postorder"):
        if node.is_terminal():
            i = lookup[node.name]
            indices[node] = i
            descendants[node] = [node]
        else:
            if len(node.clades)!=2:
                raise ValueError("Unresolved species split")
            a,b = node.clades
            indices[node] = n+len(left)
            left.append(indices[a])
            right.append(indices[b])
            descendants[node] = descendants[a]+descendants[b]
            for x,y in product(descendants[a],descendants[b]):
                i,j = indices[x],indices[y]
                matrix[i,j] = matrix[j,i] = max(0.,heights[x]+heights[y]-2*heights[node])
    if len(left)!=n-1 or not np.isfinite(matrix).all():
        raise ValueError("Invalid guide")
    return Guide(np.asarray(left,np.int32),np.asarray(right,np.int32),matrix)


def phy(root):
    return Path(root)/"out"/PHY


def guide(root,obs):
    manifest = read(phy(root)/"provenance_manifest.json")
    ids = dict(zip(obs.names,obs.graph.species))
    names = {}
    for rec in manifest["input_proteomes"]:
        with (Path(root)/"input"/rec["filename"]).open() as fp:
            species = {ids[record.id] for record in SeqIO.parse(fp,"fasta")}
        if len(species)!=1 or next(iter(species)) in names:
            raise ValueError("Taxon index collision")
        names[species.pop()] = rec["taxon"]
    if set(names)!=set(range(len(names))) or len(names)!=obs.graph.best.shape[1]:
        raise ValueError("Incomplete source assignment")
    with (phy(root)/"species_tree.rooted.nwk").open() as stream:
        tree = Phylo.read(stream,"newick")
    return read_guide(tree,[names[s] for s in range(len(names))])


@dataclass(frozen=True)
class Event:
    pair_event: str
    overlap: int
    fraction: float
    conflict: bool
    support: float
    distance: float
    span: float


def events_for_tree(tree,rows,ids,sp):
    """One unique lowest common ancestor per observed cross-species pair."""
    heights = tree.depths()
    genes = {}
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            genes[node] = [node]
            continue
        node_id = node.name.split("|")[0]
        record = rows[node_id]
        genes[node] = [k for c in node.clades for k in genes[c]]
        if (len(node.clades)<2 or sorted(k.name for k in genes[node])!=sorted(record["genes"].split(","))):
            raise ValueError("Reconciliation clade mismatch")
        taxa = [{sp[ids[k.name]] for k in genes[child]} for child in node.clades]
        overlap = set().union(*(a&b for a,b in combinations(taxa,2)))
        event = record["pair_event"]
        if (len(overlap)!=int(record["species_overlap_count"]) or
                event not in ("speciation","uncertain","duplication") or
                bool(overlap)!=(event=="duplication")):
            raise ValueError("Unexpected reconciliation semantics")
        support = float(record["branch_support"] or -1)
        conflict = record["mapping_conflict"]=="true"
        frac = len(overlap)/len(set().union(*taxa))
        for a,b in combinations(node.clades,2):
            for x,y in product(genes[a],genes[b]):
                i,j = sorted([ids[x.name],ids[y.name]])
                if sp[i]==sp[j]:
                    continue
                length = max(0.,heights[x]+heights[y]-2*heights[node])
                span = abs(heights[x]-heights[y])
                if not math.isfinite(length) or not math.isfinite(span) or not math.isfinite(support):
                    raise ValueError("Invalid event length")
                yield i,j,Event(event,len(overlap),frac,conflict,support,length,span)


def read_events(root,obs,allowed=None):
    """Only emit comparisons in eligible blocks; large trees may be skipped."""
    directory = phy(root)
    if read(directory/"provenance_manifest.json")["pair_orthology_rule"]!="positive_paralogy":
        raise ValueError("Not the frozen positive-paralogy mode")
    ids = {g:i for i,g in enumerate(obs.names)}
    families = defaultdict(set)
    for g,c in zip(obs.names,obs.source):
        families[f"Family{c:07d}"].add(g)
    include = set(families) if allowed is None else {f"Family{v:07d}" for v in allowed}
    nodes = defaultdict(dict)
    for record in tab(directory/"orthohmm_reconciliation_nodes.tsv"):
        family = record["source_family"]
        if family not in include:
            continue
        k = record["node_id"]
        if k in nodes[family]:
            raise ValueError("Repeated node")
        nodes[family][k] = record
    sp = obs.graph.species
    result = {}
    for family in sorted(include):
        taxa = [sp[ids[g]] for g in families[family]]
        expected = 1<len(set(taxa))<len(taxa)
        if (family in nodes)!=expected:
            raise ValueError(f"Unexpected tree bypass: {family}")
        if not expected:
            continue
        file = directory/"gene_trees"/f"{family}.reconciled.nwk"
        with file.open() as stream:
            tree = Phylo.read(stream,"newick")
        if sorted(k.name for k in tree.get_terminals())!=sorted(families[family]):
            raise ValueError("Source tree membership mismatch")
        n = 0
        for i,j,e in events_for_tree(tree,nodes[family],ids,sp):
            if (i,j) in result:
                raise ValueError("Ambiguous LCA")
            result[i,j] = e
            n+=1
        if n!=sum(x!=y for x,y in combinations(taxa,2)):
            raise ValueError("Incomplete LCA map")
    return result
