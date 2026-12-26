"""Prediction-independent eligible relationships, plus checks against retained native labels."""
from collections import defaultdict
import csv
import gzip
import itertools
import sys

import numpy as np

from common import ARCHIVE, SPEED, WORKING, PHY, digest, frozen, labels, read, read_groups
# The legacy standalone audit scripts prepend the research checkout. Do
# not let its older application shadow the chosen build in spawn workers.
_paths = sys.path.copy()
from benchmark_tools.audit_qfo_vgnc_mapping import reference_data
from benchmark_tools.audit_qfo_swiss_counts import HEADER
from benchmark_tools.qfo_filter_pairs import load_mapping
from benchmark_tools.score_orthobench_partition import read_named_groups
sys.path[:] = _paths

OFFICIAL = SPEED / "qcan23-98155/qfo_scoring"
QREF = ARCHIVE / "qfo_benchmark/benchmark-webservice/reference_data/2020"
BUSCO = ARCHIVE / "three_kingdoms/busco/reference_orthogroups.txt"
OB = ARCHIVE.parent.parent / "Open_Orthobench/BENCHMARKS/RefOGs"


def packed(x, y, n):
    return np.minimum(x, y).astype(np.int64) * n + np.maximum(x, y)


def native_pairs(path, ids, sp, count=None):
    n = len(ids)
    if count is None:
        count = read(path.parent / "reconciliation_summary.json")["ortholog_pairs"]
    data = np.empty(count, np.int64)
    with path.open() as stream:
        if stream.readline().split() != ["gene_a", "species_a", "gene_b", "species_b"]:
            raise ValueError("Unexpected pair schema")
        i = 0
        for row in stream:
            a, sa, b, sb = row.rstrip("\n").split("\t")
            x, y = ids[a], ids[b]
            if x == y or sa == sb or sp[x] == sp[y]:
                raise ValueError("Self or within-species pair")
            data[i] = (x*n+y) if x < y else (y*n+x)
            i += 1
    data.sort()
    if i != count or (data[1:] == data[:-1]).any():
        raise ValueError("Native pair count mismatch")
    return data


def contains(sorted_values, keys):
    if not len(sorted_values):
        return np.zeros(len(keys), bool)
    return sorted_values[np.minimum(np.searchsorted(sorted_values, keys), len(sorted_values)-1)] == keys


def by_group(groups, select):
    members = defaultdict(list)
    for i in select:
        members[groups[i]].append(int(i))
    return members


def group_pairs(groups, select):
    for group in by_group(groups, select).values():
        yield from itertools.combinations(group, 2)


class Reference:
    """All positives stay in the denominator, including unmapped rows (-1)."""

    def __init__(self, name, rows, sp):
        self.name, self.sp, self.n = name, sp, len(sp)
        self.qfo = name in ("SwissTrees", "TreeFam-A", "VGNC")
        self.macro = name in ("SwissTrees", "TreeFam-A")
        self.families, self.fi = np.unique([r[0] for r in rows], return_inverse=True)
        self.x = np.array([r[1] for r in rows], np.int32)
        self.y = np.array([r[2] for r in rows], np.int32)
        self.positive = np.array([r[3] for r in rows], bool)
        self.raw_predicted = np.array([r[4] for r in rows], bool)
        self.keys = packed(self.x, self.y, self.n)
        self.present = (self.x >= 0) & (self.y >= 0)
        self.eligible = self.present.copy()
        if self.qfo:
            self.eligible &= sp[self.x] != sp[self.y]
        self.total = self.counts(self.positive)
        self.weights = np.ones(len(self.families))
        self.groups = {}
        self.excluded = {}
        self.vgnc = {}
        self.vgnc_fp = set()
        self.species_labels = defaultdict(set)
        self.sources = {}
        self.selected = set()

    def counts(self, mask):
        return np.bincount(self.fi[mask], minlength=len(self.families))

    def prediction(self, groups=None, pairs=None):
        if (groups is None) == (pairs is None):
            raise ValueError("Supply groups or sorted pairs")
        if groups is not None:
            return self.eligible & (groups[self.x] == groups[self.y])
        return self.eligible & contains(pairs, self.keys)

    def false_positives(self, pred, groups=None, pairs=None):
        # Unique identities, not counts: a bidirectional RefOG mistake may
        # legitimately contribute once to each affected family.
        if self.macro:
            return set(np.flatnonzero(pred & ~self.positive).tolist())
        if self.name == "OrthoBench":
            if groups is None:
                raise ValueError("RefOG requires partition")
            needed = {groups[i] for i in self.selected}
            members = by_group(groups, np.flatnonzero(np.isin(groups, list(needed))))
            return {(fi, a, b) for fi, ref in self.groups.items() for a in ref
                    for b in members[groups[a]] if b not in ref and b not in self.excluded[fi]}
        if self.name == "Three Kingdoms":
            return {tuple(sorted((a, b))) for a, b in group_pairs(groups, self.selected)
                    if self.owner[a] != self.owner[b]}
        if self.name != "VGNC":
            raise ValueError(self.name)
        if pairs is not None:
            selected = np.zeros(self.n, bool)
            selected[list(self.vgnc)] = True
            left, right = np.divmod(pairs, self.n)
            mask = selected[left] & selected[right]
            candidates = zip(left[mask].tolist(), right[mask].tolist())
        else:
            candidates = group_pairs(groups, self.vgnc)
        return self.vgnc_negatives(candidates)

    def vgnc_negatives(self, candidates):
        fp = set()
        for a, b in candidates:
            if a not in self.vgnc or b not in self.vgnc:
                continue
            fa, fb = self.vgnc[a], self.vgnc[b]
            sa, sb = self.sp[a], self.sp[b]
            if sa != sb and fa != fb and fa in self.species_labels[sb] and fb in self.species_labels[sa]:
                fp.add(tuple(sorted((a, b))))
        return fp


def ob_reference(ids, sp):
    names = sorted(p.name for p in OB.glob("RefOG*.txt"))
    refs = read_named_groups(OB, names)
    rows, groups, uncertain, hashes = [], {}, {}, {}
    for i, name in enumerate(names):
        path = OB / "low_certainty_assignments" / name
        excluded = set(path.read_text().split()) if path.exists() else set()
        if path.exists():
            hashes["low/" + name] = digest(path)
        hashes[name] = digest(OB / name)
        ref = {ids[g] for g in refs[name] - excluded}
        groups[i], uncertain[i] = ref, {ids[g] for g in excluded if g in ids}
        rows.extend((name, x, y, True, False) for x, y in itertools.combinations(sorted(ref), 2))
    result = Reference("OrthoBench", rows, sp)
    result.groups, result.excluded, result.sources = groups, uncertain, hashes
    result.selected = set().union(*groups.values())
    result.weights = np.array([1. / (len(g)-1) for g in groups.values()])
    return result


def busco_reference(ids, sp):
    groups = list(read_groups(BUSCO, ids))
    rows = [(i, x, y, True, False) for i, g in enumerate(groups) for x, y in itertools.combinations(g, 2)]
    obj = Reference("Three Kingdoms", rows, sp)
    obj.sources = {BUSCO.name: digest(BUSCO)}
    obj.groups = {i: set(g) for i, g in enumerate(groups)}
    obj.owner = {a: i for i, g in enumerate(groups) for a in g}
    obj.selected = set(obj.owner)
    if len(obj.owner) != sum(map(len, groups)) or len(obj.families) != len(groups):
        raise ValueError("Overlapping or singleton BUSCO groups")
    return obj


def accession(gene):
    return gene.split("|")[1] if "|" in gene else gene


def qfo_references(ids, sp):
    mapping_path = QREF / "mapping.json.gz"
    if digest(mapping_path) != "1c10f6ce5e53ebc3148dde02d16268b225c3c8817c952d1274daa41acbf9eb4d":
        raise ValueError("Changed QfO mapping")
    mapping = load_mapping(mapping_path)
    gene = {mapping[accession(k)]: v for k, v in ids.items()}
    if len(gene) != len(ids):
        raise ValueError("Ambiguous protein identity")
    reference = QREF / "vgnc-orthologs.txt.gz"
    truth, labels_by_nr = reference_data(reference)
    raw, = (OFFICIAL / "results/VGNC").glob("*raw.txt.gz")
    sets = {k: set() for k in ("TP", "FP", "FN")}
    with gzip.open(raw, "rt") as f:
        for a, b, status, fa, fb, sa, sb in csv.reader(f, delimiter="\t"):
            if labels_by_nr[mapping[a]] != fa or labels_by_nr[mapping[b]] != fb:
                raise ValueError("VGNC alias inconsistency")
            sets[status].add(tuple(sorted((mapping[a], mapping[b]))))
    if sets["TP"] | sets["FN"] != set(truth) or sets["TP"] & sets["FN"]:
        raise ValueError("VGNC truth mismatch")
    rows = [(fam, gene[x], gene[y], True, (x, y) in sets["TP"]) for (x, y), fam in truth.items()]
    vgnc = Reference("VGNC", rows, sp)
    vgnc.vgnc = {gene[nr]: label for nr, label in labels_by_nr.items()}
    vgnc.vgnc_fp = {tuple(sorted((gene[x], gene[y]))) for x, y in sets["FP"]}
    for g, label in vgnc.vgnc.items():
        vgnc.species_labels[sp[g]].add(label)
    vgnc.selected = set(vgnc.vgnc)
    vgnc.sources = {p.name: digest(p) for p in (mapping_path, reference, raw)}
    results = [vgnc]
    for name in ("SwissTrees", "TreeFam-A"):
        raw, = (OFFICIAL / "results" / name).glob("*raw.txt.gz")
        rows = []
        with gzip.open(raw, "rt") as stream:
            if stream.readline().rstrip() != HEADER:
                raise ValueError("Unexpected reference schema")
            for fam, a, b, label in csv.reader(stream, delimiter="\t"):
                if label not in ("TP", "FN", "TN", "FP"):
                    raise ValueError("Unknown category")
                rows.append((fam, gene.get(mapping[a], -1), gene.get(mapping[b], -1),
                             label in ("TP", "FN"), label in ("TP", "FP")))
        obj = Reference(name, rows, sp)
        obj.sources = {p.name: digest(p) for p in (raw, QREF / f"ReconciledTrees_{name}.drw")}
        obj.selected = (set(obj.x.tolist()) | set(obj.y.tolist())) - {-1}
        results.append(obj)
    return results


class Dataset:
    def __init__(self, dataset):
        self.name = dataset
        self.root = frozen(dataset)
        self.out = self.root / "out"
        self.checkpoint = self.out / WORKING / "high_sensitivity_checkpoint"
        self.names = (self.checkpoint / "gene_names.txt").read_text().splitlines()
        self.ids = {g: i for i, g in enumerate(self.names)}
        self.n = len(self.names)
        self.sp = np.load(self.checkpoint / "gene_to_species.npy")
        if len(self.ids) != self.n or len(self.sp) != self.n:
            raise ValueError("Invalid checkpoint dimensions")
        if dataset == "qfo":
            self.refs = qfo_references(self.ids, self.sp)
        elif dataset == "ob":
            self.refs = [ob_reference(self.ids, self.sp)]
        elif dataset == "three":
            self.refs = [busco_reference(self.ids, self.sp)]
        else:
            raise ValueError("Development inputs only")

    def groups(self, stage):
        sources = {
            "seq": (frozen(self.name, "seq") / "out/orthohmm_orthogroups.txt", True),
            "phy": (self.out / "orthohmm_orthogroups.txt", True),
            "candidate": (self.out / WORKING / "phylogeny_candidate_superfamilies.txt", False),
        }
        path, named = sources[stage]
        return labels(read_groups(path, self.ids, named=named), self.n)

    def pairs(self):
        return native_pairs(self.out / PHY / "orthohmm_pairwise_orthologs.tsv", self.ids, self.sp)
