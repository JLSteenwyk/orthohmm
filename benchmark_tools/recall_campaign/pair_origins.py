"""R1019. Verify which frozen Phy calls actually share a reconciled tree."""
from array import array
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, groupby, product
import os
import shutil
import sys

import numpy as np

import evidence_channels as channels
from common import HERE, REC, PHY, WORKING, digest, frozen, labels, read, read_groups, task_cpus, timed, write
from panel import rows
from reference import Dataset, contains, packed
from report import table
from standalone_check import reference

# The first five codes match the R699/R700 joint tables.
NONE, SPECIATION, CONFLICT, COMPLEMENT, ISLAND, SINGLE = range(6)
ROUTES = ("none", "speciation", "conflict", "hmm_complement", "hmm_island", "single_copy")
ARMS = ("control", "recovery")
NODES = "orthohmm_reconciliation_nodes.tsv"
CANDIDATES = "phylogeny_candidate_superfamilies.txt"


def require(valid, message):
    if not valid:
        raise ValueError(message)


def tree_pairs(nodes, ids, owners, expected):
    """Infer pair decisions from the descendant species and recorded mappings."""
    pending, seen = defaultdict(list), set()
    root = None
    for row in nodes:
        key, parent = row["node_id"], row["parent_node_id"]
        require(key not in seen and parent not in seen and root is None, "Invalid postorder")
        seen.add(key)
        mapped = row["species_tree_node"]
        daughters = pending.pop(key, [])
        if not daughters:
            require(row["event"] == row["pair_event"] == "leaf" and row["genes"] == key
                    and mapped == owners[key], "Invalid leaf")
            genes, taxa = [ids[key]], {mapped}
        else:
            genes = [g for part, _, _ in daughters for g in part]
            require(len(daughters) >= 2 and len(set(genes)) == len(genes)
                    and sorted(genes) == sorted(ids[g] for g in row["genes"].split(",")),
                    "Changed descendants")
            taxa = set().union(*(part[1] for part in daughters))
            overlap = set().union(*(a[1] & b[1] for a, b in combinations(daughters, 2)))
            conflict = any(child[2] == mapped for child in daughters)
            event = "duplication" if overlap else "uncertain" if conflict else "speciation"
            require(len(overlap) == int(row["species_overlap_count"])
                    and row["mapping_conflict"] == str(conflict).lower()
                    and row["pair_event"] == event, "Inconsistent mapping or overlap")
            if not overlap:
                require(row["event_confidence"] == ("medium" if conflict else "high"),
                        "Unexpected confidence")
                code = CONFLICT if conflict else SPECIATION
                for a, b in combinations(daughters, 2):
                    for u, v in product(a[0], b[0]):
                        yield u, v, code
        if parent:
            pending[parent].append((genes, taxa, mapped))
        else:
            root = genes
    require(root is not None and not pending, "Disconnected nodes")
    require(sorted(root) == sorted(expected), "Wrong gene tree")


def reconstruct(candidates, tree_rows, ids, owners, final, constrain):
    """Return sorted packed (gene pair, class) and source for every gene."""
    n = len(ids)
    taxa = [None] * n
    for g, i in ids.items():
        taxa[i] = owners[g]
    stream = groupby(tree_rows, key=lambda r: r["source_family"])
    key, nodes = next(stream, (None, None))
    count = trees = single = removed = 0
    calls = array("q")
    family = np.full(n, -1, np.int32)
    bypass = []
    for i, genes in enumerate(candidates):
        count += 1
        require(len(genes) and len(set(genes)) == len(genes) and np.all(family[genes] == -1),
                "Incomplete or repeated membership")
        family[genes] = i
        nt = len({taxa[g] for g in genes})
        tree = 1 < nt < len(genes)
        bypass.append(not tree)
        if nt == 1:
            continue
        if tree:
            trees += 1
            require(key == f"Family{i:07d}", "Wrong tree inventory")
            pairs = tree_pairs(nodes, ids, owners, genes)
        else:
            single += 1
            pairs = ((u, v, SINGLE) for u, v in combinations(genes, 2))
        for u, v, kind in pairs:
            if constrain and final[u] != final[v]:
                require(kind != SINGLE, "Missing bypass pair")
                removed += 1
                continue
            value = u*n+v if u < v else v*n+u
            calls.append(value * len(ROUTES) + kind)
        if tree:
            key, nodes = next(stream, (None, None))
    require(key is None and np.all(family >= 0), "Unaccounted tree or gene")
    data = np.frombuffer(calls, dtype=np.int64)
    data.sort()
    stats = dict(families=count, trees=trees, single_copy=single,
                 one_species=count-trees-single, removed=removed, within=len(data))
    return family, np.asarray(bypass), data, stats


def classify(keys, categories, family, bypass, within, final):
    """Compare independent within-candidate reconstruction with native output."""
    left, right = np.divmod(keys, len(family))
    linked = family[left] != family[right]
    require(np.all((categories >= SPECIATION) & (categories <= ISLAND))
            and np.array_equal(linked, categories >= COMPLEMENT)
            and np.array_equal(final[left[linked]], final[right[linked]]), "Wrong source class")
    single = ~linked & bypass[family[left]]
    require(np.all(categories[single] == SPECIATION), "Expected high confidence without a tree")
    types = categories.copy()
    types[single] = SINGLE
    require(np.array_equal(keys[~linked] * len(ROUTES) + types[~linked], within),
            "Within-candidate calls or confidence differ")
    return types


def verify_joins(path, ids, family, final, expected):
    sizes = np.bincount(family)
    seen, sources, labels_seen = set(), set(), set()
    expected_pairs = 0
    for name, block in groupby(rows(path), key=lambda row: row["recovery_family"]):
        require(name not in seen, "Discontinuous join table")
        seen.add(name)
        total, merged = 0, set()
        for row in block:
            members = [ids[x] for x in row["genes"].split(",")]
            src = family[members[0]]
            require(row["source_family"] == f"Family{src:07d}" and src not in sources
                    and len(members) == len(set(members)) == sizes[src]
                    and np.all(family[members] == src), "Invalid source partition")
            merged.update(final[members])
            sources.add(src)
            expected_pairs += total * len(members)
            total += len(members)
        require(len(merged) == 1 and not labels_seen & merged, "Invalid recovery membership")
        labels_seen.update(merged)
    require(expected_pairs == expected, "Unreported cross-family pairs")


def inspect(base, ids, owners, inventory, arm, old, check=None):
    out = base / "out"
    folder = out / PHY
    provenance = read(folder / "provenance_manifest.json")
    results = read(folder / "reconciliation_summary.json")
    candidates = out / WORKING / CANDIDATES
    events = folder / NODES
    groups = out / "orthohmm_orthogroups.txt"
    sources = dict(candidates=digest(candidates), nodes=digest(events), groups=digest(groups))
    recorded = provenance["input_proteomes"]
    require(provenance["pair_orthology_rule"] == "positive_paralogy"
            and provenance["root_duplication_rule"] == "species_overlap"
            and results == provenance["results"]
            and sources["candidates"] == provenance["input_cluster_sha256"]
            and {r["filename"]: r["sha256"] for r in recorded} == inventory
            and len(recorded) == len(inventory), "Unmatched source")
    if check is not None:
        require((sources["nodes"], sources["groups"], old["calls"]) ==
                (check["events"], check["membership"], check["pairs"]), "R696 mismatch")
    keys, categories, stamps = channels.catalog(base, ids, owners, arm == "recovery")
    require(all(str(v) == old[k] for k, v in stamps.items()), "R699/R700 receipt changed")
    final = labels(read_groups(groups, ids, named=True), len(ids))
    rules = provenance.get("membership_reconciliation")
    family, bypass, within, stats = reconstruct(read_groups(candidates, ids), rows(events),
                                                ids, owners, final, rules is not None)
    require(stats["families"] == results["candidate_families"]
            and stats["trees"] == results["reconciled_families"]
            and stats["families"] - stats["trees"] == results["bypassed_families"]
            and stats["removed"] == (rules or {}).get("ortholog_pairs_removed", 0)
            and len(np.unique(final)) == results["root_hogs"], "Family summary changed")
    types = classify(keys, categories, family, bypass, within, final)
    if arm == "recovery":
        verify_joins(folder / channels.JOINS, ids, family, final, stamps["cross"])
    audit = dict(arm=arm, **sources, **stamps, **stats, inside_sha256=sha256(within).hexdigest(),
                 bypass_pairs=int(np.count_nonzero(types == SINGLE)))
    return keys, types, audit


def contrasts(arms):
    (a, x, left), (b, y, right) = arms
    require(all(left[k] == right[k] for k in ("candidates", "families", "trees",
                                             "one_species", "single_copy", "search")),
            "Different primary inputs")
    require(np.array_equal(a[x == SINGLE], b[y == SINGLE]), "Different bypass pairs")
    all_pairs = np.union1d(a, b)
    before, after = (np.zeros(len(all_pairs), dtype=np.uint8) for _ in range(2))
    before[np.searchsorted(all_pairs, a)] = x
    after[np.searchsorted(all_pairs, b)] = y
    require(not np.any((before != NONE) & np.isin(after, [COMPLEMENT, ISLAND])),
            "Joined pairs in control")
    return all_pairs, before * len(ROUTES) + after


def transitions(code, tp, fp):
    require(len(code) == len(tp) == len(fp) and not np.any(tp & fp), "Contradictory labels")
    size = len(ROUTES)**2
    counts = np.array([np.bincount(vec, minlength=size) for vec in (code, code[tp], code[fp])])
    require(counts.shape == (3, size) and counts[0, 0] == 0, "Invalid predictions")
    for k in np.flatnonzero(counts[0]):
        a, b = divmod(k, len(ROUTES))
        total, yes, no = map(int, counts[:, k])
        yield dict(before=ROUTES[a], after=ROUTES[b], predicted=total,
                   tp=yes, fp=no, unlabelled=total-yes-no)


def prior(phase):
    name = "R700" if phase == "qfo" else "R699"
    data = [r for r in rows(HERE / (name + "_proof.tsv")) if r["dataset"] == phase]
    index = {(r.get("condition", "qfo"), int(r.get("seed", 0)), r["arm"]): r for r in data}
    require(len(data) == len(index) == {"final": 140, "additional_large": 20, "qfo": 2}[phase],
            "Unexpected inventory")
    return index


def qfo():
    previous = prior("qfo")
    dataset = Dataset("qfo")
    bases = [frozen("qfo"), REC / "production/R139-qfo-phy"]
    owners = channels.gene_species(bases[1] / "input", read(bases[1] / "manifest.json")["inputs"])
    require(owners.keys() == dataset.ids.keys(), "QfO genes changed")
    arms = []
    for arm, base in zip(ARMS, bases, strict=True):
        inventory, check = reference("qfo", "phy", arm)
        arms.append(inspect(base, dataset.ids, owners, inventory, arm, previous["qfo", 0, arm], check))
        print(arm, "candidate and event records verified", flush=True)
    pairs, codes = contrasts(arms)
    results = []
    for ref in dataset.refs:
        keep = ref.eligible
        positive = contains(np.sort(ref.keys[keep & ref.positive]), pairs)
        if ref.macro:
            negative = contains(np.sort(ref.keys[keep & ~ref.positive]), pairs)
        else:
            require(ref.name == "VGNC", "Unexpected endpoint")
            a, b = np.divmod(pairs, dataset.n)
            known = np.zeros(dataset.n, bool)
            known[list(ref.vgnc)] = True
            mask = known[a] & known[b]
            errors = ref.vgnc_negatives(zip(a[mask], b[mask]))
            u, v = np.asarray(sorted(errors), dtype=np.int64).reshape((-1, 2)).T
            negative = contains(np.sort(packed(u, v, dataset.n)), pairs)
        for entry in transitions(codes, positive, negative):
            results.append(dict(condition="qfo", seed=0, endpoint=ref.name, **entry))
    return results, [dict(condition="qfo", seed=0, **info) for _, _, info in arms]


def simulation(phase):
    compare = channels.compare
    previous = prior(phase)
    stored = compare.stored()
    output, audit = [], []
    for meta, doc in zip(*compare.plan.inputs(), strict=True):
        if meta["phase"] != phase:
            continue
        name = meta["condition"]
        seed = int(meta["seed"])
        prepared, inventory = compare.plan.materialize(meta, doc)
        case, truth, _, owners, _ = prepared
        ids = {g: i for i, g in enumerate(sorted(owners))}
        n = len(ids)
        positive = np.array(sorted(min(ids[a], ids[b])*n + max(ids[a], ids[b])
                                   for a, b in truth["ortholog_pairs"]), dtype=np.int64)
        require(np.all(positive[1:] > positive[:-1]), "Nonunique truth")
        arms = []
        for arm, run in zip(ARMS, compare.OH[phase], strict=True):
            base = stored[run, name, seed]["base"] / case / "phy"
            obs = inspect(base, ids, owners, inventory, arm, previous.pop((name, seed, arm)))
            audit.append(dict(condition=name, seed=seed, **obs[2]))
            arms.append(obs)
        pairs, codes = contrasts(arms)
        correct = contains(positive, pairs)
        for entry in transitions(codes, correct, ~correct):
            output.append(dict(condition=name, seed=seed, endpoint="simulation", **entry))
    require(not previous, "Incomplete phase")
    return output, audit


def run(name):
    run_id, phase = name.split("-")
    if (run_id != "R1019" or phase not in ("qfo", "final", "additional_large")
            or task_cpus() != 1 or shutil.disk_usage(REC).free < 200*2**30):
        raise ValueError("Wrong job or resources")
    folder = REC / "results" / name
    folder.mkdir()
    timing = {}
    with timed(timing, phase):
        changes, proofs = qfo() if phase == "qfo" else simulation(phase)
    table(folder / "transitions.tsv", changes)
    table(folder / "proofs.tsv", proofs)
    write(folder / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset=phase,
          script=digest(__file__), reader=digest(channels.__file__), timing=timing,
          files={k: digest(folder / k) for k in ("transitions.tsv", "proofs.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
