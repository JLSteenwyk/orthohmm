"""R389. Rebuild control and IQ-TREE calls with exactly the same frozen reconciliation."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
import sys

import numpy as np
import likelihood as study
from orthohmm.phylogeny import parse_species_tree
from common import REC, PHY, WORKING, digest, read, frozen, task_cpus, timed, write
from panel import rows
from report import table

p = study.pipeline


def forest(nparts):
    batches = [study.PILOT] + [REC / f"results/R388-p{i}" for i in range(nparts)]
    policy = study.policy()
    plan = list(rows(study.PILOT / "design.tsv"))
    index = {(r["source"], r["family"]):r for r in plan}
    want = {k for k, r in index.items() if r["active"]=="True" and (nparts or r["pilot"]=="True")}
    found, receipts = {}, {}
    for i, path in enumerate(batches):
        proof = study.source(path)
        if (proof["lock"] != policy or digest(path / "design.tsv") != digest(study.PILOT / "design.tsv")
                or i and (int(proof["shard"]) != i-1 or int(proof["parts"]) != nparts)):
            raise ValueError("Changed batch")
        receipts[path.name] = digest(path / "verified.json")
        for result in rows(path / "trees.tsv"):
            k = result["source"], result["family"]
            if (k in found or k not in want or int(i == 0) != int(index[k]["pilot"] == "True")
                    or any(result[a] != b for a, b in index[k].items())):
                raise ValueError("Repeated or changed assignment")
            raw = path / "_".join(k) / "tree.treefile"
            if result["status"] == "0":
                if digest(raw) != result["tree"]:
                    raise ValueError("Changed external tree")
                found[k] = raw
            else:
                found[k] = None
    if set(found) != want:
        raise ValueError("Missing attempted trees")
    return plan, found, receipts


def compact(groups, ids, ordered):
    lookup = {ids[g]:min(ids[m] for m in group) for group in groups for g in group}
    if sorted(lookup) != ordered or sum(map(len, groups)) != len(ordered):
        raise ValueError("Reconciliation partition mismatch")
    return np.array([lookup[k] for k in ordered], np.int32)


def encode(obj, genes, ordered, n):
    ids = dict(zip(genes, ordered, strict=True))
    roots = compact(obj.root_groups, ids, ordered)
    clade = dict(zip(ordered, roots, strict=True))
    pairs = []
    for a, b, c in obj.ortholog_pair_confidence:
        i, j = sorted((ids[a], ids[b]))
        if clade[i] == clade[j]:
            pairs.append(2*(n*i+j)+int(c=="high"))
    calls = np.sort(np.asarray(pairs, np.int64))
    if np.any(np.diff(calls//2) <= 0):
        raise ValueError("Duplicate pair")
    return roots, calls


def distance(old, new):
    import dendropy
    from dendropy.calculate import treecompare
    taxa = dendropy.TaxonNamespace()
    def parse(s):
        return dendropy.Tree.get(data=s, schema="newick", rooting="force-unrooted",
                                 preserve_underscores=True, taxon_namespace=taxa)
    a, b = parse(old), parse(new)
    if {x.taxon.label for x in a.leaf_node_iter()} != {x.taxon.label for x in b.leaf_node_iter()}:
        raise ValueError("Changed leaves")
    return int(treecompare.symmetric_difference(a, b))


def reconcile(task):
    family, ordered, names, species, tree_text, payload, n = task
    import dendropy
    tree = dendropy.Tree.get(data=tree_text, schema="newick", rooting="force-rooted", preserve_underscores=True)
    tokens = p._gene_tokens(names)
    def replay(raw):
        gene_tree = p._root_external_gene_tree(raw, tokens, species_tree=tree, gene_species=species,
                                               gene_tree_support_mode="legacy")
        result = p.reconcile_gene_tree(gene_tree, tree, species, family_id=family,
                root_duplication_rule="species_overlap", pair_orthology_rule="positive_paralogy")
        return encode(result, names, ordered, n)
    if not payload:
        result = encode(p._bypass_family(family, tuple(sorted(names)), species), names, ordered, n)
        return result, result, 0
    before = replay(payload[0])
    if payload[1] is None:
        return before, None, None
    return before, replay(payload[1]), distance(*payload)


def run(dest, parts):
    dest.mkdir()
    clock = {}
    with timed(clock, "load"):
        plan, found, receipts = forest(parts)
        base = frozen("qfo")
        files = sorted(x.name for x in (base / "input").iterdir())
        sequences, species = p._load_sequence_data(str(base / "input"), files)
        del sequences
        names = (base / "out" / WORKING / "high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
        spec = parse_species_tree(base / "out" / PHY / "species_tree.rooted.nwk", files)
        tree_text = spec.tree.as_string(schema="newick", suppress_rooting=False, preserve_spaces=True)
        n = len(names)
        record = {t:read(study.parent(t)/"records.json") for t in study.PARENTS}
        baseline = {}
        for t in study.PARENTS:
            with np.load(study.parent(t)/"calls.npz") as z:
                f, calls = z["family"], z["pairs"]
                m = f[calls//n]
                if np.any(m < 0) or np.any(m != f[calls%n]):
                    raise ValueError("Call without matched parent")
                encoded = 2*calls+z["high"].astype(np.int64)
                baseline[t] = z["roots"], [encoded[m==i] for i in range(len(record[t]))]
        tasks, meta = [], []
        for r in plan:
            label, i, family = r["source"], int(r["index"]), r["family"]
            genes = record[label][i]
            k = label, family
            if r["active"] == "True":
                if k not in found:
                    continue
                raw = study.parent(label) / "gene_trees" / (family + ".raw.nwk")
                if digest(raw) != r["fasttree"]:
                    raise ValueError("Unverifiable FastTree")
                data = (raw.read_text(), found[k].read_text() if found[k] else None)
            else:
                data = None
            subset = tuple(names[j] for j in genes)
            meta.append((label, i, family, genes, data is not None))
            tasks.append((family, genes, subset, {g:species[g] for g in subset}, tree_text, data, n))
    summaries, old_pairs, new_pairs = [], [], []
    family = np.full(n, -1, np.int32)
    orig, alt = (np.arange(n, dtype=np.int32) for _ in range(2))
    with timed(clock, "replay"):
        with ProcessPoolExecutor(task_cpus(), mp_context=multiprocessing.get_context("spawn")) as pool:
            for item, result in zip(meta, pool.map(reconcile, tasks), strict=True):
                t, i, name, genes, active = item
                old, new, rf = result
                if (np.any(family[genes] != -1) or not np.array_equal(old[0], baseline[t][0][genes])
                        or not np.array_equal(old[1], baseline[t][1][i])):
                    raise ValueError("Frozen FastTree calls did not match: "+t+" "+name)
                row = dict(source=t, index=i, parent=name, size=len(genes), active=active, matched=True,
                           complete=new is not None, fasttree=len(old[1]), unrooted_rf=rf)
                if new is not None:
                    family[genes] = len(summaries)
                    orig[genes], alt[genes] = old[0], new[0]
                    old_pairs.append(old[1])
                    new_pairs.append(new[1])
                    shared = len(np.intersect1d(old[1]//2, new[1]//2, assume_unique=True))
                    row.update(iqtree=len(new[1]), shared=shared, original_only=len(old[1])-shared,
                               new_only=len(new[1])-shared, root_change=not np.array_equal(old[0], new[0]))
                summaries.append(row)
                if len(summaries)%25==0:
                    print("verified", len(summaries), flush=True)
    table(dest/"families.tsv", summaries)
    pair_sets = {}
    for key, part in (("control", old_pairs), ("alternative", new_pairs)):
        vector = np.sort(np.concatenate(part))
        if np.any(np.diff(vector//2) <= 0):
            raise ValueError("Inconsistent tree encoding")
        pair_sets[key] = vector//2
        pair_sets[key+"_high"] = (vector%2 == 1)
    np.savez_compressed(dest/"forest.npz", family=family, original=orig, alternative_roots=alt, **pair_sets)
    if receipts != forest(parts)[2]:
        raise ValueError("Changed sources")
    write(dest/"verified.json", dict(dataset="qfo", job=os.environ["SLURM_JOB_ID"], clock=clock, parts=parts,
          code=digest(__file__), parents=receipts, files={p.name:digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    run(REC/"results"/sys.argv[1], int(sys.argv[2]))
