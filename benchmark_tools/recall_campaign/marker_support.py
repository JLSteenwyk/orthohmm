"""R181. Can failed marker selection be repaired by redundant, observed HMM evidence?"""
from collections import Counter, defaultdict
from itertools import combinations
import os
from pathlib import Path
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import recovery_evidence as rec
from orthohmm.accuracy import load_accuracy_checkpoint
from orthohmm.search.sequences import SequenceStore
from common import ARCHIVE, HERE, REC, WORKING, digest, labels, read, read_groups, timed, write
from panel import rows
from report import table
from sim_cli import case_inputs, sim


def minimum_support(taxa, sources):
    """Exact minimum number of independent sources spanning any nontrivial taxon cut."""
    if not 2 <= taxa <= 16:
        raise ValueError("Only for small simulations")
    cuts = np.arange(1, 1 << (taxa-1), dtype=np.int64)
    support = np.zeros(len(cuts), np.int32)
    incident = np.zeros(taxa, np.int32)
    # Several cliques from the same original family contribute at most one
    # vote, and separate cliques do not become a longer inferred marker.
    unique = Counter(tuple(sorted({sum(1 << int(t) for t in set(sp)) for sp in group}))
                     for group in sources)
    for spans, count in unique.items():
        across = np.zeros(len(cuts), bool)
        taxa_present = 0
        for bits in spans:
            if bits < 1 or bits >= 1 << taxa or not bits & (bits-1):
                raise ValueError("Marker requires two or more taxa")
            taxa_present |= bits
            overlap = cuts & bits
            across |= (overlap != 0) & (overlap != bits)
        support[across] += count
        for i in range(taxa):
            incident[i] += count * ((taxa_present >> i) & 1)
    return int(support.min()), int(incident.min())


def independent(markers, original, sp):
    # Collapse sources transitively if they share any original candidate.
    parents = list(range(len(markers)))
    def find(i):
        while i != parents[i]:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i
    seen = {}
    for i, genes in enumerate(markers):
        for source in {original[g] for g in genes}:
            j = seen.setdefault(source, i)
            parents[find(i)] = find(j)
    by_source = defaultdict(list)
    for i, genes in enumerate(markers):
        by_source[find(i)].append(sp[genes])
    return list(by_source.values())


def cliques(sp, hits, lengths):
    h = rec.leaders(sp, hits)
    neighbors = defaultdict(set)
    order = []
    for i in range(len(sp)):
        for k in range(h.offsets[i], h.offsets[i+1]):
            j = int(h.target[k])
            if j <= i or sp[i] == sp[j]:
                continue
            reverse = rec._find(sp, h, j, sp[i])
            if reverse < 0 or h.target[reverse] != i:
                continue
            strength = min(h.score[k], h.score[reverse])
            if strength <= 0:
                continue
            margin = 1.-max(h.runner_up[k]/h.score[k], h.runner_up[reverse]/h.score[reverse])
            if margin < .15 or min(lengths[i], lengths[j]) < .75*max(lengths[i], lengths[j]):
                continue
            neighbors[i].add(j)
            neighbors[j].add(i)
            order.append((-strength, i, j))
    group = [[i] for i in range(len(sp))]
    for _, i, j in sorted(order):
        left, right = group[i], group[j]
        if left is right or any(y not in neighbors[x] for x in left for y in right):
            continue
        merge = sorted(left + right)
        for gene in merge:
            group[gene] = merge
    return [part for i,part in enumerate(group) if part[0] == i and len(part) > 1], order


def summarize(markers, original, sp):
    if any(len(m) != len(set(sp[m])) for m in markers):
        raise ValueError("Repeated species in marker")
    if sum(map(len, markers)) != len({g for m in markers for g in m}):
        raise ValueError("Marker gene reuse")
    sources = independent(markers, original, sp)
    taxa = int(sp.max())+1
    support, least = minimum_support(taxa, sources)
    return dict(markers=len(markers), sources=len(sources), longest=max(map(len, markers), default=0),
                core=sum(2*len(part) >= taxa for part in markers), minimum_taxon=least,
                minimum_cut=support, admissible=support >= 3 and least >= 3)


def connected(n, links):
    components = np.arange(n)
    for i, j in links:
        components[components == components[j]] = components[i]
    return len(np.unique(components))


def case(root, row, stage):
    base = root / "out" / WORKING
    names, sp, x, y, score = load_accuracy_checkpoint(base/"high_sensitivity_checkpoint")
    ids = {g:i for i,g in enumerate(names)}
    groups = list(read_groups(base/"phylogeny_candidate_superfamilies.txt", ids))
    original = labels(groups, len(names))
    sp = np.asarray(sp, np.int32)
    files = sorted(p.name for p in (root/"input").iterdir())
    store = SequenceStore.from_fasta_directory(root/"input", files)
    lengths = np.zeros(len(ids), np.int32)
    for _,name,length in store.get_gene_lengths():
        lengths[ids[name]] = length
    taxa = len(files)
    if np.any(lengths == 0) or len(np.unique(sp)) != taxa:
        raise ValueError("Invalid encoded universe")
    single = [g for g in groups if len(g) > 1 and len(g) == len(set(sp[g]))]
    clique, mutual = cliques(sp, (x,y,score), lengths)
    occupied = {i for part in single for i in part}
    augmented = single + [g for g in clique if occupied.isdisjoint(g)]
    components = dict(taxa=taxa, any_hit=connected(taxa, set(zip(sp[x],sp[y]))),
        qualified=connected(taxa, {(sp[i],sp[j]) for _,i,j in mutual}),
        families=connected(taxa, {(sp[m[0]],sp[i]) for m in groups for i in m[1:]}))
    inventory = {"single":single, "clique":clique, "combined":augmented}
    result = {label: summarize(markers, original, sp) for label,markers in inventory.items()}
    # Labels, species tree truth, and held-out scores are never supplied to formation.
    case_name, truth, records, owners, _ = case_inputs(row, stage)
    if set(owners) != set(ids) or any(digest(root/"input"/Path(r["absolute_path"]).name)
                                      != r["sha256"] for r in records):
        raise ValueError("Unverified input")
    positives = {tuple(sorted((ids[a],ids[b]))) for a,b in truth["ortholog_pairs"]}
    for label, markers in inventory.items():
        calls = {tuple(sorted(pair)) for m in markers for pair in combinations(m,2)}
        result[label].update(tp=len(calls & positives), fp=len(calls - positives))
    return [dict(stage=stage, case=case_name, marker_rule=k, **components, **v) for k,v in result.items()], inventory


def failures():
    for stage, file, tag in (("dev","R034_scores","R034?-dev"), ("validation","R102_scores","R102p*-validation"),
                             ("stress","R173_attempts","R173bp*-stress")):
        records = sim.cases(ARCHIVE) if stage == "dev" else read(REC/f"simulation/{stage}/verified.json")["datasets"]
        for entry in rows(HERE/(file+".tsv")):
            if entry["mode"] != "phy" or entry["status"] == "complete":
                continue
            name = entry["case"]
            row, = (r for r in records if f"{r['condition']}_{r['seed']}" == name)
            choices = [q for q in (REC/"results").glob(f"{tag}/{name}") if
                       (q/("status.json" if stage=="stress" else "phy.json")).is_file()]
            folder, = choices
            if stage != "stress":
                folder = folder/"phy"
            if entry["reason"] not in (folder/"native.log").read_text():
                raise ValueError("Changed failure classification")
            yield folder,row,stage


def run(dest):
    dest.mkdir()
    clock = {}
    output = []
    for folder,row,stage in failures():
        with timed(clock, folder.parent.name if stage!="stress" else folder.name):
            result, markers = case(folder, row, stage)
            output.extend(result)
            write(dest/(result[0]["case"]+".json"), markers)
    if Counter(r["stage"] for r in output) != {"dev":9, "validation":12, "stress":12}:
        raise ValueError("Missing failure")
    table(dest/"markers.tsv",output)
    write(dest/"verified.json",dict(dataset="failed", clock=clock, job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__), files={p.name:digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    import sys
    run(REC/f"results/{sys.argv[1]}")
