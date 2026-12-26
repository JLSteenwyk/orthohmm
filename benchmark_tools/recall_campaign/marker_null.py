"""R182. Missing-component HMM scoring with within-protein permutation controls."""
from collections import defaultdict
from dataclasses import replace
from itertools import combinations
import os
import sys

import numpy as np
from marker_support import failures, summarize, case_inputs, load_accuracy_checkpoint, labels, read_groups
from marker_ceiling import components
from rescue_search import en, SpeciesSequences
from common import REC, WORKING, digest, read, write, timed, task_cpus
from report import table

DRAWS = 10
SEED = 73261991


def shuffled(batch, rng):
    seq = batch.flat_sequences.copy()
    for i,n in zip(batch.offsets, batch.lengths):
        rng.shuffle(seq[i:i+n])
    return replace(batch, flat_sequences=seq)


def matrix(query, target, cpu):
    n, m = len(query.ids), len(target.ids)
    x = np.repeat(np.arange(n, dtype=np.int32), m)
    y = np.tile(np.arange(m, dtype=np.int32), n)
    pairs = np.column_stack((x,y))
    if int(query.lengths.sum()) > 2**21 or len(pairs) > 2**20:
        raise ValueError("For small diagnostic proteomes only")
    raw = en._score_block(query, target, pairs, en.get_matrix("BLOSUM62"),
                          en.get_background_freqs("BLOSUM62"), 64, cpu, False)
    e = en.batch_estimate_evalues(raw, query.lengths[x], int(target.lengths.sum()),
                                 *en.get_ka_params("BLOSUM62"))
    return raw.reshape(n,m), e.reshape(n,m)


def winners(score):
    second = (np.partition(score, -2, axis=1)[:,-2] if score.shape[1] >= 2
              else np.zeros(len(score)))
    best = score.max(axis=1)
    return score.argmax(axis=1), (best > 0) & (second <= .85*best)


def searches(a, b, cpu):
    ab, ea = matrix(a,b,cpu)
    ba, eb = matrix(b,a,cpu)
    scale = np.sqrt(a.lengths[:,None].astype(float)*b.lengths)
    qa, qb = ab/scale, ba/scale.T
    i, good_a = winners(qa)
    j, good_b = winners(qb)
    keep = (j[i] == np.arange(len(i))) & good_a & good_b[i]
    keep &= np.minimum(a.lengths,b.lengths[i]) >= .75*np.maximum(a.lengths,b.lengths[i])
    x = np.flatnonzero(keep)
    y = i[x]
    # Both directions have to be convincing. Retain ties as a block.
    evidence = np.maximum(ea[x,y], eb[y,x])
    confidence = -np.log10(np.maximum(evidence, 1e-299))
    return x,y,confidence,qa,qb,ea,eb


def limit(positive, null, draws=DRAWS):
    """Descriptive null calibration, not a formal bound for paralogs."""
    if not len(positive):
        return None
    cut = np.unique(positive)
    n = len(positive) - np.searchsorted(np.sort(positive),cut)
    m = len(null) - np.searchsorted(np.sort(null),cut)
    selected = cut[(m+1)/(draws*n) <= .01]
    return float(selected.min()) if len(selected) else None


def formation(groups, genes, edges):
    """Join only distinct source markers; one edge per input family."""
    part = labels(groups,len(genes))
    selection = {i:g for i,g in enumerate(groups) if len(g) == len(set(genes[g]))}
    used = set()
    links = []
    for strength,x,y in sorted(edges, key=lambda a: (-a[0],a[1],a[2])):
        i,j = int(part[x]), int(part[y])
        if i == j or i in used or j in used:
            continue
        left = selection.get(i, [x])
        right = selection.get(j, [y])
        if set(genes[left]) & set(genes[right]):
            continue
        joined = left + right
        used.update((i,j))
        links.append(joined)
    prior = [g for k,g in selection.items() if k not in used and len(g) > 1]
    return prior + links, len(links)


def evaluate(folder, row, stage, dest):
    source = folder/"out"/WORKING
    names, sp, old_x, old_y, old_s = load_accuracy_checkpoint(source/"high_sensitivity_checkpoint")
    sp = np.array(sp, np.int32)
    ids = {v:i for i,v in enumerate(names)}
    groups = list(read_groups(source/"phylogeny_candidate_superfamilies.txt", ids))
    original = labels(groups,len(sp))
    comp = components(groups, sp)
    batches = [SpeciesSequences.from_fasta(f, f.name) for f in sorted((folder/"input").iterdir())]
    labels_by_gene = [np.array([ids[g] for g in b.ids]) for b in batches]
    if sorted(k for genes in labels_by_gene for k in genes) != list(range(len(ids))):
        raise ValueError("Changed input")
    previous = {(int(x),int(y)):float(s) for x,y,s in zip(old_x,old_y,old_s)
                if comp[sp[x]] != comp[sp[y]]}
    seen = set()
    sets = defaultdict(list)
    draws = defaultdict(list)
    cpu = task_cpus()
    scored = 0
    significant = 0
    for ia, ib in combinations(range(len(batches)),2):
        a, b = batches[ia], batches[ib]
        i, j = labels_by_gene[ia], labels_by_gene[ib]
        ga, gb = sp[i[0]], sp[j[0]]
        if not np.all(sp[i] == ga) or not np.all(sp[j] == gb):
            raise ValueError("Inconsistent species labels")
        ca, cb = sorted((int(comp[ga]),int(comp[gb])))
        if ca == cb:
            continue
        scored += 2*len(i)*len(j)
        x,y,confidence,qa,qb,ea,eb = searches(a,b,cpu)
        for first,second,score,e in ((i,j,qa,ea), (j,i,qb,eb)):
            r,s = np.nonzero(e < 1e-4)
            significant += len(r)
            for z,w in zip(r,s):
                key = int(first[z]), int(second[w])
                if key in previous:
                    if previous[key] != score[z,w]:
                        raise ValueError("HMM score drift")
                    seen.add(key)
        sets[ca,cb].extend(zip(confidence.tolist(), i[x].tolist(), j[y].tolist()))
        # Same shuffled proteome in both scoring directions of a reciprocal comparison.
        # Use the same permutation when comparing that species to multiple partners.
        for k in range(DRAWS):
            rng = np.random.default_rng([SEED, ib, k])
            decoy = shuffled(b, rng)
            null = searches(a,decoy,cpu)[2]
            draws[ca,cb].extend(null.tolist())
    if seen != previous.keys():
        raise ValueError("Missing prior HMM hits")
    arms = defaultdict(list)
    table_rows = []
    for pair in sorted(sets):
        target = sets[pair]
        null = np.array(draws[pair])
        observed = np.array([e[0] for e in target])
        threshold = limit(observed, null)
        table_rows.append(dict(first=pair[0],second=pair[1],targets=len(observed),
                          null=len(null),threshold=threshold))
        arms["strict"].extend(v for v in target if v[0] > 4)
        arms["calibrated"].extend(v for v in target if threshold is not None and v[0]>=threshold)
    proposals = {}
    for tag, links in arms.items():
        selected, count = formation(groups, sp, links)
        proposals[tag] = (selected, count, summarize(selected, original, sp))
    # Scores below use known histories; construction above does not.
    name, truth, records, owners, _ = case_inputs(row, stage)
    if set(owners) != set(ids) or any(digest(folder/"input"/r["path"].split("/")[-1]) != r["sha256"] for r in records):
        raise ValueError("Inputs changed")
    positives = {tuple(sorted((ids[a],ids[b]))) for a,b in truth["ortholog_pairs"]}
    write(dest/(name+".json"),dict(sources=table_rows,markers={k:v[0] for k,v in proposals.items()}))
    np.savez_compressed(dest/(name+".npz"), **{f"target_{a}_{b}":np.asarray(sets[a,b]) for a,b in sets},
                        **{f"null_{a}_{b}":np.asarray(draws[a,b]) for a,b in draws})
    result = []
    for tag, (markers, count, summary) in proposals.items():
        eligible = {tuple(sorted((i,j))) for m in markers for i,j in combinations(m,2) if comp[sp[i]]!=comp[sp[j]]}
        result.append(dict(stage=stage,case=name,rule=tag,components=len(set(comp)),scored=scored,
             previous=len(previous),significant=significant,proposals=len(arms[tag]),joins=count,
             **summary, bridge_tp=len(eligible & positives), bridge_fp=len(eligible - positives)))
    return result


def run(dest):
    dest.mkdir()
    clock = {}
    output = []
    if not en.is_c_available():
        raise ValueError("Require native scorer")
    for folder,row,stage in failures():
        name = f"{row['condition']}_{row['seed']}"
        with timed(clock, name):
            output.extend(evaluate(folder,row,stage,dest))
    if len(output)!=22:
        raise ValueError("Incomplete marker panel")
    table(dest/"calibration.tsv",output)
    write(dest/"verified.json",dict(dataset="failed",clock=clock,job=os.environ["SLURM_JOB_ID"],
          seed=SEED,draws=DRAWS,source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    run(REC/f"results/{sys.argv[1]}")
