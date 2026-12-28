"""R964. Count ambiguous representative slots before looking at labels."""
from collections import Counter
import hashlib
import os
import shutil
import sys

import numpy as np

import second_opportunities as source
from common import HERE, REC, digest, task_cpus, write
from report import table
from stress_cli import validate
from validation_register import records


RULES = ("original", "inclusive", "interior", "opposite", "all")
PROTOCOL = HERE/"MEDIAN_BOUNDARY.md"


def fingerprint(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(str((a.shape, a.dtype.str)).encode("ascii"))
        h.update(np.ascontiguousarray(a).view(np.uint8))
    return h.hexdigest()


def masks(groups, sp, lengths):
    if (groups.shape != sp.shape or sp.shape != lengths.shape or groups.ndim != 1
            or not len(sp) or min(groups.min(), sp.min()) < 0 or lengths.min() < 1
            or sorted(np.unique(sp)) != list(range(int(sp.max())+1))):
        raise ValueError("Invalid group, species or length")
    n, richness, bits = source.families.composition(groups, sp)
    active = np.flatnonzero((n[groups] > 1) & (richness[groups] <= sp.max()))
    by_len = active[np.lexsort((lengths[active], groups[active]))]
    start = np.flatnonzero((n > 1) & (richness <= sp.max()))
    count = n[start]
    first = count.cumsum()-count
    middle = lengths[by_len[first+count//2]].astype(np.int64)
    dist = np.abs(lengths[by_len].astype(np.int64)-np.repeat(middle, count))
    order = np.lexsort((by_len, dist, groups[by_len]))
    cutoff = dist[order[first+np.minimum(2, count-1)]]
    boundary = np.repeat(cutoff, count)
    hits = np.bincount(groups[by_len[dist <= boundary]], minlength=len(n))
    selected = {key: np.zeros(len(sp), bool) for key in RULES}
    take = np.arange(len(order))-np.repeat(first, count) < 3
    other = np.lexsort((-by_len, dist, groups[by_len]))
    selected["original"][by_len[order[take]]] = True
    selected["inclusive"][by_len[dist <= boundary]] = True
    unique = hits[groups[by_len]] <= 3
    selected["interior"][by_len[(dist < boundary) | ((dist == boundary) & unique)]] = True
    selected["opposite"][by_len[other[take]]] = True
    selected["all"][by_len] = True
    original, taxa = source.families.representatives(groups, sp, lengths)
    if (not np.array_equal(by_len[order[take]], original)
            or not np.array_equal(bits[groups[original]], taxa)):
        raise ValueError("Different original queries")
    rank = np.full(len(sp), -1, np.int32)
    rank[original] = (np.arange(len(order))-np.repeat(first, count))[take]
    return selected, bits, richness, rank


def audit(groups, sp, lengths, selected):
    """Check sets by direct sorting; summarize families without exporting names."""
    roster = {}
    for i, g in enumerate(groups):
        roster.setdefault(int(g), []).append(i)
    width = len(set(sp))
    profiles = Counter()
    checked = {k: np.zeros(len(sp), bool) for k in RULES}
    for family in roster.values():
        missing = width-len({sp[i] for i in family})
        if not missing or len(family) < 2:
            continue
        middle = sorted(int(lengths[i]) for i in family)[len(family)//2]
        distance = {i: abs(int(lengths[i])-middle) for i in family}
        forward = sorted(family, key=distance.get)
        opposite = sorted(reversed(family), key=distance.get)
        b = distance[forward[:3][-1]]
        inner = [i for i in family if distance[i] < b]
        full = [i for i in family if distance[i] <= b]
        profiles[len(family), missing, len(inner), len(full)-len(inner),
                 min(3, len(family))-len(inner), b] += 1
        checked["original"][forward[:3]] = True
        checked["opposite"][opposite[:3]] = True
        checked["all"][family] = True
        checked["inclusive"][full] = True
        checked["interior"][full if len(full) <= 3 else inner] = True
    if set(selected) != set(checked) or any(not np.array_equal(checked[k], selected[k]) for k in checked):
        raise ValueError("Representative membership mismatch")
    return [dict(size=n, missing=m, inside=a, tied=t, slots=k, distance=b, families=v)
            for (n, m, a, t, k, b), v in sorted(profiles.items())]


def details(selected, groups, sp, lengths, richness):
    width = int(sp.max())+1
    missing = width-richness[groups]
    old = selected["original"]
    for rule, keep in selected.items():
        taxon = groups[keep].astype(np.int64)*width+sp[keep]
        sizes = np.bincount(groups[keep])
        yield dict(rule=rule, queries=int(keep.sum()), requests=int(missing[keep].sum()),
                   residues=int(lengths[keep].sum()), requested_residues=int(lengths[keep]@missing[keep]),
                   source_families=int(np.count_nonzero(sizes)), source_taxa=len(np.unique(taxon)),
                   max_reps=int(sizes.max(initial=0)), added=int((keep & ~old).sum()),
                   dropped=int((old & ~keep).sum()), fingerprint=fingerprint(keep))


def check_scores(q, t, score, allowed, groups, sp, bits):
    if (len(q) != len(t) or len(t) != len(score) or q.min(initial=0) < 0
            or t.min(initial=0) < 0 or max(q.max(initial=0), t.max(initial=0)) >= len(sp)
            or not allowed[q].all() or not np.isfinite(score).all()):
        raise ValueError("Unexpected query, target or score")
    taxon = sp[t].astype(np.int64)
    if (np.any(bits[groups[q], taxon//64] & (np.uint64(1) << (taxon % 64).astype(np.uint64)))
            or len(np.unique(q.astype(np.int64)*(sp.max()+1)+taxon)) != len(t)):
        raise ValueError("Repeated or occupied species")


def prepare(ds):
    from types import SimpleNamespace
    from common import WORKING, frozen
    checkpoint = frozen(ds)/"out"/WORKING/"high_sensitivity_checkpoint"
    names = (checkpoint/"gene_names.txt").read_text().splitlines()
    sp = np.load(checkpoint/"gene_to_species.npy")
    ids = {name: i for i, name in enumerate(names)}
    if len(ids) != len(sp) or names != sorted(ids):
        raise ValueError("Unexpected order")
    d = SimpleNamespace(name=ds, sp=sp, ids=ids, names=names, checkpoint=checkpoint, n=len(sp))
    groups = np.load(source.artifact("R001", ds, "seq.npy"))
    with np.load(source.artifact("R003", ds, "trace.npz")) as z:
        lengths = z["lengths"].astype(np.int32)
    return d, groups, lengths


def evidence(d, groups, selected, bits, rank):
    pre = np.load(source.artifact("R001", d.name, "pre_refine.npy"))
    single = (np.bincount(groups)[groups] == 1) & (np.bincount(pre)[pre] == 1)
    rank[single] = 3
    rank[selected["all"] & ~selected["original"]] = 4
    searches, rows = {}, []
    width = int(d.sp.max())+1
    for run in ("R053", "R061"):
        folder, meta, searches[run] = source.verified(run, d.name)
        extra = run == "R061"
        if (meta["word"] != 6 or meta["cap"] != 32 or meta["extended"] != extra
                or meta["source"] != digest(HERE/"maskpilot.c")
                or sorted(r["taxon"] for r in meta["stats"]) != list(range(width))):
            raise ValueError("Unmatched pilot settings")
        ask = rank >= 3 if extra else selected["original"]
        for item in meta["stats"]:
            taxon = item["taxon"]
            occupied = bits[:, taxon//64] & (np.uint64(1) << np.uint64(taxon % 64))
            if (np.count_nonzero(ask & (occupied[groups] == 0)) != item["queries"]
                    or not 0 <= item["hits"] <= item["n"] <= item["queries"]):
                raise ValueError(("Changed taxon schedule", run, taxon))
        with np.load(folder/"novel.npz") as z:
            q, t, score = z["x"], z["y"], z["score"]
            if not np.array_equal(z["representative"], rank[q]) or np.any(z["rank"] != 1):
                raise ValueError("Wrong priority")
        check_scores(q, t, score, ask, groups, d.sp, bits)
        rows.append((q, t, score))
    eligible = tuple(np.concatenate(parts) for parts in zip(*rows, strict=True))
    keep = selected["all"][eligible[0]]
    return tuple(a[keep] for a in eligible), searches


def trial(d, groups, lengths):
    selected, bits, richness, rank = masks(groups, d.sp, lengths)
    with np.load(source.verified("R832", d.name)[0]/"matrix.npz") as z:
        if not np.array_equal(np.sort(z["genes"]), np.flatnonzero(selected["original"])):
            raise ValueError("Different R832 representative set")
    (q, t, score), searches = evidence(d, groups, selected, bits, rank)
    work = []
    for row in details(selected, groups, d.sp, lengths, richness):
        used = selected[row["rule"]][q]
        work.append(dict(**row, novel=int(used.sum()), scores=fingerprint(q[used], t[used], score[used])))
    base, = records("R832_design", dataset=d.name)
    if any(int(base[k]) != work[0][k] for k in ("queries", "requests", "novel")):
        raise ValueError("Different R832 counts")
    return selected, bits, (q, t, score), work, searches


def require(ds, work):
    folder, rec, stamp = source.verified("R964", ds)
    if (rec["script"] != digest(__file__) or rec["protocol"] != digest(PROTOCOL)
            or rec["requests"] != work):
        raise ValueError("Different query design")
    return stamp


def run(label):
    if task_cpus() != 1 or shutil.disk_usage(REC).free < 200*2**30:
        raise ValueError("Resources")
    validate()
    ds = label.split("-")[1]
    dest = REC/"results"/label
    dest.mkdir()
    d, groups, lengths = prepare(ds)
    selected, _, _, work, searches = trial(d, groups, lengths)
    profiles = audit(groups, d.sp, lengths, selected)
    table(dest/"work.tsv", work)
    table(dest/"profiles.tsv", profiles)
    validate()
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], script=digest(__file__),
          protocol=digest(PROTOCOL), searches=searches, requests=work,
          files={p.name: digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    run(sys.argv[1])
