"""Measure direct evidence, full-graph opportunities and endpoint-specific attrition separately."""
import argparse
import os

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from common import REC, digest, read, write, equivalent, timed
from reference import Dataset, packed, contains
from report import table
from scores import Outcome, group_stats, fragmentation


def checked(folder, name, key):
    if digest(folder / name) != read(folder / "verified.json")[key]:
        raise ValueError(f"Changed {folder.name}/{name}")
    return dict(np.load(folder / name)) if name.endswith(".npz") else np.load(folder / name)


def direct_support(ref, trace):
    x, y = ref.x, ref.y
    n = len(trace["x"])//2
    keys = packed(trace["x"][:n], trace["y"][:n], ref.n)
    ii = np.searchsorted(keys, ref.keys)
    if not np.array_equal(keys[ii[ref.present]], ref.keys[ref.present]):
        raise ValueError("Missing search row")
    ii[~ref.present] = 0
    jj = ii+n

    def any_dir(a):
        return ref.present & (a[ii] | a[jj])

    rank = trace["rank"]
    support = dict(present=ref.present, eligible=ref.eligible,
                   shared=any_dir(trace["shared"] > 0), four=any_dir(trace["shared"] >= 4),
                   usable=any_dir(trace["usable"] >= 4), shortlist=any_dir(rank > 0),
                   selected=any_dir((rank > 0) & (rank <= 100)),
                   positive_score=any_dir((rank > 0) & (rank <= 100) & (trace["raw"] > 0)),
                   significant=any_dir(trace["found"] > 0),
                   bidirectional=ref.present & (trace["found"][ii] > 0) & (trace["found"][jj] > 0),
                   top=any_dir(trace["winner"]), reciprocal=ref.present & trace["winner"][ii] & trace["winner"][jj],
                   would_pass=any_dir(trace["evalue"] < 1e-4))
    threshold = np.minimum(trace["threshold"][x], trace["threshold"][y])
    support["edge"] = support["significant"] & (np.maximum(trace["found"][ii], trace["found"][jj]) >= threshold)
    return support


def graph_layers(d, base, support):
    rb = dict(np.load(base / "rbnh.npz"))
    graph = coo_matrix((np.ones(len(rb["x"]), np.uint8), (rb["x"], rb["y"])), shape=(d.n, d.n))
    components = connected_components(graph, directed=False, return_labels=True)[1]
    keys = np.sort(packed(rb["x"], rb["y"], d.n))
    for ref in d.refs:
        ev = support[ref.name]
        if not np.array_equal(ev["edge"], ref.present & contains(keys, ref.keys)):
            raise ValueError("RBNH threshold mismatch")
        ev["connected"] = ref.present & (components[ref.x] == components[ref.y])
    del keys, graph
    for key in ("expansion", "first_singletons", "last_singletons"):
        edges = np.load(base / (key + ".npz"))
        order = np.sort(packed(edges["x"], edges["y"], d.n))
        for ref in d.refs:
            support[ref.name][key] = ref.present & contains(order, ref.keys)
    hits, seeds = dict(np.load(base / "profile_hits.npz")), np.load(base / "multipass.npy")
    for phase in ("profile_hit", "profile_floor"):
        keep = hits["score"] >= hits["floor"][hits["profile"]] if phase == "profile_floor" else slice(None)
        codes = np.sort(hits["gene"][keep].astype(np.int64) * d.n + hits["profile"][keep])
        for ref in d.refs:
            a, b = ref.x, ref.y
            support[ref.name][phase] = ref.present & (
                contains(codes, a.astype(np.int64)*d.n + seeds[b]) |
                contains(codes, b.astype(np.int64)*d.n + seeds[a]))
    return components


def evidence_table(ref, ev):
    groups = {
        "search": ["present", "eligible", "shared", "four", "usable", "shortlist", "selected", "positive_score", "significant"],
        "edge": ["significant", "edge", "connected"],
        "best": ["significant", "top", "reciprocal"],
        "other": ["bidirectional", "would_pass", "first_singletons", "profile_hit", "profile_floor",
                  "expansion", "last_singletons"],
    }
    rows = []
    for block, names in groups.items():
        prior = ref.positive.copy()
        for stage in names:
            if block == "other":
                prior = ref.positive.copy()
            current = ref.positive & ev[stage]
            if stage not in ("present", "eligible"):
                current &= ref.eligible
            negative = int((~ref.positive & ref.eligible & ev[stage]).sum()) if ref.macro else None
            rows.append(dict(endpoint=ref.name, block=block, stage=stage, before=int(prior.sum()),
                             available=int(current.sum()), raw_fraction=float(current.sum()/ref.positive.sum()),
                             lost=int((prior & ~current).sum()), gained=int((current & ~prior).sum()),
                             negative_support=negative))
            prior = current
    return rows


def causes(ref, ev, predictions):
    final = predictions["final"].tp
    missing = ref.positive & ~final
    pre = predictions["pre_refine"].tp
    seq = predictions["seq"].tp
    cand = predictions["candidate"].tp
    # Partition missed positives by latest stage at which they co-occurred;
    # the direct-search deficit is a distinct, overlapping diagnostic.
    stages = [("not_in_input", ~ref.present), ("within_species", ~ref.eligible),
              ("membership", predictions["root"].tp), ("root_split", predictions["events"].tp),
              ("duplication", cand), ("copy_or_refinement", pre), ("transient_cluster",
              predictions["multipass"].tp | predictions["profile"].tp | predictions["initial"].tp),
              ("different_leiden", ev["connected"]), ("discarded_edge", ev["significant"]),
              ("missed_candidate_passes_hmm", ev["would_pass"]), ("insufficient_direct_score", ref.positive)]
    if (seq & ~cand).any() or (final & ~cand).any():
        raise ValueError("Candidate containment broken")
    rows, left = [], missing.copy()
    for reason, mask in stages:
        selected = left & mask
        rows.append(dict(endpoint=ref.name, reason=reason, count=int(selected.sum()),
                         fraction=float(selected.sum()/missing.sum()), direct=int((selected & ev["significant"]).sum()),
                         would_pass=int((selected & ev["would_pass"]).sum()),
                         reciprocal=int((selected & ev["reciprocal"]).sum()),
                         edge=int((selected & ev["edge"]).sum()), profile=int((selected & ev["profile_hit"]).sum())))
        left &= ~mask
    if left.any():
        raise ValueError("Incomplete localization")
    return rows


def summary(ref, ev, outcomes):
    before = None
    rows = []
    for stage, out in outcomes.items():
        s = dict(endpoint=ref.name, stage=stage, **out.summary,
                 available=int(ref.positive.sum()), indirect_tp=int((out.tp & ~ev["significant"]).sum()),
                 outside_rbnh_component=int((out.tp & ~ev["connected"]).sum()))
        if before is not None:
            s.update(out.change(before))
        rows.append(s)
        before = out
    return rows


def main(dataset, dest):
    dest.mkdir(parents=True)
    clock = {}
    r1, r2, r3, r4 = [REC / f"results/R00{i}-{dataset}" for i in (1, 2, 3, 4)]
    with timed(clock, "inventory"):
        replay = read(r1 / "replay.json")
        if not replay["membership_verified"] or not all(
                digest(r1 / k) == v for k, v in replay["files"].items()):
            raise ValueError("Replay not verified")
        pairs = checked(r2, "pairs.npy", "pair_keys_sha")
        trace = checked(r3, "trace.npz", "trace")
        trees = checked(r4, "layers.npz", "sha")
        data = Dataset(dataset)
    with timed(clock, "direct"):
        support = {r.name: direct_support(r, trace) for r in data.refs}
        graph_layers(data, r1, support)
    with timed(clock, "partitions"):
        groups = {k: np.load(r1 / (k + ".npy")) for k in ("initial", "multipass", "profile", "pre_refine", "seq")}
        if not equivalent(groups["seq"], data.groups("seq")):
            raise ValueError("Sequence partition changed")
        groups.update(candidate=data.groups("candidate"), root=trees["root"], final=data.groups("phy"))
        stats = [dict(stage=k, **group_stats(v, data.sp)) for k, v in groups.items()]
        table(dest / "groups.tsv", stats)
    evidence, flow, lost, frag = [], [], [], []
    with timed(clock, "endpoint"):
        for ref in data.refs:
            ev = support[ref.name]
            outcomes = {}
            for k, v in groups.items():
                if k == "root":
                    # Before enforcing root-HOG or satellite constraints. For OG
                    # endpoints tree branches have not yet assigned a group.
                    if ref.qfo:
                        events = (trees["codes"] <= 2) | (trees["codes"] == 5)
                        outcomes["events"] = Outcome(ref, pairs=trees["keys"][events])
                    else:
                        outcomes["events"] = outcomes["candidate"]
                if ref.qfo and k in ("root", "final"):
                    use = pairs if k == "final" else trees["keys"][trees["postroot"]]
                    outcomes[k] = Outcome(ref, pairs=use)
                else:
                    outcomes[k] = Outcome(ref, groups=v)
                if ref.groups:
                    frag.append(dict(endpoint=ref.name, stage=k, **fragmentation(ref, v)))
            for k, arm in (("seq", "seq"), ("final", "phy")):
                info = read(r2 / "verified.json")["arms"][arm]["endpoints"][ref.name]
                if any(outcomes[k].summary[m] != info[m] for m in ("precision", "recall", "f1", "tp", "fp", "fn")):
                    raise ValueError("Frozen endpoint mismatch")
            evidence.extend(evidence_table(ref, ev))
            flow.extend(summary(ref, ev, outcomes))
            lost.extend(causes(ref, ev, outcomes))
            orig = {k: v.pred for k, v in outcomes.items()}
            ii = np.minimum(np.searchsorted(trees["keys"], ref.keys), len(trees["keys"])-1)
            event = np.where(trees["keys"][ii] == ref.keys, trees["codes"][ii], 0)
            np.savez(dest / (ref.name + ".npz"), **ev, **orig, lca=event, x=ref.x, y=ref.y,
                     positive=ref.positive, fi=ref.fi, families=ref.families)
    for name, rows in (("evidence", evidence), ("flow", flow), ("lost", lost), ("fragmentation", frag)):
        if rows:
            table(dest / (name + ".tsv"), rows)
    write(dest / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset=dataset, clock=clock,
          script=digest(__file__), files={p.name: digest(p) for p in dest.iterdir()}))
    print(lost, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob", "three", "qfo"])
    p.add_argument("run")
    args = p.parse_args()
    main(args.dataset, REC / "results" / args.run)
