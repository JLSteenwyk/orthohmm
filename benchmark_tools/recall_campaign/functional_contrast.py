"""R175. Separate QfO scoring coverage from changes in mean functional similarity."""
import argparse
import hashlib
import os
import numpy as np

import official_recall as official
from benchmark_tools.audit_qfo_fas_samples import read_sample
from benchmark_tools.compare_qfo_scored_pairs import read_scores
from common import HERE, PIN, REC, SPEED, PHY, digest, frozen, read, timed, verify, write
from panel import rows
from reference import Dataset, contains
from report import table

METRICS = ("GO", "EC", "FAS")


def key_sha(keys):
    return hashlib.sha256(keys).hexdigest()


def archived_phy():
    folder = SPEED / "qcan23-98155"
    extension = read(SPEED / "qcanread23-98170.json")
    if digest(folder / "assessment.json") != extension["assessment"]:
        raise ValueError("Unexpected native assessment")
    assessment = read(folder / "assessment.json")
    data = Dataset("qfo")
    root = REC / "results/R002-qfo"
    metadata = read(root / "verified.json")
    keys = np.load(root / "pairs.npy", allow_pickle=False)
    source = frozen("qfo", "phy") / "out" / PHY / "orthohmm_pairwise_orthologs.tsv"
    if (not (digest(source) == metadata["native_sha"] == extension["inference"]["native"])
            or not (assessment["audit"]["submitted"] == len(keys) == extension["inference"]["pairs"])
            or digest(root / "pairs.npy") != metadata["pair_keys_sha"]
            or not np.array_equal(keys, data.pairs())
            or assessment["scores"]["conversion"]["removed_mapping_pairs"]):
        raise ValueError("Unbound canonical control")
    official.agreement(assessment["endpoints"], metadata["arms"]["phy"]["endpoints"])
    return folder, data, keys, assessment["audit"], assessment["endpoints"], extension["assessment"]


def replayed(mode, arm):
    label = {("seq", "control"): "R153", ("seq", "candidate"): "R154",
             ("phy", "candidate"): "R155"}[mode, arm]
    folder = REC / "official" / label
    receipt = read(folder / "verified.json")
    meta = read(folder / "inputs.json")
    source = REC / "results" / ("R002-qfo" if arm == "control" else "R135-qfo")
    freeze = PIN["production_candidate"]["freeze_sha256"]
    if (receipt["mode"] != mode or receipt["arm"] != arm or receipt["code"] != digest(official.__file__)
            or meta["environment"] != official.ENVIRONMENT or meta["freeze"] != freeze
            or meta["source"] != digest(source / "verified.json")
            or any(digest(folder / f) != receipt["files"][f] for f in
                   ("native.json", "inputs.json", "pairs.tsv", "pairs.qfo.tsv"))):
        raise ValueError("Scoring replay changed")
    data, _, keys, expected, _ = official.projected(mode, arm, freeze)
    native = read(folder / "native.json")
    if (key_sha(keys) != meta["pair_sha"] or
            not (len(keys) == native["evidence"]["submitted"] == meta["total"] == meta["retained"])):
        raise ValueError("Pair vector or universe changed")
    official.agreement(native["endpoints"], expected)
    return folder, data, keys, native["evidence"], native["endpoints"], digest(folder / "verified.json")


def prepare(mode, arm):
    folder, data, keys, evidence, endpoints, stamp = (
        archived_phy() if (mode, arm) == ("phy", "control") else replayed(mode, arm))
    names = list(map(official._strip_to_uniprot, data.names))
    if len(names) != len(set(names)) or not all(names):
        raise ValueError("Ambiguous mapping")
    record = dict(mode=mode, arm=arm, submitted=len(keys), pair_sha=key_sha(keys),
                  assessment=stamp, genes_sha=digest(data.checkpoint / "gene_names.txt"))
    scores = [dict(**record, endpoint=k.removesuffix(" F"), **v) for k, v in endpoints.items()]
    return record, names, keys, folder, evidence["functional"], scores


def raw_scores(folder, metric, evidence, ids):
    path, = (folder / "qfo_scoring/results" / metric).glob("*raw.txt.gz")
    if digest(path) != evidence["raw_sha256"]:
        raise ValueError("Changed scored pairs")
    raw = read_sample(path) if metric == "FAS" else read_scores(path, metric)
    if len(raw) != evidence["scored_pairs"]:
        raise ValueError("Unbound functional pair count")
    n = len(ids)
    indices = np.array([(ids[a], ids[b]) for a, b in raw], np.int64)
    keys = indices.min(axis=1) * n + indices.max(axis=1)
    values = np.array(list(raw.values()), float) / (1 if metric == "FAS" else 1e6)
    tol = 1e-12 if metric == "FAS" else 5.051e-7
    if abs(values.mean()-evidence["score"]) > tol:
        raise ValueError("Native and serialized means differ")
    return keys, values


def contrast(record, submitted, other, metric, evidence, raw, opposite_raw):
    keys, values = raw
    if not contains(submitted, keys).all() or len(np.unique(keys)) != len(keys):
        raise ValueError("Scored pair missing or repeated")
    retained = contains(other, keys)
    shared, here, there = np.intersect1d(keys, opposite_raw[0], return_indices=True, assume_unique=True)
    if not retained[here].all():
        raise ValueError("Shared scored pair absent from submitted set")
    return dict(**record, metric=metric, sample=(metric == "FAS"),
                score=evidence["score"], scored=len(keys), fraction=len(keys)/len(submitted),
                raw_mean=float(values.mean()), raw_sha256=evidence["raw_sha256"],
                retained_scored=int(retained.sum()), unique_scored=int((~retained).sum()),
                retained_mean=float(values[retained].mean()) if retained.any() else None,
                unique_mean=float(values[~retained].mean()) if not retained.all() else None,
                both_scored=len(shared), changed_shared=int(np.count_nonzero(values[here]!=opposite_raw[1][there])),
                shared_mean=float(values[here].mean()) if len(shared) else None)


def assess(mode, dest):
    verify()
    dest.mkdir(parents=True)
    clock = {}
    with timed(clock, "bindings"):
        control, candidate = [prepare(mode, arm) for arm in ("control", "candidate")]
        if control[1] != candidate[1]:
            raise ValueError("Different gene order")
        ids = {name:i for i, name in enumerate(control[1])}
        table(dest / "scores.tsv", control[5] + candidate[5])
    summary = []
    for k in METRICS:
        with timed(clock, k):
            a, b = [raw_scores(r[3], k, r[4][k], ids) for r in (control, candidate)]
            summary.append(contrast(control[0], control[2], candidate[2], k, control[4][k], a, b))
            summary.append(contrast(candidate[0], candidate[2], control[2], k, candidate[4][k], b, a))
    table(dest / "composition.tsv", summary)
    write(dest / "verified.json", dict(dataset=mode, job=os.environ["SLURM_JOB_ID"], clock=clock,
          source=digest(__file__), files={p.name:digest(p) for p in dest.iterdir()}))


def link_fresh():
    links = []
    for mode, label in (("seq", "R159"), ("phy", "R160")):
        path = REC / f"results/{label}-qfo"
        fresh = read(path / "audit.json")
        receipt = read(path / "verified.json")
        scored = REC / f"results/R175-{mode}"
        file = scored / "scores.tsv"
        if (receipt["files"]["audit.json"] != digest(path / "audit.json")
                or read(scored / "verified.json")["files"]["scores.tsv"] != digest(file)):
            raise ValueError("Unverified comparison")
        comparisons = [r for r in rows(file) if r["arm"] == "candidate"]
        if len(comparisons) != 3 or any(r["pair_sha"] != fresh["pair_sha"] or
               int(r["submitted"]) != fresh["pairs"] for r in comparisons):
            raise ValueError("Fresh and submitted pair vectors differ")
        links.append(dict(mode=mode, pairs=fresh["pairs"], pair_sha=fresh["pair_sha"],
                          fresh_job=receipt["job"], audit_sha256=digest(path / "audit.json"),
                          scoring_sha256=digest(file)))
    table(HERE / "R175_identity.tsv", links)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("seq", "phy", "link"))
    p.add_argument("--label", default="R175")
    args = p.parse_args()
    if args.mode == "link":
        link_fresh()
    else:
        assess(args.mode, REC / f"results/{args.label}-{args.mode}")
