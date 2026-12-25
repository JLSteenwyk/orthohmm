"""Descriptive mechanisms. No outcome or reference data enter inference."""
import argparse
from pathlib import Path
import os

import numpy as np
from Bio import Phylo
from orthohmm.phylogeny import canonical_species_name
from common import HERE, PHY, REC, read, labels, digest, write, timed
from stages import checked
from reference import Dataset, accession
from report import table
from scores import group_stats, fragmentation
from benchmark_tools.audit_orthofinder_group_stages import (
    load_sequence_ids, iter_mcl_clusters, orthofinder_identifier, read_groups
)

RESULTS = HERE.parent / "results"


def controls(d):
    inv = RESULTS / "hillclimb_campaign_completion_audit_20261016/orthofinder_group_stage_memberships.json"
    entry = read(inv)["rows"][{"ob": "OrthoBench", "three": "ThreeKingdoms", "qfo": "QfO"}[d.name]]
    paths = []
    for obj in entry["checked"]:
        path = Path(obj["path"])
        if digest(path) != obj["sha256"]:
            raise ValueError("Changed comparator input")
        paths.append(path)
    mapping = load_sequence_ids(paths[0])
    if set(mapping.values()) != d.ids.keys() or len(mapping) != d.n:
        raise ValueError("Universe mismatch")
    ids = {orthofinder_identifier(g): i for g, i in d.ids.items()}
    if len(ids) != d.n:
        raise ValueError("Ambiguous identifier")
    mcl = labels(([d.ids[mapping[x]] for x in group] for group in iter_mcl_clusters(paths[3])), d.n)
    og = labels(([ids[x] for x in group] for group in read_groups(paths[4], True)), d.n)
    if og.max()+1 != entry["official_groups"] or mcl.max()+1 != entry["mcl_groups"]:
        raise ValueError("Group count changed")
    return dict(OF3_MCL=mcl, OF3_Orthogroups=og)


def distances(d):
    tree = Phylo.read(d.out / PHY / "species_tree.rooted.nwk", "newick")
    species = {}
    for path in (d.root / "input").iterdir():
        with path.open() as stream:
            gene = next(r for r in stream if r.startswith(">"))[1:].split()[0]
        species[int(d.sp[d.ids[gene]])] = canonical_species_name(path.name)
    if set(species.values()) != {t.name for t in tree.get_terminals()}:
        raise ValueError("Species tree does not match input")
    return np.array([[tree.distance(species[i], species[j]) for i in range(len(species))]
                     for j in range(len(species))])


def swiss_masks(d, r):
    annotations = read(RESULTS / "swiss_domain_annotation_inventory_20260917.json")["genes"]
    dup = read(RESULTS / "swiss_duplication_features_v2_20260923.json")["primary_strata"]
    def order(gene):
        a = annotations[accession(d.names[gene])]
        return tuple(dom["domain"] for dom in a["ordered_pfam_instances"])
    architecture = {g: order(g) for g in r.selected}
    if len(architecture) != len(annotations):
        raise ValueError("SwissTrees input coverage")
    multi = np.array([max(len(architecture[a]), len(architecture[b])) >= 2 for a, b in zip(r.x, r.y)])
    change = np.array([architecture[a] != architecture[b] for a, b in zip(r.x, r.y)])
    above = np.isin(r.families[r.fi], dup["upper_duplication_fraction"])
    return {"multiple_Pfam": multi, "at_most_one_Pfam": ~multi, "Pfam_diff": change, "Pfam_same": ~change,
            "upper_dup": above, "lower_dup": ~above}


def strata(d, r, ev, trace, dmat, pre, seq, degree):
    x, y = r.x, r.y
    if not r.present.all():
        raise ValueError("Missing relationship endpoint")
    lx, ly = trace["lengths"][x], trace["lengths"][y]
    entropy = np.minimum(trace["entropy"][x], trace["entropy"][y])
    ratio = np.minimum(lx, ly) / np.maximum(lx, ly)
    distance = dmat[d.sp[x], d.sp[y]]
    between = r.positive & (distance > 0)
    near, far = np.quantile(distance[between], [1/3, 2/3])
    size = np.bincount(pre)
    big = np.maximum(size[pre[x]], size[pre[y]])
    single = np.bincount(seq)[seq] == 1
    low = np.minimum(degree[x], degree[y])
    masks = {"all": r.positive, "short_min_lt150": np.minimum(lx, ly) < 150,
             "long_max_ge1000": np.maximum(lx, ly) >= 1000,
             "both_150_999": (np.minimum(lx, ly) >= 150) & (np.maximum(lx, ly) < 1000),
             "length_ratio_lt0.5": ratio < .5, "length_ratio_ge0.8": ratio >= .8,
             "entropy_min_lt3.5": entropy < 3.5, "entropy_min_ge3.5": entropy >= 3.5,
             "has_unknown": trace["unknown"][x]+trace["unknown"][y] > 0,
             "within_species": d.sp[x] == d.sp[y],
             "near": between & (distance < near), "middle": between & (distance >= near) & (distance < far),
             "far": between & (distance >= far), "group_lt20": big < 20,
             "group_20_149": (big >= 20) & (big < 150), "group_ge150": big >= 150,
             "isolate": low == 0, "sparse_1_2": (low > 0) & (low < 3), "degree_ge3": low >= 3,
             "seq_singleton": single[x] | single[y], "both_non_single": ~single[x] & ~single[y],
             "reciprocal": ev["reciprocal"], "indirect": ~ev["significant"],
             "both_survive_refinement": ev["pre_refine"] & ev["seq"],
             "refinement_loss": ev["pre_refine"] & ~ev["seq"]}
    if r.name == "SwissTrees":
        masks.update(swiss_masks(d, r))
    for key, mask in masks.items():
        select = r.positive & mask
        total = int(select.sum())
        if total:
            yield dict(endpoint=r.name, stratum=key, n=total, misses=int((select & ~ev["final"]).sum()),
                       **{stage: float(ev[stage][select].mean()) for stage in
                          ("usable", "selected", "would_pass", "significant", "edge", "connected", "profile_hit",
                           "pre_refine", "seq", "candidate", "final")},
                       distance_q33=near, distance_q67=far)


def main(name, dest):
    dest.mkdir(parents=True)
    t = {}
    base = REC / f"results/R001-{name}"
    with timed(t, "load"):
        d = Dataset(name)
        trace = checked(REC / f"results/R003-{name}", "trace.npz", "trace")
        matrix = distances(d)
        pre, seq = [np.load(base / (k+".npy")) for k in ("pre_refine", "seq")]
        e = np.load(base / "rbnh.npz")
        degree = np.bincount(e["x"], minlength=d.n) + np.bincount(e["y"], minlength=d.n)
    with timed(t, "reference_strata"):
        records, group_rows, covered = [], [], []
        for r in d.refs:
            folder = REC / f"results/R005-{name}"
            file = r.name + ".npz"
            if digest(folder / file) != read(folder / "verified.json")["files"][file]:
                raise ValueError("Stage receipt")
            ev = dict(np.load(folder / file))
            records.extend(strata(d, r, ev, trace, matrix, pre, seq, degree))
            covered.append(dict(endpoint=r.name, identities=len(r.selected), total=len(r.positive),
                                present=int(r.present.sum()), references=int(r.positive.sum())))
        table(dest / "strata.tsv", records)
        table(dest / "coverage.tsv", covered)
    with timed(t, "OF3"):
        for stage, groups in controls(d).items():
            metrics = group_stats(groups, d.sp)
            for r in d.refs:
                available = r.prediction(groups=groups)
                group_rows.append(dict(endpoint=r.name, stage=stage, **metrics, **fragmentation(r, groups),
                                       covered_tp=int((r.positive & available).sum()),
                                       raw_fraction=float(available[r.positive].mean())))
        table(dest / "controls.tsv", group_rows)
    write(dest / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset=name,
          times=t, script=digest(__file__), files={p.name: digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob", "three", "qfo"])
    p.add_argument("run")
    args = p.parse_args()
    main(args.dataset, REC / "results" / args.run)
