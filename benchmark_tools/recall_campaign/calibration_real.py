"""R394. Reconstruct empirical FastTree features without loading reference annotations."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import calibration_pairs as pairs
from common import HERE, REC, WORKING, PHY, frozen, digest, read, timed, write
from panel import rows
from partial_review import source
from report import table

LABELS = {"ob":("R010","R350ctl"), "three":("R010",), "qfo":("R010","R036")}


def control(dataset):
    orig = pairs.design.tree.pipeline
    path = frozen(dataset)
    files = sorted(p.name for p in (path/"input").iterdir())
    names = (path/"out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
    sequences,species = orig._load_sequence_data(str(path/"input"),files)
    if len(set(names))!=len(names) or set(sequences)!=set(names):
        raise ValueError("Wrong gene order")
    return SimpleNamespace(n=len(names), names=names), sequences, species


def blocks(dataset, label, d, seqs, species):
    root = REC/f"results/{label}-{dataset}"
    locked, = (q for q in rows(HERE/f"{label}_jobs.tsv") if q["dataset"]==dataset)
    parent = source(root,locked["sha256"])
    if parent["stats"]["species_sha"] != digest(frozen(dataset)/"out"/PHY/"species_tree.rooted.nwk"):
        raise ValueError("Wrong guide")
    cases = read(root/"records.json")
    stamps = []
    for i in range(len(cases)):
        p = root/"gene_trees"/f"Family{i:07d}.raw.nwk"
        stamps.append(dict(index=i,raw=digest(p) if p.exists() else "NA"))
    with np.load(root/"calls.npz") as data:
        z,census = pairs.extract(root,stamps,d,seqs,species,cases,dict(data))
        if sum(r["n_pairs"] for r in census) != len(data["pairs"]):
            raise ValueError("Incomplete forest")
    return z,census,locked["sha256"]


def join(arrays):
    keys = np.concatenate([z["keys"] for z in arrays])
    order = np.argsort(keys)
    if np.any(np.diff(keys[order])<=0):
        raise ValueError("Duplicate tree assignment")
    return keys[order],np.vstack([z["features"] for z in arrays])[order]


def run(dest, dataset):
    pairs.design.validate()
    dest.mkdir()
    clock,stats,links,features = {},[],{},[]
    with timed(clock,"load"):
        d,seqs,species = control(dataset)
    for label in LABELS[dataset]:
        with timed(clock,label):
            z,info,stamp = blocks(dataset,label,d,seqs,species)
            links[label] = stamp
            stats.append(dict(arm=label,parents=len(info),analyzed=sum(r["active"] for r in info),
                          calls=sum(r["n_pairs"] for r in info),active_calls=len(z["keys"]),source=stamp))
            features.append(z)
    with timed(clock,"save"):
        keys,x = join(features)
        np.savez_compressed(dest/"input.npz",keys=keys,features=x)
        table(dest/"forest.tsv",stats)
    write(dest/"verified.json",dict(dataset=dataset, job=os.environ["SLURM_JOB_ID"],clock=clock,
          features=digest(pairs.__file__),fields=pairs.FIELDS,parents=links,code=digest(__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
