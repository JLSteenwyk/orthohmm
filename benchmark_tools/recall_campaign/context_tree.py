"""R544: pilot and complement for globally calibrated HMM multi-root contexts."""
import os
from pathlib import Path
import shutil
import sys

import numpy as np

import context_scope as scope
import flow_trees as ft
from common import ARCHIVE, PHY, REC, digest, read, write, timed, task_cpus
from panel import rows
from report import table

pp = ft.pipeline


def load_roster(d):
    path = REC/f"results/R543-{d.name}"
    record = read(path/"verified.json")
    info, previous, stamp = scope.nominate(d)
    if (record["dataset"] != d.name or record["inputs"] != stamp or
            any(digest(path/k) != v for k,v in record["files"].items())):
        raise ValueError("Unverified nomination")
    with np.load(path/"roster.npz") as f:
        if set(f) != set(info) or any(not np.array_equal(f[k], v) for k,v in info.items()):
            raise ValueError("Different membership or eligibility")
    return info, previous, digest(path/"verified.json")


def roster(ctx, part):
    if part not in ("pilot","rest"):
        raise ValueError("Unknown partition")
    selected = np.isin(ctx["regime"], [1,2]) & (ctx["pilot"] == (part == "pilot"))
    members = ft.by_group(ctx["block"], np.flatnonzero(selected[ctx["block"]]))
    index = sorted(map(int, members))
    if index != np.flatnonzero(selected).tolist() or any(len(members[i]) != ctx["size"][i] for i in index):
        raise ValueError("Partial block in tree context")
    return index, [(tuple(members[i]), ["global"]) for i in index]


def setup(d, stamp):
    inputs = d.root/"input"
    files = sorted(p.name for p in inputs.iterdir())
    sequences, species = pp._load_sequence_data(str(inputs), files)
    tree = pp.parse_species_tree(d.out/PHY/"species_tree.rooted.nwk", files)
    aligner = ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa"
    builder = Path(shutil.which("FastTree"))
    config = pp.PhylogenyConfig(mode="reconcile", species_tree=str(tree.path), aligner=str(aligner),
             tree_builder=str(builder), root_duplication_rule="species_overlap",
             pair_orthology_rule="positive_paralogy", species_tree_rooting="min_variance")
    settings = dict(roster=stamp, tree=digest(tree.path), config=str(config), app=digest(pp.__file__),
                    code=digest(__file__), infer=digest(ft.__file__), aligner=digest(aligner),
                    builder=digest(builder))
    return tree, config, sequences, species, settings


def summarize(folder, ctx, index, pilot):
    stats, products = [], []
    metadata = list(rows(folder/"families.tsv"))
    for i, (block, row) in enumerate(zip(index, metadata, strict=True)):
        if (int(row["index"]) != i or int(row["tree"]) != 1 or int(row["cache"]) != 0 or
                int(row["genes"]) != ctx["size"][block] or int(row["taxa"]) != ctx["taxa"][block]):
            raise ValueError("Not the expected set of fresh trees")
        family = f"Family{i:07d}"
        paths = dict(inputs=folder/"candidate_fastas"/(family+".faa"),
                     alignment=folder/"alignments"/(family+".faa"),
                     raw=folder/"gene_trees"/(family+".raw.nwk"))
        products.append(dict(index=i, block=block, **{k:digest(f) for k,f in paths.items()}))
    for code, name in [(1,"small"), (2,"large")]:
        subset = [(int(ctx["weights"][b]) if pilot else 1, r)
                  for b,r in zip(index, metadata, strict=True) if ctx["regime"][b] == code]
        stats.append(dict(stratum=name, families=len(subset), represented=sum(w for w,_ in subset),
               genes=sum(int(r["genes"]) for w,r in subset),
               largest=max((int(r["genes"]) for w,r in subset), default=0),
               sum_wall_s=sum(float(r["wall_s"]) for w,r in subset),
               weighted_wall_s=sum(w*float(r["wall_s"]) for w,r in subset)))
    table(folder/"products.tsv", products)
    table(folder/"work.tsv", stats)
    print(stats, flush=True)

def run(ds, dest, part):
    ft.validate()
    dest.mkdir()
    threads = task_cpus()
    clock = {}
    with timed(clock, "inputs"):
        d = scope.ContextInput(ds)
        ctx, _, stamp = load_roster(d)
        index, records = roster(ctx, part)
        tree, config, sequences, species, settings = setup(d, stamp)
        write(dest/"inputs.json", dict(settings=settings, indices=index))
        print("contexts",len(index),"proteins",int(ctx["size"][index].sum()), flush=True)
    with timed(clock, "trees"):
        n, trees = ft.infer(d, records, dest, config, tree, sequences, species, threads, modes=("global",))
    with timed(clock, "check"):
        if trees != n or n != len(index):
            raise ValueError("Incomplete schedule")
        summarize(dest, ctx, index, part == "pilot")
    ft.validate()
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"],
          part=part, threads=threads, clock=clock, settings=settings, trees=trees,
          files={f.name:digest(f) for f in dest.iterdir() if f.is_file()}))


if __name__ == "__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2], sys.argv[3])
