"""R391. Oracle-locus calibration controls on the previously exposed WAG histories."""
import os
import shutil
import sys
from types import SimpleNamespace

import numpy as np
import burst_calls as original
import tree_experiment as tree
from common import REC, PHY, HERE, digest, read, task_cpus, timed, write
from panel import rows
from partial_review import source
from report import table
from stress_cli import validate

panel = original.panel
SIZES = (16,56)
COUNT = 6


def identify(size, i):
    if size not in SIZES or i not in range(COUNT):
        raise ValueError("Not an exposed WAG training history")
    return f"x{size}p{i}"


def receipt(label, tag):
    path = REC / f"results/{label}-{tag}"
    record, = (r for r in rows(HERE/f"{label}_jobs.tsv") if r["dataset"]==tag)
    meta = source(path, record["sha256"])
    return path, record["sha256"], meta


def inputs(size, i):
    tag = identify(size,i)
    cases = original.check(size,i)
    _, gen, _ = receipt("R370",tag)
    _, fit, policy = receipt("R371",tag)
    prior, _, identity = receipt("R349","qfo")
    if policy["generation"] != gen:
        raise ValueError("Unmatched generation")
    return cases, dict(code=digest(__file__), generation=gen, controls=fit,
          toolchain=digest(prior/"verified.json"), driver=digest(tree.__file__),
          famsa=identity["aligner_sha"], fasttree=identity["builder_sha"])


def familial(histories, species, truth):
    records, seen, pairs = [],set(),set()
    for i, v in enumerate(histories):
        genes, keys = panel.independent(v["tree"])
        if (v["index"]!=i or genes!=set(v["origins"]) or seen & genes or
            any(species[g]!=v["origins"][g][0] for g in genes)):
            raise ValueError("Disjoint family labels or species mismatch")
        seen |= genes
        pairs.update(keys)
        records.append(sorted(genes))
    if set(species)!=seen or pairs!=set(map(tuple, truth["ortholog_pairs"])):
        raise ValueError("Truth and decoded histories differ")
    return records


def layout(size, i, item):
    tag = identify(size,i)
    if item["seed"] != panel.SEEDS[size][i]:
        raise ValueError("Different history")
    label = item["parent"]
    root = REC / f"results/R371-{tag}" / label / "phy"
    if read(root/"status.json")["status"]!="complete":
        raise ValueError("Missing guide")
    truth = read(item["truth"])
    raw = panel.ROOT / str(item["seed"]) / "histories.json"
    if (digest(item["truth"])!=item["truth_sha256"] or digest(raw)!=item["history"] or
            {q["path"]:q["sha256"] for q in truth["prepared_inputs"]} !=
            {"input/"+p.name:digest(p) for p in (root/"input").iterdir()}):
        raise ValueError("Wrong simulation")
    files = sorted(p.name for p in (root/"input").iterdir())
    seqs, sp = tree.pipeline._load_sequence_data(str(root/"input"), files)
    names = sorted(seqs)
    ids = {k:j for j,k in enumerate(names)}
    spec = tree.parse_species_tree(root/"out"/PHY/"species_tree.rooted.nwk", files)
    histories = read(raw)
    loci = familial(histories,sp,truth)
    if len(loci)!=len(panel.LOCI):
        raise ValueError("Incomplete loci")
    d = SimpleNamespace(ids=ids,names=names,n=len(names))
    return d,seqs,sp,spec,[[ids[g] for g in l] for l in loci],truth


def run(dest, size, i):
    validate()
    cases, lock = inputs(size,i)
    settings = read(REC/"results/R349-qfo/verified.json")
    aligner, builder = settings["aligner"], shutil.which("FastTree")
    if digest(aligner)!=lock["famsa"] or digest(builder)!=lock["fasttree"]:
        raise ValueError("Toolchain mismatch")
    dest.mkdir()
    clock, summary, raw = {}, [], []
    for item in cases:
        cond = item["condition"]
        where = dest/cond
        where.mkdir()
        with timed(clock,"load_"+cond):
            d,seqs,sp,spec,records,_ = layout(size,i,item)
            cfg = tree.PhylogenyConfig(mode="reconcile", species_tree=str(spec.path),
                aligner=aligner, tree_builder=builder, root_duplication_rule="species_overlap",
                pair_orthology_rule="positive_paralogy")
        with timed(clock,"trees_"+cond):
            stats = tree.job(cfg,"synthetic_locus",where,spec,sp,d,seqs,records,task_cpus())
            if stats["n_cached"] or stats["n_families"]!=len(records):
                raise ValueError("Incomplete family roster")
            with np.load(where/"calls.npz") as data:
                for j,v in enumerate(records):
                    family = f"Family{j:07d}"
                    path = where/"gene_trees"/(family+".raw.nwk")
                    active = tree.pipeline.family_requires_reconciliation([d.names[x] for x in v],sp)
                    if active != path.exists() or not np.all(data["family"][v]==j):
                        raise ValueError("Unexpected activation")
                    raw.append(dict(condition=cond, index=j, genes=len(v), active=active,
                              raw=digest(path) if active else None, wall_s=float(data["times"][j,2])))
        summary.append(dict(condition=cond,taxa=size,seed=item["seed"],role="fit" if i<4 else "validation",
                       calls=digest(where/"calls.npz"),**stats))
    table(dest/"trees.tsv",raw)
    table(dest/"summaries.tsv",summary)
    validate()
    if (cases,lock)!=inputs(size,i):
        raise ValueError("Changed source")
    write(dest/"verified.json",dict(clock=clock, dataset=identify(size,i), job=os.environ["SLURM_JOB_ID"],
        lock=lock,files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1], *map(int,sys.argv[2:]))
