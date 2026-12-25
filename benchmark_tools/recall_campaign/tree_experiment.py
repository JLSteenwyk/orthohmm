"""Replay only changed families with production orthology and the frozen species tree."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
from pathlib import Path
import shutil
import time

import numpy as np

from common import ARCHIVE, PHY, REC, digest, frozen, task_cpus, timed, verify, write
from orthohmm import phylogeny_pipeline as pipeline
from orthohmm.phylogeny import PhylogenyConfig, parse_species_tree
from reference import Dataset, by_group


def isolated(pre, candidate, sp, limit, minimum=2):
    """Restore isolated members only, so retained families never lose calls."""
    mask = (np.bincount(candidate)[candidate] == 1) & (np.bincount(pre)[pre] > 1)
    groups = by_group(pre, np.flatnonzero(mask))
    return [g for g in groups.values() if minimum <= len(g) <= limit and len(set(sp[g])) > 1]


def job(config, reference, path, tree, species, data, sequences, records, cpu):
    for child in ("candidate_fastas", "alignments", "gene_trees", "checkpoints"):
        (path / child).mkdir(exist_ok=True)
    tree_sha = digest(tree.path)

    def one(i):
        family_id = f"Family{i:07d}"
        names = tuple(sorted(data.names[g] for g in records[i]))
        start = time.monotonic()
        if pipeline.family_requires_reconciliation(names, species):
            result = pipeline._reconcile_family(family_id, names, sequences, species,
                tree.tree, tree_sha, config, path, {})
        else:
            result = pipeline._bypass_family(family_id, names, species)
        group = {data.ids[g]: j for j, gg in enumerate(result.root_groups) for g in gg}
        if sorted(group) != sorted(records[i]):
            raise AssertionError("Lost genes")
        encoded = []
        for a, b, confidence in result.ortholog_pair_confidence:
            x, y = sorted((data.ids[a], data.ids[b]))
            if group[x] == group[y]:
                encoded.append(2*(x*data.n+y)+int(confidence == "high"))
        elapsed = time.monotonic() - start
        return i, np.asarray(encoded, np.int64), group, elapsed, result.checkpoint_hit

    order = sorted(range(len(records)), key=lambda i:
                   -len(records[i])*sum(len(sequences[data.names[x]]) for x in records[i]))
    roots = np.arange(data.n, dtype=np.int32)
    membership = np.full(data.n, -1, np.int32)
    pairs = []
    timings = []
    with ThreadPoolExecutor(max_workers=cpu) as pool:
        for f in as_completed([pool.submit(one, i) for i in order]):
            i, values, gg, elapsed, cached = f.result()
            pairs.append(values)
            root_rep = {}
            for g, j in sorted(gg.items()):
                if membership[g] != -1:
                    raise ValueError("Overlapping records")
                membership[g] = i
                roots[g] = root_rep.setdefault(j, g)
            timings.append((i, len(gg), elapsed, len(values), cached))
            if len(timings) % 20 == 0:
                print(len(timings), "/", len(order), time.strftime("%T"), flush=True)
    pred = np.sort(np.concatenate(pairs + [np.empty(0, np.int64)]))
    if (np.diff(pred//2) <= 0).any():
        raise ValueError("Duplicate orthologs")
    np.savez(path / "calls.npz", roots=roots, family=membership,
             pairs=pred//2, high=(pred%2 == 1), times=np.array(sorted(timings)))
    return dict(n_families=len(timings), n_pairs=len(pred), n_high=int((pred%2).sum()),
        genes=int((membership>=0).sum()), n_root_hogs=len(np.unique(roots[membership>=0])),
        summed_family_s=sum(r[2] for r in timings), n_cached=sum(r[4] for r in timings),
        input=reference, species_sha=tree_sha)


def run(d, dest, records, aligner, builder, source, clock, resume=False):
    cpu = task_cpus()
    if (dest / "verified.json").is_file():
        raise ValueError("Completed run")
    dest.mkdir(parents=True, exist_ok=resume)
    spec = [sorted(g) for g in records]
    if resume:
        from common import read
        if read(dest/"records.json") != spec:
            raise ValueError("Incompatible archive")
    else:
        write(dest/"records.json", spec)
    with timed(clock, "load_markers_and_proteins"):
        inputs = frozen(d.name) / "input"
        files = sorted(p.name for p in inputs.iterdir())
        sequences, species = pipeline._load_sequence_data(str(inputs), files)
        tree = parse_species_tree(d.out / PHY / "species_tree.rooted.nwk", files)
        if aligner == "famsa":
            aligner = str(ARCHIVE.parent.parent / "SOFTWARE/famsa_v2.5.2/famsa")
        aligner, builder = shutil.which(aligner), shutil.which(builder)
        if not aligner or not builder:
            raise ValueError("Missing programs")
        config = PhylogenyConfig(mode="reconcile", species_tree=str(tree.path), aligner=aligner,
             tree_builder=builder, root_duplication_rule="species_overlap",
             pair_orthology_rule="positive_paralogy")
    with timed(clock, "prepare_and_reconcile"):
        stats = job(config, source, dest, tree, species, d, sequences, records, cpu)
    print(stats)
    write(dest / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], script=digest(__file__),
        aligner=aligner, aligner_sha=digest(aligner), tree_builder=builder, builder_sha=digest(builder),
        dataset=d.name, clock=clock, stats=stats, files={p.name:digest(p) for p in dest.iterdir()
                                                        if p.is_file()}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ob","three","qfo"])
    p.add_argument("run")
    p.add_argument("--aligner", default="famsa")
    p.add_argument("--builder", default="FastTree")
    p.add_argument("--limit", type=int, default=500)
    p.add_argument("--minimum", type=int, default=2)
    p.add_argument("--resume", action="store_true")
    args = p.parse_args()
    verify()
    clock = {}
    with timed(clock, "load_inputs"):
        d = Dataset(args.dataset)
        pre = np.load(REC / f"results/R001-{d.name}/pre_refine.npy")
        records = isolated(pre, d.groups("candidate"), d.sp, args.limit, args.minimum)
        print("Candidates", len(records), sum(map(len, records)))
    run(d, REC / f"results/{args.run}", records, args.aligner, args.builder,
        f"isolated:{args.minimum}..{args.limit}", clock, args.resume)
