"""R387/R388. Sample by alignment size, never reference coverage. One IQ-TREE process per family."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
import shutil
import subprocess
import sys

import numpy as np
from orthohmm import phylogeny_pipeline as pipeline
from common import HERE, REC, PHY, digest, read, frozen, task_cpus, timed, verify, write
from panel import rows
from report import table

ENGINE = "40424ccdb1d79c304641f910cb6c172ebb670214e50958352018e3ff9906ab8f"
OPTIONS = ("--fast", "-m", "LG+G4", "--seed", "61125", "-T", "1", "--quiet")
PARENTS = ("R010", "R036")
PILOT = REC / "results/R387-qfo"


def parent(tag):
    return REC / f"results/{tag}-qfo"


def source(path, stamp=None):
    receipt = read(path / "verified.json")
    if stamp is not None and digest(path / "verified.json") != stamp:
        raise ValueError("Unexpected prior run")
    if any(digest(path / p) != sha for p, sha in receipt["files"].items()):
        raise ValueError("Inconsistent input")
    return receipt


def policy():
    build = verify()
    if digest(shutil.which("iqtree3")) != ENGINE:
        raise ValueError("Different likelihood engine")
    records = {}
    for tag in PARENTS:
        entry, = (r for r in rows(HERE / (tag + "_jobs.tsv")) if r["dataset"] == "qfo")
        proof = source(parent(tag), entry["sha256"])
        if proof["stats"]["species_sha"] != digest(frozen("qfo") / "out" / PHY / "species_tree.rooted.nwk"):
            raise ValueError("Species tree mismatch")
        records[tag] = entry["sha256"]
    return dict(build=list(build), code=digest(__file__), records=records, engine=ENGINE, flags=list(OPTIONS))


def inventory():
    base = frozen("qfo")
    files = sorted(p.name for p in (base / "input").iterdir())
    seqs, species = pipeline._load_sequence_data(str(base / "input"), files)
    names = (base / "out/orthohmm_working_res/high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
    seen = set()
    for tag in PARENTS:
        path = parent(tag)
        with np.load(path / "calls.npz") as data:
            control = data["times"]
        entries = read(path / "records.json")
        if len(entries) != len(control):
            raise ValueError("Missing timing records")
        for i, record in enumerate(entries):
            family = f"Family{i:07d}"
            genes = tuple(sorted(names[k] for k in record))
            if len(set(genes)) != len(record) or seen.intersection(record):
                raise ValueError("Overlapping input families")
            seen.update(record)
            active = pipeline.family_requires_reconciliation(genes, species)
            details = dict(source=tag, index=i, family=family, size=len(record),
                           reference_s=float(control[i, 2]), active=active)
            aln = path / "alignments" / (family + ".faa")
            if not active:
                if aln.exists():
                    raise ValueError("Unexpected alignment for bypass")
                yield dict(**details, width=0, cells=0, alignment=None, fasttree=None)
                continue
            raw = path / "gene_trees" / (family + ".raw.nwk")
            checkpoint = read(path / "checkpoints" / (family + ".json"))
            tokens = pipeline._gene_tokens(genes)
            aligned = pipeline._read_fasta(aln)
            pipeline._check_famsa_alignment(aligned, tokens, seqs)
            width = len(next(iter(aligned.values())))
            if sorted(checkpoint["genes"]) != list(genes) or digest(raw) != checkpoint["raw_tree_sha256"]:
                raise ValueError("Tree provenance mismatch")
            yield dict(**details, width=width, cells=width * len(genes), alignment=digest(aln),
                       fasttree=digest(raw))


def assign(entries, bands=20):
    keys = [(r["source"], r["index"]) for r in entries]
    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate family")
    eligible = sorted((i for i, r in enumerate(entries) if r["active"]),
                      key=lambda i: (entries[i]["cells"], keys[i]))
    if len(eligible) < bands or bands <= 0:
        raise ValueError("Not enough observations")
    assignments = {}
    for b, part in enumerate(np.array_split(eligible, bands)):
        for j, idx in enumerate(part):
            assignments[int(idx)] = (b, j == len(part) // 2)
    for i, r in enumerate(entries):
        band, pilot = assignments.get(i, (-1, False))
        yield dict(**r, band=band, pilot=pilot)


def select(entries, shard, parts):
    if not 0 <= shard < parts:
        raise ValueError("Invalid shard")
    todo = sorted((r for r in entries if r["active"] and not r["pilot"]), key=lambda r: -r["cells"])
    return todo[shard::parts]


def infer(item, dest):
    tag, family = item["source"], item["family"]
    aln = parent(tag) / "alignments" / (family + ".faa")
    path = dest / (tag + "_" + family)
    path.mkdir()
    if digest(aln) != item["alignment"]:
        raise ValueError("Changed alignment")
    cmd = ["/usr/bin/time", "-o", "usage.tsv", "-f", "%e\t%U\t%S\t%M", shutil.which("iqtree3"),
           "-s", str(aln), "--prefix", "tree", *OPTIONS]
    with (path / "console.txt").open("xb") as fd:
        result = subprocess.run(cmd, cwd=path, stdout=fd, stderr=subprocess.STDOUT)
    wall, user, system, peak = map(float, (path / "usage.tsv").read_text().splitlines()[-1].split())
    raw = path / "tree.treefile"
    if result.returncode == 0:
        import dendropy
        tree = dendropy.Tree.get(path=str(raw), schema="newick", preserve_underscores=True)
        if sorted(n.taxon.label for n in tree.leaf_node_iter()) != sorted(pipeline._read_fasta(aln)):
            raise ValueError("Taxa changed under alternative")
    if digest(aln) != item["alignment"]:
        raise ValueError("Modified input")
    return dict(**item, status=result.returncode, wall_s=wall, cpu_s=user+system, peak_kib=int(peak),
                tree=digest(raw) if result.returncode == 0 else None, console=digest(path / "console.txt"))


def run(dest, tag, shard=None, parts=None):
    lock = policy()
    workers = task_cpus()
    dest.mkdir()
    clock = {}
    with timed(clock, "bindings"):
        full = list(assign(list(inventory())))
        table(dest / "design.tsv", full)
        if shard is None:
            batch = [r for r in full if r["pilot"]]
        else:
            if source(PILOT)["lock"] != lock or digest(dest / "design.tsv") != digest(PILOT / "design.tsv"):
                raise ValueError("Different design")
            batch = select(full, int(shard), int(parts))
    done = []
    print(tag, "working on", len(batch), "of", len(full), flush=True)
    with timed(clock, "infer"):
        with ThreadPoolExecutor(workers) as pool:
            for job in as_completed([pool.submit(infer, r, dest) for r in sorted(batch, key=lambda x: -x["cells"])]):
                value = job.result()
                done.append(value)
                print(len(done), value["source"], value["index"], value["status"], value["cpu_s"], flush=True)
    if lock != policy() or len(done) != len(batch):
        raise ValueError("Provenance drift")
    table(dest / "trees.tsv", sorted(done, key=lambda x: (x["source"], x["index"])))
    write(dest / "verified.json", dict(dataset=tag, lock=lock, workers=workers, shard=shard, parts=parts,
          job=os.environ["SLURM_JOB_ID"], clock=clock,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__ == "__main__":
    run(REC / "results" / sys.argv[1], *sys.argv[2:])
