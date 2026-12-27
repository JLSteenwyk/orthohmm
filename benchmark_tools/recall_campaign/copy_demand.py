"""R795. Check paired QfO inputs and count new alignments before any tree runs."""
import os
import shutil
import sys

from common import HERE, REC, WORKING, PHY, digest, frozen, read, task_cpus, timed, write
import expansion_inputs as original
from expansion_phy import spec
from panel import rows
from report import table
from validation_register import records


ROOT = REC/"results"
POLICIES = ("observed", "no_large", "no_medium", "neither")


def checked(run):
    root = ROOT/(run+"-qfo")
    stamp, = records(run+"_jobs", dataset="qfo")
    note = read(root/"verified.json")
    if (digest(root/"verified.json") != stamp["sha256"]
            or any(v != digest(root/key) for key,v in note["files"].items())):
        raise ValueError("Unverified QfO source")
    return root


def arm(policy, pp, reader):
    if policy not in POLICIES:
        raise ValueError(policy)
    src = reader / policy
    folder = src/WORKING
    ref, = records("R789_layers", policy=policy, stage="candidates")
    seq, = records("R789_layers", policy=policy, stage="refined")
    if (digest(src/"refined.txt") != seq["partition"] or
            any(digest(folder/name) != ref[k] for name,k in (
                (original.CANDIDATES,"partition"), (original.MERGES,"merges"), (original.SEEDS,"sources")))):
        raise ValueError("Changed family partition")
    seeds = pp._read_clusters(src/"refined.txt")
    groups = pp._read_clusters(folder/original.CANDIDATES)
    multi = original.check_unions(seeds, groups, rows(folder/original.SEEDS))
    merges = read(folder/original.MERGES)
    if (len(merges) != len(seeds)-len(groups) or len(groups) != int(ref["groups"])
            or max(map(len,groups)) != int(ref["largest"]) or len(seeds) != int(seq["groups"])):
        raise ValueError("Inconsistent family census")
    return groups, merges, multi, ref


def raw_cache(pp):
    ref = spec("qfo")
    stored = checked("R660")
    cache = pp._load_reusable_raw_trees(frozen("qfo")/"out"/PHY)
    seeds = pp._load_reusable_raw_trees(stored/"out"/PHY)
    if len(cache)!=int(ref["expanded_trees"]) or len(seeds)!=int(ref["original_trees"]):
        raise ValueError("Incomplete tree sets")
    common = cache.keys() & seeds.keys()
    if (len(common)!=int(ref["original_reuse"]) or
            any(cache[g].raw_tree_sha256!=seeds[g].raw_tree_sha256 for g in common)):
        raise ValueError("Overlapping trees differ")
    # The expanded run has precedence; verify every key again before use.
    return cache, {g:v for g,v in seeds.items() if g not in common}


def size_stats(trees, lengths):
    sizes = [len(g) for g in trees]
    aa = [sum(lengths[x] for x in g) for g in trees]
    return dict(n=len(trees), genes=sum(sizes), residues=sum(aa), largest=max(sizes,default=0),
                longest=max(aa,default=0), above234=sum(n>234 for n in sizes),
                possible_pairs=sum(n*(n-1)//2 for n in sizes),
                above234_aa=sum(a for n,a in zip(sizes, aa) if n>234))


def inspect(pp, files, manifest):
    reader = checked("R789")
    config = pp.validate_phylogeny_config(pp.PhylogenyConfig(**original.CONFIG),files)
    sequences, species = pp._load_sequence_data(str(frozen("qfo")/"input"),files)
    lengths = {g:len(s) for g,s in sequences.items()}
    expanded, seeds = raw_cache(pp)
    cache = {**expanded, **seeds}
    for family, item in cache.items():
        if item.tree_input_sha256 != pp._family_tree_input_hash(item.family_id,family,sequences,config):
            raise ValueError("Unmatched raw-tree key")
    sizes = [dict(policy="R660", kind="new", **size_stats(seeds, lengths))]
    original_plan = spec("qfo")
    if any(sizes[0][k]!=int(original_plan[col]) for k,col in (
            ("n","new_trees"), ("residues","new_residues"), ("largest","new_largest"))):
        raise ValueError("Original tree demand differs")
    proof = []
    for policy in POLICIES:
        candidates, merges, multi, ref = arm(policy,pp,reader)
        if (sum(map(len,candidates))!=len(sequences)
                or {x for genes in candidates for x in genes}!=sequences.keys()):
            raise ValueError("Not a gene partition")
        marker = pp.select_species_tree_families([(f"Family{i:07d}", g) for i,g in enumerate(candidates)],
                                                 species,sequences,manifest["species_tree_taxa"])
        needed, fresh, copied = [], [], []
        for i, g in enumerate(candidates):
            if not pp.family_requires_reconciliation(g,species):
                continue
            needed.append(g)
            if g in cache:
                item = cache[g]
                copied.append((i,item.family_id,item.tree_input_sha256,item.raw_tree_sha256))
            else:
                fresh.append(g)
        if policy=="observed" and (fresh or len(needed)!=len(expanded)
                or original.compact(copied)!=original_plan["expanded_reuse_sha"]):
            raise ValueError("Unexpected positive control")
        proof.append(dict(policy=policy, partition=ref["partition"], sources=ref["sources"], merges=ref["merges"],
                          n=len(candidates), multi=multi, joins=len(merges), trees=len(needed),
                          markers=len(marker), marker_sha=original.compact(sorted(g for _,g in marker)),
                          reuse=len(copied), reuse_sha=original.compact(copied),
                          from_unexpanded=sum(g in seeds for g in needed), fresh=original.compact(fresh)))
        for kind, groups in (("all",needed),("new",fresh)):
            sizes.append(dict(policy=policy, kind=kind, **size_stats(groups,lengths)))
    return proof, sizes


def run(name):
    if task_cpus()!=1 or shutil.disk_usage(REC).free < 220*2**30:
        raise ValueError("Storage or CPU limit")
    dest = ROOT/name
    dest.mkdir()
    clock = {}
    with timed(clock,"inventory"):
        pp,files,manifest,_ = original.check_files("qfo")
        plans,sizes = inspect(pp, files, manifest)
    table(dest/"plans.tsv", plans)
    table(dest/"sizes.tsv", sizes)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",clock=clock,
          script=digest(__file__), pin=digest(HERE/"R789_layers.tsv"), source=digest(HERE/"R659_sources.tsv"),
          files={k:digest(dest/k) for k in ("plans.tsv","sizes.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
