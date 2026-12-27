"""R797-R799. Native e5c QfO component study, without changing any public settings."""
import argparse
import os
import shutil
from unittest.mock import patch

from common import HERE, REC, PHY, WORKING, digest, frozen, read, task_cpus, timed, write
import copy_demand as demand
import expansion_inputs as inputs
import expansion_phy as prior
from report import table
from validation_register import records


LOCK = "b1b1b3f3c356404b268764400567662d2e4fd0bbacf2289979491b5afb50aeb5"
RUNS = {"R797":"no_medium", "R798":"no_large", "R799":"neither"}


def plan(key):
    policy = RUNS[key]
    source = demand.checked("R795")
    receipt = read(source/"verified.json")
    if (receipt["script"] != digest(demand.__file__) or receipt["pin"] != digest(HERE/"R789_layers.tsv")
            or digest(HERE/"COPY_QFO.md") != LOCK
            or receipt["source"] != digest(HERE/"R659_sources.tsv")):
        raise ValueError("Different eligibility audit or protocol")
    row, = records("R795_plans", policy=policy)
    if {k:v for k,v in row.items() if k!="dataset"} not in list(inputs.rows(source/"plans.tsv")):
        raise ValueError("Mismatched tree plan")
    return row


def extra(pp, parents):
    cache = {}
    for name, expected in zip(parents, ("no_medium", "no_large"), strict=True):
        folder = demand.checked(name)
        proof = read(folder/"verified.json")
        if proof["lock"] != LOCK or proof["branch"] != expected:
            raise ValueError("Unverified tree origin")
        current = pp._load_reusable_raw_trees(folder/"out"/PHY)
        row, = inputs.rows(folder/"trees.tsv")
        if len(current) != int(row["reconciled_families"]):
            raise ValueError("Incomplete previous trees")
        for genes, tree in current.items():
            stored = cache.setdefault(genes, tree)
            if tree.raw_tree_sha256 != stored.raw_tree_sha256:
                raise ValueError("Conflicting unrooted trees")
    return cache


def keys(groups, species, sequences, config, pp, existing, addition):
    audit, reused, fresh, remaining = [], [], [], []
    for i, members in enumerate(groups):
        if not pp.family_requires_reconciliation(members,species):
            continue
        item = existing.get(members)
        if item is None:
            fresh.append(members)
            item = addition.get(members)
        if item is None:
            remaining.append(members)
            continue
        if (members != item.genes or
                item.tree_input_sha256 != pp._family_tree_input_hash(item.family_id,members,sequences,config)):
            raise ValueError("Wrong unrooted tree inputs")
        meta = (i, item.family_id, item.tree_input_sha256, item.raw_tree_sha256)
        if members in existing:
            audit.append(meta)
        reused.append(meta)
    return audit, fresh, reused, remaining


def prepare(pp,files,archive,r,parents):
    policy = r["policy"]
    if (len(parents) != (2 if policy=="neither" else 0)):
        raise ValueError("Wrong secondary tree sources")
    source = demand.checked("R789")
    groups, merges, multi, ref = demand.arm(policy, pp, source)
    if (any(ref[k] != r[k] for k in ("partition","sources","merges")) or
            (len(groups),len(merges),multi) != tuple(int(r[k]) for k in ("n","joins","multi"))):
        raise ValueError("Source, membership or merges differ")
    seq, sp = pp._load_sequence_data(str(frozen("qfo")/"input"),files)
    if sum(map(len,groups))!=len(seq) or {g for group in groups for g in group}!=seq.keys():
        raise ValueError("Not a whole-input partition")
    config = pp.validate_phylogeny_config(pp.PhylogenyConfig(**inputs.CONFIG),files)
    records = [(f"Family{i:07d}", g) for i,g in enumerate(groups)]
    markers = pp.select_species_tree_families(records,sp,seq,archive["species_tree_taxa"])
    if (inputs.compact(sorted(g for _,g in markers)) != r["marker_sha"] or len(markers)!=int(r["markers"])):
        raise ValueError("Different marker sets")
    pool, others = demand.raw_cache(pp)
    pool.update(others)
    extension = extra(pp,parents) if parents else {}
    audit, fresh, reused, remaining = keys(groups,sp,seq,config,pp,pool,extension)
    if (inputs.compact(audit) != r["reuse_sha"] or len(audit) != int(r["reuse"])
            or len(reused)+len(remaining)!=int(r["trees"]) or inputs.compact(fresh)!=r["fresh"]):
        raise ValueError("Changed prior demand")
    print("marker, raw reuse and new tree counts",len(markers),len(reused),len(remaining),flush=True)
    return ({**extension, **pool}, merges, markers, reused, remaining)


def infer(pp,files,out,r,cache,merges,cpu):
    work = out/WORKING
    work.mkdir(parents=True)
    src = demand.ROOT/"R789-qfo"/r["policy"]/WORKING/inputs.CANDIDATES
    target = work/inputs.CLUSTERS
    shutil.copyfile(src,target)
    if digest(target) != r["partition"]:
        raise ValueError("Changed family input")
    calls = []
    def supply(path):
        if calls or path!=out/PHY or any(path.iterdir()):
            raise ValueError("Cache must only supply raw trees to a fresh directory")
        calls.append(path)
        return cache

    with patch.object(pp, "_load_reusable_raw_trees", supply):
        stage = pp.run_phylogeny_stage(str(frozen("qfo")/"input"), str(out), files,
                                       pp.PhylogenyConfig(**inputs.CONFIG), cpu,
                                       membership_constraints=merges)
    if len(calls)!=1 or stage.species_tree_checkpoint_hit:
        raise ValueError("Unexpected use of prior output")


def receipt(pp,out,r,archive,cache,markers,reused,remaining):
    phy = out/PHY
    manifest = read(phy/"provenance_manifest.json")
    summary = manifest["results"]
    used = manifest["species_tree_inference"]["selected_family_ids"]
    if (manifest["input_cluster_sha256"]!=r["partition"] or
            manifest["tools"]!=archive["tools"] or manifest["input_proteomes"]!=archive["input_proteomes"]
            or any(manifest[k]!=v for k,v in inputs.CONFIG.items())
            or manifest["membership_reconciliation"]["policy"]!="high_confidence_pair"
            or used!=[name for name,_ in markers] or summary["species_tree_checkpoint_hit"]
            or summary["candidate_families"]!=int(r["n"]) or summary["species_tree_families"]!=len(markers)
            or summary["checkpoint_hits"]!=len(reused) or summary["reconciled_families"]!=int(r["trees"])
            or summary["bypassed_families"]+summary["reconciled_families"]!=int(r["n"])):
        raise ValueError("Native phylogeny manifest mismatch")
    current = pp._load_reusable_raw_trees(phy)
    found, raw, new = [], [], {}
    for members,item in current.items():
        i = int(item.family_id.removeprefix("Family"))
        raw.append((i,item.tree_input_sha256,item.raw_tree_sha256))
        if members in cache:
            old = cache[members]
            if item.raw_tree_sha256!=old.raw_tree_sha256:
                raise ValueError("Different raw tree")
            found.append((i,old.family_id,old.tree_input_sha256,old.raw_tree_sha256))
        else:
            new[item.family_id] = members
    if (len(current)!=int(r["trees"]) or sorted(found)!=reused
            or [new[k] for k in sorted(new)]!=remaining
            or len(list((phy/"gene_trees").glob("*.raw.nwk")))!=len(current)):
        raise ValueError("Tree sources differ")
    for folder in ("candidate_fastas","alignments"):
        if {f.stem for f in (phy/folder).glob("*.faa")}!=new.keys():
            raise ValueError("Incomplete fresh reconstruction")
    result = dict(policy=r["policy"],**{k:summary[k] for k in prior.COUNTS},aligned=len(new),
                  raw_sha=inputs.compact(sorted(raw)),reuse_sha=inputs.compact(reused),
                  guide=digest(phy/prior.FILES[0]),pairs=digest(phy/prior.FILES[1]),
                  events=digest(phy/prior.FILES[3]),output=digest(out/WORKING/inputs.CLUSTERS))
    return result


def run(name,key,parents):
    if (not name.endswith("-qfo") or key not in RUNS or task_cpus() not in range(1,13)
            or shutil.disk_usage(REC).free < 220*2**30):
        raise ValueError("Unexpected resources or study")
    dest = demand.ROOT/name
    dest.mkdir()
    out, clock = dest/"out", {}
    with timed(clock,"preparation"):
        r = plan(key)
        pp,files,archive,_ = inputs.check_files("qfo")
        from fresh_cli import timing
        cores = list(timing.pin_cores(task_cpus()))
        cache,merges,markers,reused,fresh = prepare(pp,files,archive,r,parents)
    with timed(clock,"inference"):
        infer(pp,files,out,r,cache,merges,len(cores))
    with timed(clock,"checks"):
        audit = receipt(pp,out,r,archive,cache,markers,reused,fresh)
    table(dest/"trees.tsv",[audit])
    keep = [out/PHY/f for f in (*prior.FILES,"provenance_manifest.json")]
    keep.extend((out/WORKING/inputs.CLUSTERS,dest/"trees.tsv"))
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          lock=LOCK,branch=r["policy"],pin=prior.PIN,clock=clock,parents=list(parents),cores=cores,
          files={f.relative_to(dest).as_posix():digest(f) for f in keep}))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("name")
    cli.add_argument("key",choices=RUNS)
    cli.add_argument("parents",nargs="*")
    args = cli.parse_args()
    run(args.name,args.key,args.parents)
