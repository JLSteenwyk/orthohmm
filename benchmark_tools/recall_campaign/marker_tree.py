"""R183. Development-only marker substitution before actual MAFFT/FastTree and reconciliation."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import orthohmm.orthohmm
from orthohmm import phylogeny_pipeline as pp
_launch_path = list(sys.path)
from marker_support import failures, summarize, load_accuracy_checkpoint
from marker_ceiling import components
from placement import splits
from common import REC, HERE, WORK, PHY, WORKING, read, write, digest, task_cpus, timed, labels, read_groups
from confirmation_design import check_build
from reference import native_pairs
from report import table
from sim_replay import summary, closure
from sim_cli import case_inputs, run_arm, command_for
from timed_results import fingerprint


SOURCE = "51399c90c6ca7f845396f47a809dcc7646e83578afd314feb93b5772aed40493"


def rooted(path, species):
    import dendropy
    t = dendropy.Tree.get(path=str(path), schema="newick", preserve_underscores=True)
    if {x.taxon.label for x in t.leaf_node_iter()} != set(species):
        raise ValueError("Unexpected leaves")
    return {frozenset(z.taxon.label for z in node.leaf_iter())
            for node in t.internal_nodes() if node != t.seed_node}


def taxa_keys(sp, comp, keys):
    a,b = np.divmod(keys,len(sp))
    return keys[comp[sp[a]] != comp[sp[b]]]


def select(markers, owners, expected):
    if len(set(g for m in markers for g in m)) != sum(map(len,markers)):
        raise ValueError("Reused gene")
    if any(len(m) < 2 or len({owners[g] for g in m}) != len(m) for m in markers):
        raise ValueError("Not a single-copy marker")
    if {owners[g] for m in markers for g in m} != set(expected):
        raise ValueError("Missing species")
    return [(f"Strict{i:05d}",tuple(sorted(m))) for i,m in enumerate(markers)]


def child(path, args):
    # The only intervention in the phylogenetic arm is marker selection.
    # Legacy scoring helpers have added their checkout ahead of the tested
    # package. Spawned workers must instead inherit the verified launch path.
    if Path(pp.__file__).resolve().parent != REC/"frozen01/orthohmm":
        raise ValueError("Wrong inference package")
    sys.path[:] = _launch_path
    markers = read(path)
    def choose(records, owners, sequences, expected):
        return select(markers, owners, expected)
    pp.select_species_tree_families = choose
    sys.argv = ["orthohmm", *args]
    orthohmm.orthohmm.main(args)


def infer(folder, dest, prepared, markers):
    name, truth, records, _, _ = prepared
    seq = dest/"seq"
    seq_result = run_arm(seq,"seq",prepared,REC/"frozen01")
    phy = dest/"phy"
    phy.mkdir()
    (phy/"out").mkdir()
    shutil.copytree(seq/"input",phy/"input")
    write(phy/"markers.json",markers)
    cmd = command_for("new-phy",phy,sys.executable,"mafft")
    cmd[cmd.index("-c")+1] = "4"
    call = [sys.executable,__file__,"--child",str(phy/"markers.json"),*cmd[3:],"--family_recovery"]
    write(phy/"command.json",dict(command=call,source=digest(__file__)))
    with (phy/"native.log").open("x") as log:
        subprocess.run(call,cwd=phy,stdout=log,stderr=subprocess.STDOUT,check=True)
    info = read(phy/"metrics.json")["metadata"]
    if (not info["family_recovery"] or info["species_tree_mode"]!="infer" or
            info["cpu_budget"] != 4 or info["phylogeny"] != "reconcile"):
        raise ValueError("Wrong mode")
    for r in records:
        if digest(phy/"input"/Path(r["absolute_path"]).name) != r["sha256"]:
            raise ValueError("Changed input")
    if len({fingerprint(x) for x in (folder,seq,phy)}) != 1:
        raise ValueError("Changed initial HMM")
    for name in ("phylogeny_candidate_superfamilies.txt","phylogeny_candidate_merges.json"):
        if digest(phy/"out"/WORKING/name) != digest(folder/"out"/WORKING/name):
            raise ValueError("Candidate partition changed")
    return seq_result


def evaluate(folder, row, stage, dest, parent):
    prepared = case_inputs(row,stage)
    name,truth,records,owners,_ = prepared
    base = folder/"out"/WORKING
    names,sp,*_ = load_accuracy_checkpoint(base/"high_sensitivity_checkpoint")
    sp = np.array(sp,np.int32)
    ids = {v:i for i,v in enumerate(names)}
    groups = list(read_groups(base/"phylogeny_candidate_superfamilies.txt",ids))
    comp = components(groups,sp)
    path = parent/(name+".json")
    if digest(path)!=read(parent/"verified.json")["files"][path.name]:
        raise ValueError("Marker inputs changed")
    markers = read(path)["markers"]["strict"]
    stats = summarize(markers,labels(groups,len(sp)),sp)
    if not stats["admissible"]:
        return []
    case = dest/name
    case.mkdir()
    seq_result = infer(folder,case,prepared,[[names[i] for i in marker] for marker in markers])
    leaves = set(owners.values())
    true_dir = (WORK/"publication_variable_simulation_panel_v2/native"/name if stage=="dev"
                else REC/f"simulation/{stage}/native"/row["parent"])
    ref = true_dir/"T/ExtantTree.nwk"
    root = case/"phy"/"out"/PHY
    tree = root/"species_tree.rooted.nwk"
    exp,got = splits(ref,leaves),splits(tree,leaves)
    rexp,rgot = rooted(ref,leaves),rooted(tree,leaves)
    if not exp or not got:
        raise ValueError("Empty reference topology")
    pos = np.array(sorted(min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b])
                          for a,b in truth["ortholog_pairs"]),np.int64)
    seq_file = case/"seq"/"out"/"orthohmm_orthogroups.txt"
    seq = closure(labels(read_groups(seq_file,ids,named=True),len(sp)),sp)
    if any(seq_result[k]!=v for k,v in summary(seq,pos).items() if k in ("tp","fp","fn")):
        raise ValueError("Sequence scores changed")
    phy_file = root/"orthohmm_pairwise_orthologs.tsv"
    phy = native_pairs(phy_file,ids,sp)
    result = []
    for mode,calls in (("seq",seq),("phy_strict",phy)):
        bridge = summary(taxa_keys(sp,comp,calls),taxa_keys(sp,comp,pos))
        result.append(dict(case=name,stage=stage,mode=mode,**stats,true_splits=len(exp),common=len(exp&got),
             rf=len(exp^got),split_fraction=len(exp&got)/len(exp),topology_gate=5*len(exp&got)>=4*len(exp),
             true_clades=len(rexp),common_clades=len(rexp&rgot),rooted_rf=len(rexp^rgot),
             **summary(calls,pos),bridge_tp=bridge["tp"],bridge_fp=bridge["fp"],bridge_fn=bridge["fn"]))
    write(dest/(name+".json"),dict(tree=digest(tree),expected=digest(ref),phy=digest(phy_file),
          seq=digest(seq_file),markers=digest(path),search=fingerprint(folder)))
    return result


def main(dest):
    check_build()
    parent = REC/"results/R182-failed"
    if (Path(orthohmm.orthohmm.__file__).resolve().parent != REC/"frozen01/orthohmm"
            or task_cpus()!=4 or digest(parent/"verified.json") != SOURCE):
        raise ValueError("Unexpected build, allocation or markers")
    dest.mkdir()
    clock = {}
    output = []
    for folder,row,stage in failures():
        with timed(clock,f"{row['condition']}_{row['seed']}"):
            output.extend(evaluate(folder,row,stage,dest,parent))
    if len(output)!=4:
        raise ValueError("Expected two cases")
    table(dest/"scores.tsv",output)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="failed",clock=clock,
          source=digest(__file__),parent=SOURCE,files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__ == "__main__":
    if sys.argv[1] == "--child":
        child(Path(sys.argv[2]),sys.argv[3:])
    else:
        main(REC/"results"/sys.argv[1])
