"""R812-815. Matched R138 secondary inference on fixed QfO copy interventions."""
import faulthandler
from hashlib import sha256
from itertools import groupby
import os
from pathlib import Path
import shutil
import sys
from unittest.mock import patch

import numpy as np

import copy_design as design
import copy_demand as demand
import expansion_guide as guide
import expansion_inputs as src
import expansion_phy as tree
from common import HERE, REC, PHY, SPEED, WORKING, digest, read, timed, task_cpus, write
from panel import rows
from report import table
from timed_results import fingerprint
from validation_register import records

HOME = REC/"production/R139-qfo-phy"
EXTRA = "orthohmm_recovery.tsv"
KEEP = [Path(PHY)/k for k in (*tree.FILES,EXTRA)]+[Path(WORKING)/src.CLUSTERS]


def setup():
    import orthohmm.orthohmm as app
    import orthohmm.phylogeny_pipeline as pp
    from orthohmm.search import engine
    package = read(HERE/"R138_frozen.json")
    root = REC/package["build"]/"orthohmm"
    if (Path(app.__file__).parent != root or Path(pp.__file__).parent != root
            or package["status"] != "frozen" or package["python"] != sys.version
            or not engine.is_c_available() or package["dirty"]
            or any(digest(root/f)!=v for f,v in package["files"].items())):
        raise ValueError("Changed R138 inference package")
    old = read(HOME/"manifest.json")
    panel = read(SPEED/"head35/panel/freeze.json")
    os.environ["PATH"] = panel["spec"]["path"]
    for tool in ("mafft","FastTree"):
        p = shutil.which(tool)
        if not p or digest(p) != panel["identity"]["files"][p]:
            raise ValueError("Unverified tools")
    files = [r["filename"] for r in read(HOME/"out"/PHY/"provenance_manifest.json")["input_proteomes"]]
    return app, pp, files, old


def check(plan):
    app, pp, files, old = setup()
    ref, = records("R222_ledger",experiment="R139")
    stamp = HOME/"verified.json"
    current = read(stamp)
    if (digest(stamp) != plan["control"] or old["inputs"] != {k:digest(HOME/"input"/k) for k in files}
            or list(app.fetch_fasta_files(str(HOME/"input"))) != files
            or any(digest(HOME/p)!=v for p,v in current["files"].items())
            or fingerprint(HOME)!=ref["search"]
            or digest(HOME/"out"/WORKING/"orthohmm_edges.txt")!=ref["edges"]):
        raise ValueError("Primary products or proteomes changed")
    if plan["policy"]!="observed":
        previous = demand.checked("R812")
        control, = rows(previous/"response.tsv")
        if (control["policy"] != "observed" or read(previous/"verified.json")["script"]!=digest(__file__)
                or any(digest(previous/"out"/p)!=digest(HOME/"out"/p) for p in KEEP)):
            raise ValueError("Missing exact positive control")
    raw = demand.checked(plan["parent"])
    proof = read(raw/"verified.json")
    before, = rows(raw/"trees.tsv")
    branch = "expanded" if plan["policy"]=="observed" else plan["policy"]
    if proof["branch"]!=branch or proof["pin"]!=tree.PIN:
        raise ValueError("Unmatched intervention")
    home = raw/"out"/PHY
    manifest = read(home/"provenance_manifest.json")
    trees = pp._load_reusable_raw_trees(home)
    if (int(plan["trees"])!=len(trees)
            or before.get("raw_trees",before.get("raw_sha")) != guide.cache_digest(trees)
            or manifest["input_cluster_sha256"]!=plan["partition"]):
        raise ValueError("Changed raw trees")
    source = demand.checked("R789")
    groups, constraints, _, pin = demand.arm(plan["policy"], pp, source)
    marker_ids = manifest["species_tree_inference"]["selected_family_ids"]
    lookup = {f"Family{i:07d}":g for i,g in enumerate(groups)}
    if (any(plan[k]!=pin[k] for k in ("partition","sources","merges"))
            or src.compact(sorted(lookup[k] for k in marker_ids)) != plan["marker_sha"]
            or any(lookup.get(item.family_id)!=g for g,item in trees.items())):
        raise ValueError("Changed markers or tree membership")
    return app,pp,files,raw,trees,constraints,source/plan["policy"]


def secondary(app, parts, files, dest, threads):
    from orthohmm import recovery_pipeline
    from orthohmm.accuracy import load_accuracy_checkpoint
    from orthohmm.metrics import PipelineMetrics
    from orthohmm.search.sequences import SequenceStore
    trace = REC/"results/R001-qfo"
    parent, = records("TRACE_inventory",experiment="R001",dataset="qfo")
    meta = trace/parent["receipt"]
    pre = trace/"pre_refine.npy"
    if digest(meta)!=parent["sha256"] or digest(pre)!=read(meta)["files"][pre.name]:
        raise ValueError("Wrong pre-refinement group labels")
    names,sp,q,t,s = load_accuracy_checkpoint(HOME/"out"/WORKING/"high_sensitivity_checkpoint")
    inputs = str(HOME/"input")
    raw = app.get_sequence_lengths(inputs,files)
    order = np.argsort(np.asarray([str(x["name"]) for x in raw]),kind="stable")
    if names!=[str(x["name"]) for x in raw[order]]:
        raise ValueError("Inconsistent gene order")
    previous = np.load(pre,allow_pickle=False)
    groups = recovery_pipeline.read_labels(parts/"refined.txt",names)
    store = SequenceStore.from_fasta_directory(inputs,files)
    conf = read(HOME/"metrics.json")["metadata"]
    if not conf["family_recovery"] or conf["search_result_order"]!="canonical":
        raise ValueError("Unexpected primary search")
    path = dest/"secondary.json"
    with PipelineMetrics(str(path)) as m:
        result = recovery_pipeline.recover_families(
            previous=previous, sequence=groups, cluster_path=dest/"out"/WORKING/src.CLUSTERS,
            gene_names=names, gene_ids={g:i for i,g in enumerate(names)}, sp=sp,
            lengths=raw[order]["length"], store=store, hits=(q,t,s),
            matrix=conf["substitution_matrix"], threshold=conf["evalue_threshold"],
            threads=threads, phylogenetic=True, metrics=m)
    counters = read(path)
    if counters["status"]!="complete" or result is None:
        raise ValueError("Incomplete secondary search")
    return result,counters["counts"]


def with_roots(outcomes, hogs):
    # Constrained root memberships are invariant, even when the choice
    # of rooting changes event calls. Do not require identical row order.
    ref = groupby(hogs,key=lambda r:r["source_family"])
    for out,(key,part) in zip(outcomes,ref,strict=True):
        groups = sorted(tuple(sorted(r["genes"].split(","))) for r in part)
        actual = sorted(tuple(sorted(g)) for g in out.root_groups)
        if key!=out.family_id or groups!=actual:
            raise ValueError("Rerooting changed the constrained groups")
        yield out


def pair_hash(pairs):
    result = sha256()
    n = 0
    for a,b,c in pairs:
        result.update(f"{a}\t{b}\t{c}\n".encode())
        n += 1
    return n,result.hexdigest()


def infer(pp,raw,files,recovery,dest,trees,merges,threads):
    out = dest/"out"
    used, evidence = [], []
    ordered = pp._ordered_pair_rows

    def existing(directory):
        if used or directory!=out/PHY or any(directory.iterdir()):
            raise ValueError("Unexpected cache access")
        used.append(len(trees))
        return trees

    def before_join(outcomes):
        hogs = rows(raw/"out"/PHY/tree.FILES[-1])
        count = sum(1 for _ in with_roots(outcomes,hogs))
        pairs = ordered(outcomes)
        evidence.append((count,*pair_hash(pairs)))
        return pairs

    with patch.object(pp,"_load_reusable_raw_trees",existing), \
         patch.object(pp,"_ordered_pair_rows",before_join):
        pp.run_phylogeny_stage(str(HOME/"input"),str(out),files,
                pp.PhylogenyConfig(**src.CONFIG),threads,membership_constraints=merges,recovery=recovery)
    if used!=[len(trees)] or len(evidence)!=1:
        raise ValueError("Incomplete inference")
    return evidence[0]


def audit(pp,plan,counters,raw,out,observed):
    groups, n, membership = observed
    path = out/PHY
    base = raw/"out"/PHY
    before, after = (read(x/"provenance_manifest.json") for x in (base,path))
    a,b = before["results"],after["results"]
    common = ["tools","input_cluster_sha256","input_proteomes","species_tree_taxa"]
    invariant = ("candidate_families","reconciled_families","bypassed_families","species_tree_families")
    counts = after["family_recovery"]
    trees = pp._load_reusable_raw_trees(path)
    original, = rows(raw/"trees.tsv")
    markers = "selected_family_ids"
    if (any(before[k]!=after[k] for k in common) or any(a[k]!=b[k] for k in invariant)
            or any(after[k]!=v for k,v in src.CONFIG.items())
            or before["species_tree_inference"][markers]!=after["species_tree_inference"][markers]
            or groups!=int(plan["n"]) or n+counts["cross_family_pairs"]!=b["ortholog_pairs"]
            or len(trees)!=b["checkpoint_hits"] or len(trees)!=int(plan["trees"])
            or b["remapped_checkpoint_hits"] or b["species_tree_checkpoint_hit"]
            or counts["cross_family_confidence"]!="medium"
            or after["membership_reconciliation"]["policy"]!="high_confidence_pair"
            or guide.cache_digest(trees)!=original.get("raw_trees",original.get("raw_sha"))
            or digest(path/guide.GUIDE)!=digest(base/guide.GUIDE)
            or any(any((path/k).glob("*.faa")) for k in ("alignments","candidate_fastas"))):
        raise ValueError("Changed phylogenetic substrate")
    if plan["policy"]=="observed":
        historic = read(HOME/"metrics.json")["counts"]
        expected = {k:v for k,v in historic.items() if k.startswith("recovery_")}
        if (counters!=expected or counts!=read(HOME/"out"/PHY/"provenance_manifest.json")["family_recovery"]
                or any(digest(out/k)!=digest(HOME/"out"/k) for k in KEEP)
                or n!=design.reference()["root"][0]):
            raise ValueError("Did not reproduce R139")
    return dict(policy=plan["policy"], parent=plan["parent"], raw=guide.cache_digest(trees),
                guide=digest(path/guide.GUIDE), **counters, **{k:b[k] for k in tree.COUNTS},
                before_joins=n, within=membership, additions=counts["cross_family_pairs"],
                recovered_families=counts["families"], source_families=counts["source_families"],
                **{k:counts["evidence"].get(k,0) for k in ("hmm_island","hmm_complement")},
                **{k:counts["root_choices"].get(k,0) for k in (
                    "reference","midpoint","reference_unresolved_midpoint")},
                product=digest(path/tree.FILES[1]), evidence=digest(path/EXTRA))


def run(label,policy):
    faulthandler.enable()
    threads = task_cpus()
    if (label.split("-")[1]!="qfo" or threads!=4 or shutil.disk_usage(REC).free < 220*2**30):
        raise ValueError("Unexpected resources or study")
    plan = design.get(policy)
    design.reference()
    dest = REC/"results"/label
    (dest/"out"/WORKING).mkdir(parents=True)
    clock = {}
    with timed(clock,"verified_inputs"):
        app,pp,files,raw,trees,merges,parts = check(plan)
        shutil.copyfile(parts/WORKING/src.CANDIDATES,dest/"out"/WORKING/src.CLUSTERS)
    with timed(clock,"secondary_search"):
        recovery,counts = secondary(app,parts,files,dest,threads)
    with timed(clock,"tree_replay"):
        pre = infer(pp,raw,files,recovery,dest,trees,merges,threads)
    with timed(clock,"audit"):
        result = audit(pp,plan,counts,raw,dest/"out",pre)
    table(dest/"response.tsv",[result])
    keep = [dest/"out"/p for p in KEEP]
    keep.extend([dest/"secondary.json",dest/"response.tsv",dest/"out"/PHY/"provenance_manifest.json"])
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__),clock=clock,plan=plan,branch=policy,pin=tree.PIN,
          controls=[design.LOCK,design.ROOTS],parent=digest(raw/"verified.json"),
          files={p.relative_to(dest).as_posix():digest(p) for p in keep}))


if __name__=="__main__":
    run(*sys.argv[1:])
