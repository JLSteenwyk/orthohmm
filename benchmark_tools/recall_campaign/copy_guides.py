"""R818-823. Replay identical raw gene trees with the paired QfO guide."""
import os
import shutil
import sys
from unittest.mock import patch

from common import HERE, REC, PHY, WORKING, digest, frozen, read, task_cpus, timed, write
import copy_demand as demand
import copy_phy as native
import expansion_guide as original
import expansion_inputs as src
import expansion_phy as phy
from panel import rows
from report import table
from validation_register import records

LOCK = "97853e758525d78751e823e2bb4c8a31a2ae0f53f8c56a922b0d483f63fb9e46"
SOURCES = {"observed":"R661", **{v:k for k,v in native.RUNS.items()}}
PAIRS = (("observed","no_large"),("no_medium","neither"))
REPLAYS = {"R819":("observed","observed"), "R820":PAIRS[0], "R821":PAIRS[1],
           "R822":PAIRS[0][::-1], "R823":PAIRS[1][::-1]}


def plans(data):
    if {r["policy"] for r in data} != set(SOURCES) or len(data)!=4:
        raise ValueError("Expected all four native cells")
    by = {r["policy"]:r for r in data}
    a,b,c,d = [by[p] for p in ("observed","no_medium","no_large","neither")]
    if (len({r["partition"] for r in data})!=4 or any(int(r["markers"])!=25 for r in data)
            or a["marker_sha"]!=b["marker_sha"] or c["marker_sha"]!=d["marker_sha"]
            or a["marker_sha"]==c["marker_sha"]):
        raise ValueError("Unexpected family or marker design")
    for key,(home,donor) in REPLAYS.items():
        x,y = by[home],by[donor]
        yield dict(experiment=key,policy=home,parent=SOURCES[home],donor=donor,source=SOURCES[donor],
                   partition=x["partition"],merges=x["merges"],groups=x["n"],trees=x["trees"],
                   home_markers=x["marker_sha"],donor_markers=y["marker_sha"],protocol=LOCK)


def design():
    if digest(HERE/"COPY_GUIDES.md")!=LOCK:
        raise ValueError("Guide protocol changed")
    data = list(rows(demand.checked("R795")/"plans.tsv"))
    old = [{k:v for k,v in r.items() if k!="dataset"} for r in records("R795_plans")]
    if old!=data:
        raise ValueError("Different R795 plan")
    return list(plans(data))


def parent(policy):
    run = SOURCES[policy]
    home = demand.checked(run)
    receipt = read(home/"verified.json")
    orig = run=="R661"
    if (receipt["branch"]!=("expanded" if orig else policy) or receipt["pin"]!=phy.PIN
            or receipt["script"]!=digest(phy.__file__ if orig else native.__file__)
            or (not orig and receipt["lock"]!=native.LOCK)):
        raise ValueError("Wrong native source")
    r, = rows(home/"trees.tsv")
    path = home/"out"/PHY
    if digest(path/original.GUIDE)!=r["guide"]:
        raise ValueError("Changed guide")
    return home,path,r["raw_trees" if orig else "raw_sha"]


def identity(out, home, job):
    items = [PHY+"/"+name for name in phy.FILES[1:]] + [WORKING+"/"+src.CLUSTERS]
    same = [digest(out/p)==digest(home/"out"/p) for p in items]
    if job=="R819" and not all(same):
        raise ValueError(("Positive control changed",[k for k,ok in zip(items,same) if not ok]))
    return dict(same_files=sum(same),tested_files=len(items))


def swap(pp, files, plan, dest, cores):
    key = plan["experiment"]
    home,source,expected = parent(plan["policy"])
    alt,other,_ = parent(plan["donor"])
    guide = other/original.GUIDE
    def tree(p):
        return pp.parse_species_tree(p/original.GUIDE,files).tree
    supplied = tree(other)
    report = original.compare(tree(source),supplied)
    if key!="R819" and digest(guide)==digest(source/original.GUIDE):
        raise ValueError("Identical donor file: no swap needed")
    archive = read(source/"provenance_manifest.json")
    out = dest/"out"
    (out/WORKING).mkdir(parents=True)
    root = demand.checked("R789")
    _,merges,_,_ = demand.arm(plan["policy"],pp,root)
    work = root/plan["policy"]/WORKING
    seeds = out/WORKING/src.CLUSTERS
    shutil.copyfile(work/src.CANDIDATES,seeds)
    if (digest(seeds)!=plan["partition"] or digest(work/src.MERGES)!=plan["merges"]
            or archive["input_cluster_sha256"]!=plan["partition"]):
        raise ValueError("Wrong fixed family set")
    config = dict(src.CONFIG,species_tree_mode="supplied",species_tree=str(guide))
    loader = pp._load_reusable_raw_trees
    cache = loader(source)
    if len(cache)!=int(plan["trees"]) or original.cache_digest(cache)!=expected:
        raise ValueError("Changed raw tree inventory")
    loads = []
    def supply(p):
        if loads or p!=out/PHY or any(p.iterdir()):
            raise ValueError("Expected a clean replay")
        loads.append(p)
        return cache
    with patch.object(pp,"_load_reusable_raw_trees",supply):
        pp.run_phylogeny_stage(str(frozen("qfo")/"input"),str(out),files,
            pp.PhylogenyConfig(**config),cores,membership_constraints=merges)
    phy_dir = out/PHY
    manifest = read(phy_dir/"provenance_manifest.json")
    counts = manifest["results"]
    if (len(loads)!=1 or any(manifest[k]!=v for k,v in config.items() if k!="species_tree")
            or manifest["species_tree_source"]!=str(guide)
            or manifest["membership_reconciliation"]["policy"]!="high_confidence_pair"
            or any(manifest[k]!=archive[k] for k in ("tools","input_proteomes","input_cluster_sha256"))
            or original.compare(tree(phy_dir),supplied)["different_clades"]):
        raise ValueError("Not the intended guide comparison")
    if (counts["checkpoint_hits"]!=len(cache) or counts["reconciled_families"]!=len(cache)
            or counts["candidate_families"]!=int(plan["groups"]) or counts["remapped_checkpoint_hits"]
            or counts["species_tree_families"] or original.cache_digest(loader(phy_dir))!=expected
            or any((phy_dir/"alignments").glob("*.faa")) or any((phy_dir/"candidate_fastas").glob("*.faa"))):
        raise ValueError("Unexpected reconstruction")
    return dict(**plan,**report,**identity(out,home,key),**{k:counts[k] for k in phy.COUNTS},
                home=digest(home/"verified.json"),source_raw=expected,other=digest(alt/"verified.json"),
                home_guide=digest(source/original.GUIDE),donor_guide=digest(guide),
                result_guide=digest(phy_dir/original.GUIDE))


def run(name):
    key,study = name.split("-")
    if study!="qfo" or not 1<=task_cpus()<=4 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Wrong resources or study")
    dest = REC/"results"/name
    dest.mkdir()
    log = {}
    with timed(log,"validation"):
        phy.spec(study)
        pp,files,_,_ = src.check_files(study)
        if design()!=records("R818_plan"):
            raise ValueError("Different plan")
        plan, = records("R818_plan",experiment=key)
        if key!="R819":
            test = demand.checked("R819")
            row, = rows(test/"guides.tsv")
            if (read(test/"verified.json")["script"]!=digest(__file__)
                    or row["experiment"]!="R819" or row["same_files"]!=row["tested_files"]):
                raise ValueError("Positive control required")
        from fresh_cli import timing
        cores = list(timing.pin_cores(task_cpus()))
    with timed(log,"swap"):
        record = swap(pp,files,plan,dest,len(cores))
    table(dest/"guides.tsv",[record])
    keep = [dest/"out"/PHY/n for n in (*phy.FILES,"provenance_manifest.json")]
    keep.extend((dest/"out"/WORKING/src.CLUSTERS,dest/"guides.tsv"))
    write(dest/"verified.json",dict(dataset=study,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
                branch=plan["policy"],pin=phy.PIN,protocol=LOCK,stages=log,cpu_ids=cores,
                files={str(p.relative_to(dest)):digest(p) for p in keep}))


if __name__=="__main__":
    run(*sys.argv[1:])
