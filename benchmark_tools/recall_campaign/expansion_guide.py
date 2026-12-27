"""R663/664. Swap inferred guides without changing the raw gene trees or family sets."""
import os
from pathlib import Path
import shutil
import sys
from unittest.mock import patch

from common import REC, PHY, WORKING, digest, frozen, read, task_cpus, timed, write
import expansion_inputs as src
import expansion_phy as phy
from panel import rows
from report import table


BRANCHES = {"original":"R660","expanded":"R661"}
GUIDE = phy.FILES[0]


def clades(tree):
    tips = tuple(sorted(n.taxon.label for n in tree.leaf_node_iter()))
    if len(set(tips))!=len(tips):
        raise ValueError("Repeated tips")
    groups = {tuple(sorted(n.taxon.label for n in v.leaf_iter())) for v in tree.internal_nodes()}
    if tips not in groups:
        raise ValueError("Incomplete species tree")
    return tips,groups-{tips}


def compare(left,right):
    taxa, a = clades(left)
    other, b = clades(right)
    if taxa!=other:
        raise ValueError("Species differ")
    return dict(taxa=len(taxa),home_clades=len(a),donor_clades=len(b),shared_clades=len(a&b),
                different_clades=len(a^b),home_nested=src.compact(sorted(a)),donor_nested=src.compact(sorted(b)))


def data(label,branch):
    base = REC/f"results/{BRANCHES[branch]}-{label}"
    v = read(base/"verified.json")
    if (v["pin"]!=phy.PIN or v["script"]!=digest(phy.__file__) or v["dataset"]!=label or
            v["branch"]!=branch or any(digest(base/k)!=pin for k,pin in v["files"].items())):
        raise ValueError("Changed original inference")
    record, = rows(base/"trees.tsv")
    if record["branch"]!=branch or record["guide"]!=digest(base/"out"/PHY/GUIDE):
        raise ValueError("Wrong guide")
    return base,record


def cache_digest(cache):
    return src.compact(sorted((int(x.family_id.removeprefix("Family")),
                               x.tree_input_sha256,x.raw_tree_sha256) for x in cache.values()))


def swap(pp,files,label,branch,cores,dest):
    home,r = data(label,branch)
    donor, = (n for n in BRANCHES if n!=branch)
    alt,other = data(label,donor)
    guide = alt/"out"/PHY/GUIDE
    source = home/"out"/PHY
    current = pp.parse_species_tree(source/GUIDE,files).tree
    supplied = pp.parse_species_tree(guide,files).tree
    report = compare(current,supplied)
    out = dest/"out"
    (out/WORKING).mkdir(parents=True)
    full = frozen(label)
    old = full/"out"/WORKING
    constraints = read(old/src.MERGES) if branch=="expanded" else None
    origin = old/src.CANDIDATES if branch=="expanded" else frozen(label,"seq")/"out"/WORKING/src.CLUSTERS
    seeds = out/WORKING/src.CLUSTERS
    shutil.copyfile(origin,seeds)
    if digest(seeds)!=r["input_sha"]:
        raise ValueError("Changed candidate groups")
    cfg = dict(src.CONFIG,species_tree_mode="supplied",species_tree=str(guide))
    loader = pp._load_reusable_raw_trees
    cache = loader(source)
    if len(cache)!=int(r["reconciled_families"]) or cache_digest(cache)!=r["raw_trees"]:
        raise ValueError("Unexpected raw tree cache")
    def verified(directory):
        if directory!=out/PHY or any(directory.iterdir()):
            raise ValueError("Nonempty target")
        return cache
    with patch.object(pp,"_load_reusable_raw_trees",verified):
        pp.run_phylogeny_stage(str(full/"input"),str(out),files,pp.PhylogenyConfig(**cfg),
            cores,membership_constraints=constraints)
    new = out/PHY
    meta = read(new/"provenance_manifest.json")
    original = read(source/"provenance_manifest.json")
    if (any(meta[k]!=v for k,v in cfg.items() if k!="species_tree") or
            meta["species_tree_source"]!=str(guide) or meta["tools"]!=original["tools"] or
            meta["input_proteomes"]!=original["input_proteomes"] or meta["input_cluster_sha256"]!=r["input_sha"]):
        raise ValueError("Wrong supplied-mode execution")
    if compare(pp.parse_species_tree(new/GUIDE,files).tree,supplied)["different_clades"]:
        raise ValueError("Not the intended rooted guide")
    counts = meta["results"]
    if (counts["checkpoint_hits"]!=len(cache) or counts["reconciled_families"]!=len(cache)
            or counts["candidate_families"]!=int(r["candidate_families"])
            or counts["species_tree_families"]!=0 or counts["remapped_checkpoint_hits"]!=0
            or cache_digest(loader(new))!=r["raw_trees"] or
            any((new/"alignments").glob("*.faa")) or any((new/"candidate_fastas").glob("*.faa"))):
        raise ValueError("Gene trees not held fixed")
    return dict(branch=branch,guide_source=donor,**report,**{k:counts[k] for k in phy.COUNTS},
                source_raw=r["raw_trees"],home_guide=r["guide"],donor_guide=other["guide"],
                result_guide=digest(new/GUIDE),home=digest(home/"verified.json"),
                donor=digest(alt/"verified.json"))


def run(name,branch):
    label = name.split("-")[1]
    dest = REC/"results"/name
    if label not in src.LABELS or shutil.disk_usage(REC).free<220*1024**3:
        raise ValueError("Unknown study or inadequate disk")
    dest.mkdir()
    log = {}
    with timed(log,"validation"):
        phy.spec(label)
        pp,files,_,_ = src.check_files(label)
        from fresh_cli import timing
        cores = timing.pin_cores(task_cpus())
    with timed(log,"supplied"):
        row = swap(pp,files,label,branch,len(cores),dest)
    table(dest/"guides.tsv",[row])
    receipt = [Path("out")/PHY/x for x in (*phy.FILES,"provenance_manifest.json")]
    receipt.extend([Path("out")/WORKING/src.CLUSTERS,Path("guides.tsv")])
    write(dest/"verified.json",dict(dataset=label,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
        branch=branch,pin=phy.PIN,cpu_ids=cores,stages=log,files={str(p):digest(dest/p) for p in receipt}))


if __name__=="__main__":
    run(*sys.argv[1:])
