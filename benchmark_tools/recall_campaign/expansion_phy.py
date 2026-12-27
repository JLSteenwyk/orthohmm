"""R660/661: native post-search Phy ablation with verified raw-tree reuse only."""
import os
from pathlib import Path
import shutil
import sys
from unittest.mock import patch

from common import HERE, REC, PHY, WORKING, digest, frozen, read, task_cpus, timed, write
import expansion_inputs as src
from panel import rows
from report import table


PIN = "44e67b651a09551e5300e24607b6136f3919f7b46e132e6ac98c29444901abf8"
FILES = ("species_tree.rooted.nwk","orthohmm_pairwise_orthologs.tsv",
         "orthohmm_pairwise_orthologs_confidence.tsv","orthohmm_reconciliation_nodes.tsv",
         "orthohmm_hierarchical_orthogroups.tsv","orthohmm_root_hogs.tsv")
COUNTS = ("candidate_families","reconciled_families","bypassed_families","checkpoint_hits",
          "remapped_checkpoint_hits","root_hogs","ortholog_pairs","duplications","speciations",
          "uncertain_events","species_tree_families")


def spec(label):
    pin = HERE/"R659_sources.tsv"
    if digest(pin)!=PIN or digest(src.__file__)!=read(REC/f"results/R659-{label}/verified.json")["script"]:
        raise ValueError("Changed ablation plan")
    row, = [r for r in rows(pin) if r["dataset"]==label]
    return row


def run_native(pp,label,branch,files,dest,r,cores):
    base = frozen(label)
    inputs = base/"input"
    old = base/"out"/WORKING
    out = dest/"out"
    (out/WORKING).mkdir(parents=True)
    constraints = None
    if branch=="original":
        seeds = frozen(label,"seq")/"out"/WORKING/src.CLUSTERS
        expected = r["seed_sha"]
    elif branch=="expanded":
        seeds = old/src.CANDIDATES
        expected = r["candidate_sha"]
        constraints = read(old/src.MERGES)
        if len(constraints)!=int(r["original"])-int(r["expanded"]):
            raise ValueError("Unexpected number of expanded-family constraints")
    else:
        raise ValueError(branch)
    copied = out/WORKING/src.CLUSTERS
    shutil.copyfile(seeds,copied)
    if digest(copied)!=expected:
        raise ValueError("Changed candidate family partition")
    # Redirect the cache reader only. Native code re-verifies membership,
    # alignment/model and sequence hashes. No previous inferences are copied.
    load = pp._load_reusable_raw_trees
    calls = []
    def existing(path):
        if path!=out/PHY or any(path.iterdir()) or calls:
            raise ValueError("Expected fresh Phy output directory")
        calls.append(path)
        return load(base/"out"/PHY)
    with patch.object(pp,"_load_reusable_raw_trees",existing):
        result = pp.run_phylogeny_stage(str(inputs),str(out),files,pp.PhylogenyConfig(**src.CONFIG),
                                        cores,membership_constraints=constraints)
    if len(calls)!=1 or result.species_tree_checkpoint_hit:
        raise ValueError("Wrong cache scope")
    return expected


def validate_output(pp,label,branch,root,record,input_sha,archive):
    phy = root/PHY
    old = frozen(label)/"out"
    manifest = read(phy/"provenance_manifest.json")
    counts = manifest["results"]
    expected = {"candidate_families":branch,"reconciled_families":branch+"_trees",
                "checkpoint_hits":branch+"_reuse","species_tree_families":branch+"_markers"}
    if (manifest["input_cluster_sha256"]!=input_sha or manifest["tools"]!=archive["tools"]
            or any(manifest[k]!=v for k,v in src.CONFIG.items())
            or manifest["input_proteomes"]!=archive["input_proteomes"]
            or any(counts[k]!=int(record[n]) for k,n in expected.items())
            or counts["species_tree_checkpoint_hit"]
            or counts["candidate_families"]!=counts["bypassed_families"]+counts["reconciled_families"]):
        raise ValueError("Phylogeny or input mismatch")
    ref = pp._load_reusable_raw_trees(old/PHY)
    current = pp._load_reusable_raw_trees(phy)
    if (len(current)!=counts["reconciled_families"] or
            len(list((phy/"gene_trees").glob("*.raw.nwk")))!=len(current)):
        raise ValueError("Incomplete tree inventory")
    reused, hashes, new = [], [], set()
    for members,item in current.items():
        i = int(item.family_id.removeprefix("Family"))
        hashes.append((i,item.tree_input_sha256,item.raw_tree_sha256))
        if members in ref:
            source = ref[members]
            if item.raw_tree_sha256!=source.raw_tree_sha256:
                raise ValueError("Tree changed during reuse")
            reused.append((i,source.family_id,source.tree_input_sha256,source.raw_tree_sha256))
        else:
            new.add(item.family_id)
    if src.compact(sorted(reused))!=record[branch+"_reuse_sha"] or len(reused)!=counts["checkpoint_hits"]:
        raise ValueError("Unexpected set of reused raw trees")
    for sub in ("alignments","candidate_fastas"):
        if set(p.stem for p in (phy/sub).glob("*.faa"))!=new:
            raise ValueError("Changed inputs lack fresh artifacts")
    outputs = [Path(PHY)/f for f in FILES]+[Path(WORKING)/src.CLUSTERS]
    if branch=="expanded":
        if (any(digest(root/f)!=digest(old/f) for f in outputs)
                or manifest["membership_reconciliation"]!=archive["membership_reconciliation"]):
            raise ValueError("Expanded positive control differs")
    elif manifest.get("membership_reconciliation") or len(new)!=int(record["new_trees"]):
        raise ValueError("Unexpected satellite filter or alignments")
    return dict(branch=branch,**{k:counts[k] for k in COUNTS},
                aligned=len(new),raw_trees=src.compact(sorted(hashes)),
                guide=digest(phy/FILES[0]),output=digest(root/outputs[-1]),
                events=digest(phy/FILES[3]),pairs=digest(phy/FILES[1])),outputs


def run(name,branch):
    label = name.split("-")[1]
    cores = task_cpus()
    if label not in src.LABELS or not 1<=cores<=16 or shutil.disk_usage(REC).free<220*1024**3:
        raise ValueError("Unexpected input, CPU count or disk budget")
    dest = REC/"results"/name
    dest.mkdir()
    log = {}
    with timed(log,"validation"):
        record = spec(label)
        pp, files, archive, ledger = src.check_files(label)
        from fresh_cli import timing
        cpu_ids = timing.pin_cores(cores)
        if len(cpu_ids)!=cores:
            raise ValueError("Unexpected affinity")
        current = src.family_state(pp,label,files,archive,ledger)
        if any(str(v)!=record[k] for k,v in current.items()):
            raise ValueError("Changed reference")
    with timed(log,"phy"):
        sha = run_native(pp,label,branch,files,dest,record,cores)
    with timed(log,"outputs"):
        row,products = validate_output(pp,label,branch,dest/"out",record,sha,archive)
    row.update(input_sha=sha,wall_s=log["phy"]["wall_s"],cpu_s=log["phy"]["cpu_s"])
    table(dest/"trees.tsv",[row])
    receipt = [Path("out")/p for p in products]+[Path("out")/PHY/"provenance_manifest.json",Path("trees.tsv")]
    write(dest/"verified.json",dict(dataset=label,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
        branch=branch,pin=PIN,cpu_ids=list(cpu_ids),stages=log,files={str(p):digest(dest/p) for p in receipt}))


if __name__=="__main__":
    run(*sys.argv[1:])
