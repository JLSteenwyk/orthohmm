"""J049: reproduce a failed structural invariant, without reading reference labels."""
import argparse
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

import joint_runs as jr
from common import WORKING,PHY,digest,read,write,timed,task_cpus
from joint_evidence import base,code,finish
from joint_scores import tab


BEFORE = "508da156359b215bc2b35bc63097ddb2dacd809b"
AFTER = "a934803a8e837b73f4af6eac0c84108dda522d5b"
PAIR = "orthohmm_pairwise_orthologs.tsv"
CONF = "orthohmm_pairwise_orthologs_confidence.tsv"


def build(repo,rev,dest):
    if rev not in (BEFORE,AFTER):
        raise ValueError("Unexpected application version")
    data = subprocess.check_output(["git","archive",rev,"orthohmm","setup.py","README.md",
                                    "MANIFEST.in","LICENSE.md"],cwd=repo)
    src = dest/"source"
    src.mkdir()
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        archive.extractall(src,filter="data")
    LIB = dest/"lib"
    with (dest/"build.log").open("x") as log:
        subprocess.run([sys.executable,"setup.py","build_py","--build-lib",str(LIB)],
                       cwd=src,check=True,stdout=log,stderr=subprocess.STDOUT,
                       env=dict(os.environ,ORTHOHMM_CPU_TARGET="native"))
    kernels = LIB/"orthohmm/search/csrc"
    for name in ("hmm_viterbi","kmer_prefilter","pair_align"):
        if not (kernels/(name+".so")).stat().st_size:
            raise ValueError("Missing native build")
    return LIB


def products(arm):
    out = arm/"out"
    phy = out/PHY
    targets = [out/"orthohmm_orthogroups.txt",
               *(out/WORKING/k for k in ("orthohmm_edges.txt","orthohmm_edges_clustered.txt",
                "phylogeny_candidate_superfamilies.txt","phylogeny_candidate_merges.json")),
               *(out/WORKING/"high_sensitivity_checkpoint"/f"hit_{k}.npy" for k in ("queries","scores","targets")),
               *(phy/k for k in ("orthohmm_root_hogs.tsv","species_tree.rooted.nwk",
                                 "orthohmm_recovery.tsv","orthohmm_reconciliation_nodes.tsv",
                                 "orthohmm_hierarchical_orthogroups.tsv",PAIR,CONF))]
    if read(out/WORKING/"phylogeny_candidate_merges.json")!=[]:
        raise ValueError("Not the empty trace")
    return {str(x.relative_to(out)):digest(x) for x in targets}


def read_pairs(arm):
    phy = arm/"out"/PHY
    partition = {}
    for row in tab(phy/"orthohmm_root_hogs.tsv"):
        for g in row["genes"].split(","):
            if g in partition:
                raise ValueError("Duplicate membership")
            partition[g] = row["root_hog"]
    def pair(r):
        return r["gene_a"],r["gene_b"],r["species_a"],r["species_b"]
    conf = {pair(r):r["confidence"] for r in tab(phy/CONF)}
    calls = [pair(r) for r in tab(phy/PAIR)]
    if set(calls)!=conf.keys() or len(calls)!=len(conf) or sum(1 for _ in tab(phy/CONF))!=len(calls):
        raise ValueError("Invalid pair or confidence metadata")
    return conf,{x for x in conf if partition[x[0]]!=partition[x[1]]}


def compare(before,after):
    a,b = products(before),products(after)
    if {k for k in a if a[k]!=b[k]}!={str(Path(PHY)/p) for p in (PAIR,CONF)}:
        raise ValueError("Unexpected scientific differences")
    old,removed = read_pairs(before)
    new,outliers = read_pairs(after)
    audit = read(after/"out"/PHY/"provenance_manifest.json")["membership_reconciliation"]
    if (outliers or not removed or new!={k:v for k,v in old.items() if k not in removed}
            or audit["constraints"] or audit["ortholog_pairs_removed"]!=len(removed)):
        raise ValueError("Incorrect root restriction")
    return dict(before=len(old),after=len(new),removed=len(removed),
                confidence=sorted({old[k] for k in removed}))


def replay(orig,dest,app):
    identity = jr.cli.identity(app)
    manifest = read(orig/"command.json")
    cmd = jr.cli.command_for("new-phy",dest,sys.executable,"mafft")
    cmd[cmd.index("-c")+1] = "4"
    cmd.append("--family_recovery")
    if cmd!=[part.replace(str(orig),str(dest)) for part in manifest["cmd"]]:
        raise ValueError("Not the same command")
    (dest/"out").mkdir()
    (dest/"input").mkdir()
    for f in (orig/"input").iterdir():
        shutil.copyfile(f,dest/"input"/f.name)
    records = {str(f.relative_to(dest)):digest(f) for f in (dest/"input").iterdir()}
    if records!=manifest["inputs"]:
        raise ValueError("Different proteins")
    env = dict(os.environ,PYTHONPATH=os.pathsep.join([str(app),str(jr.BUILD)]),
               OMP_NUM_THREADS="4",NUMBA_NUM_THREADS="4",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    write(dest/"command.json",dict(cmd=cmd,build=str(app),inputs=records,identity=identity))
    with (dest/"native.log").open("x") as log:
        subprocess.run(cmd,cwd=dest,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    if jr.cli.identity(app)!=identity:
        raise ValueError("Application changed")
    return dict(products=products(dest),command=digest(dest/"command.json"),log=digest(dest/"native.log"))


def main(repo):
    src = base()/"J040-W0"
    orig = src/"stress-phy-R138"
    pinned = jr.identities()["R138"]
    if task_cpus()!=4 or read(orig/"command.json")["build"]!=str(pinned):
        raise ValueError("Unmatched repeat")
    cpus = jr.cli.sim.pin_cores(4)
    dest = base()/"J049"
    dest.mkdir()
    (dest/"tmp").mkdir()
    os.environ["TMPDIR"] = str(dest/"tmp")
    record = {"original":products(orig),"source":digest(orig/"command.json"),"cpus":cpus}
    clock = {}
    for key in ("R138",BEFORE,AFTER):
        with timed(clock,key):
            arm = dest/key
            arm.mkdir()
            app = pinned if key=="R138" else build(repo,key,arm)
            record[key] = replay(orig,arm,app)
            write(dest/(key+".json"),record[key])
            if key=="R138" and record[key]["products"]!=record["original"]:
                raise ValueError("Not an exact technical repeat")
    record["effect"] = compare(dest/BEFORE,dest/AFTER)
    record["frozen_calls_outside"] = len(read_pairs(orig)[1])
    if (products(orig)!=record["original"] or digest(orig/"command.json")!=record["source"]
            or jr.identities()["R138"]!=pinned):
        raise ValueError("Changed original")
    write(dest/"result.json",record)
    finish(dest,clock,dict(command=record["source"]),{**jr.scripts(),**code(__file__)},
           effect=record["effect"])


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("application",type=Path)
    main(parser.parse_args().application)
