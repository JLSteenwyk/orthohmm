"""Score locked, audited pair sets with offline QfO. Require independent CLI identity afterward."""
import argparse
import hashlib
from itertools import combinations
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden

from common import HERE,ARCHIVE,REC,SPEED,WORKING,PIN,read,write,task_cpus,digest,timed,verify,frozen
from panel import rows
from reference import Dataset
from screen_combine import cache

sys.path.insert(0,str(HERE.parent/"speed_campaign"))
from replay_qfo import ENVIRONMENT,audit_scores
from benchmark_tools.prepare_ob_candidate_neighborhood import check,record
from benchmark_tools.run_qfo_recovered_assessment import command_for,environment_records,require_darwin_work_path
from benchmark_tools.qfo_filter_pairs import load_mapping,filter_pairs
from benchmark_tools.qfo_summarize_scores import summarize
from qfo_benchmark.og_to_pairwise import _strip_to_uniprot


def closure(groups,sp,n_pairs):
    # Use cross-species co-membership only for sequence-only predictions.
    order=np.argsort(groups,kind="stable")
    offsets=np.flatnonzero(np.r_[True,np.diff(groups[order])!=0,True])
    n=len(sp)
    pairs=np.empty(n_pairs,dtype=np.int64)
    number=0
    for a,b in zip(offsets,offsets[1:]):
        if b-a<2:
            continue
        for i,j in combinations(order[a:b],2):
            if sp[i]!=sp[j]:
                if number>=n_pairs:
                    raise ValueError("Extra pair")
                pairs[number]=i*n+j
                number+=1
    if number!=n_pairs:
        raise ValueError("Missing pair")
    pairs.sort()
    return pairs


def submit(path,names,sp,groups,keys):
    n=len(names)
    if (not len(keys) or len(groups)!=n or len(sp)!=n or
            keys[0]<0 or keys[-1]>=n*n or np.any(keys[1:]<=keys[:-1])):
        raise ValueError("Invalid pair key range or order")
    accessions=list(map(_strip_to_uniprot,names))
    if len(set(accessions))!=n or not all(accessions):
        raise ValueError("Accession ambiguity")
    with path.open("x") as out:
        for start in range(0,len(keys),131072):
            i,j=np.divmod(keys[start:start+131072],n)
            if np.any((i>=j)|(sp[i]==sp[j])|(groups[i]!=groups[j])):
                raise ValueError("Noncanonical, within-species or inconsistent relationship")
            for x,y in zip(i.tolist(),j.tolist()):
                a,b=accessions[x],accessions[y]
                out.write(f"{a}\t{b}\n" if a<b else f"{b}\t{a}\n")
    return hashlib.sha256(keys).hexdigest()


def projected(mode,arm,sha):
    d=Dataset("qfo")
    if arm=="control":
        if mode!="seq":
            raise ValueError("Reuse existing native control")
        control=read(REC/"results/R002-qfo/verified.json")["arms"][mode]
        if digest(frozen("qfo",mode)/"out/orthohmm_orthogroups.txt")!=control["sha"]:
            raise ValueError("Control changed")
        g=d.groups(mode)
        keys=closure(g,d.sp,control["groups"]["cross_pairs"])
        expected=control["endpoints"]
        source=digest(REC/"results/R002-qfo/verified.json")
    else:
        receipt=REC/"frozen01.json"
        if (digest(receipt)!=sha or read(receipt)["status"]!="frozen"
                or read(receipt)["app"]!=PIN["production_candidate"]["sha"]):
            raise ValueError("Require locked candidate")
        target=cache(d,"R135",mode)
        g=target["groups"]
        expected={r["endpoint"]:r for r in rows(HERE/"R135_scores.tsv") if r["mode"]==mode and r["dataset"]=="qfo"}
        number=int(expected["VGNC"]["native"])
        if mode=="seq":
            keys=closure(g,d.sp,number)
        else:
            keys=target["keys"]
            root=REC/"results/R136-qfo"
            file=root/"audit.json"
            if (read(root/"verified.json")["files"][file.name]!=digest(file) or
                    hashlib.sha256(keys).hexdigest()!=read(file)["pair_sha"] or len(keys)!=number):
                raise ValueError("Not the audited native prediction")
        source=digest(REC/"results/R135-qfo/verified.json")
    if set(expected)!={"VGNC","SwissTrees","TreeFam-A"}:
        raise ValueError("Missing projected scores")
    return d,g,keys,expected,source


def agreement(endpoints,expected):
    if {k+" F" for k in expected}!=set(endpoints):
        raise ValueError("Endpoint set")
    for name,r in expected.items():
        for stat in ("precision","recall","f1"):
            if abs(float(r[stat])-endpoints[name+" F"][stat])>1e-14:
                raise ValueError((name,stat,r[stat],endpoints[name+" F"][stat]))


def evaluate(folder,mode,arm,sha,clock):
    if not 8<=task_cpus()<=32:
        raise ValueError("Use at least the pinned Nextflow allocation")
    verify()
    token=folder.name
    if not token.isalnum() or len(token)>12:
        raise ValueError("Bad scoring identifier")
    work=ARCHIVE/"qfo_benchmark/w"/("rc"+token)
    require_darwin_work_path(work)
    if work.exists():
        raise FileExistsError(work)
    env_path=ARCHIVE/"benchmark_tools/results/qfo_assessment_environment_20260917.json"
    if digest(env_path)!=ENVIRONMENT:
        raise ValueError("Unexpected scoring environment")
    env=read(env_path)
    identities=[record(env_path),*environment_records(env)]
    with timed(clock,"verify_dependencies"):
        for item in identities:
            check(item)
        mapping,=(f for f in env["reference_files"] if Path(f["path"]).name=="mapping.json.gz")
        if env["environment_overrides"].get("NXF_OFFLINE")!="true":
            raise ValueError("Offline mode required")
    with timed(clock,"conversion"):
        d,g,keys,expected,source=projected(mode,arm,sha)
        pairs,filtered=folder/"pairs.tsv",folder/"pairs.qfo.tsv"
        pair_sha=submit(pairs,d.names,d.sp,g,keys)
        total,retained=filter_pairs(pairs,filtered,load_mapping(Path(mapping["path"])))
        if len(keys)!=total or retained!=total or digest(pairs)!=digest(filtered):
            raise ValueError("Unexpected mapping loss")
        print("submitted",mode,arm,retained,pair_sha,flush=True)
    result=folder/"qfo_scoring"
    participant="ohmm2_recall_"+token
    stage=dict(filtered_pairs=record(filtered),participant=participant)
    argv=command_for(ARCHIVE,stage,env,work,result)
    write(folder/"inputs.json",dict(mode=mode,arm=arm,freeze=sha,source=source,modeled_by="native" if mode=="phy" else "closure",
          environment=ENVIRONMENT,identities=len(identities),argv=argv,stage=stage,total=total,
          pair_sha=pair_sha,retained=retained,checkpoint=digest(d.checkpoint/"gene_names.txt")))
    execution=dict(os.environ,**env["environment_overrides"],
                   NXF_SINGULARITY_CACHEDIR=str(ARCHIVE/"qfo_benchmark/scoring/container_cache"))
    with timed(clock,"nextflow"), (folder/"scoring.log").open("x") as log:
        subprocess.run(argv,cwd=folder,env=execution,stdout=log,stderr=subprocess.STDOUT,check=True)
    with timed(clock,"verify_native"):
        for item in identities:
            check(item)
        check(stage["filtered_pairs"])
        reported=summarize(result)["scores"]
        endpoints,evidence=audit_scores(ARCHIVE,result,participant,total,reported)
        write(folder/"native.json",dict(endpoints=endpoints,evidence=evidence))
        agreement(endpoints,expected)
        print("verified",reported)
    write(folder/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],mode=mode,arm=arm,
          clock=clock,code=digest(__file__),files={p.name:digest(p) for p in folder.iterdir() if p.is_file()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("mode",choices=["seq","phy"])
    p.add_argument("arm",choices=["control","candidate"])
    p.add_argument("label")
    p.add_argument("--freeze",required=True)
    a=p.parse_args()
    folder=REC/"official"/a.label
    folder.mkdir(parents=True)
    evaluate(folder,a.mode,a.arm,a.freeze,{})
