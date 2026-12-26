"""R266. Mask duplicated taxa before tree inference; guard every species cut."""
import argparse
import os
from pathlib import Path
from statistics import median

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow

from copy_challenge import verified,SHARDS,TAXA,ROOT
from common import REC,HERE,WORKING,digest,read,write,timed,read_groups,labels
from marker_support import load_accuracy_checkpoint,SequenceStore
from panel import rows
from report import table
from stress_cli import validate
from timed_results import fingerprint


def mincut(n,markers):
    """Each hyperedge can pay at most one unit across a taxon bipartition."""
    if n<2:
        raise ValueError("Need distinct taxa")
    if not markers:
        return 0
    capacity = len(markers)+1
    links = []
    for i,part in enumerate(markers):
        if len(set(part))!=len(part) or len(part)<2 or min(part)<0 or max(part)>=n:
            raise ValueError("Invalid marker")
        a = n+2*i
        links.append((a,a+1,1))
        for t in part:
            links.extend([(t,a,capacity),(a+1,t,capacity)])
    x,y,w = zip(*links)
    size = n+2*len(markers)
    graph = csr_matrix((w,(x,y)),shape=(size,size),dtype=np.int32)
    return int(min(maximum_flow(graph,0,i).flow_value for i in range(1,n)))


def roster(clusters,sp,lengths,masked):
    pool = []
    for i,part in enumerate(clusters):
        counts = np.bincount(sp[part])
        take = [int(g) for g in part if counts[sp[g]]==1]
        if len(take)>=2 and (masked or len(take)==len(part)):
            pool.append((-len(take),-float(median(lengths[take])),i,take))
    selected = sorted(pool)[:200]
    n = int(sp.max()+1)
    markers = [genes for _,_,_,genes in selected]
    spans = [sp[part] for part in markers]
    cut = mincut(n,spans)
    per_taxon = np.bincount([int(t) for m in spans for t in m],minlength=n)
    if cut>per_taxon.min() or len(set(g for m in markers for g in m))!=sum(map(len,markers)):
        raise ValueError("Invalid marker count")
    stats = dict(eligible=len(pool),markers=len(markers),minimum_cut=cut,min_taxon=int(per_taxon.min()),
                 core=sum(2*len(m)>=n for m in spans),max_span=max(map(len,spans),default=0),
                 masked=sum(len(clusters[i])!=len(genes) for _,_,i,genes in selected),
                 admissible=cut>=3)
    return markers,stats


def analyze(root):
    validate()
    cp = root/"out"/WORKING
    names,sp,*_ = load_accuracy_checkpoint(cp/"high_sensitivity_checkpoint")
    sp = np.asarray(sp,np.int32)
    files = sorted(f.name for f in (root/"input").iterdir())
    ids = {name:i for i,name in enumerate(names)}
    if (len(files)!=TAXA or not np.array_equal(np.unique(sp),np.arange(TAXA))
            or len(ids)!=len(names)):
        raise ValueError("Unexpected gene universe")
    store = SequenceStore.from_fasta_directory(root/"input",files)
    lengths = np.zeros(len(names),np.int32)
    for _,gene,v in store.get_gene_lengths():
        lengths[ids[gene]] = v
    if np.any(lengths<=0):
        raise ValueError("Missing lengths")
    source = cp/"phylogeny_candidate_superfamilies.txt"
    clusters = list(read_groups(source,ids))
    labels(clusters,len(names))
    status = read(root/"status.json")
    if status["case"]!=root.name or status["status"]=="complete":
        raise ValueError("Require failed control")
    details = []
    for masked in (False,True):
        groups,stats = roster(clusters,sp,lengths,masked)
        details.append(dict(case=root.name,status=status["status"],policy="mask" if masked else "strict",**stats))
    record = dict(case=root.name,source=digest(source),status=digest(root/"status.json"),
                  search=fingerprint(root),details=details,markers=[[names[i] for i in m] for m in groups])
    return details,record


def run(dest,index,sha,pilot):
    data = verified(sha)
    dest.mkdir()
    base = REC/f"results/R253-p{index}"
    clock = {}
    results = []
    if pilot:
        cases = ["turnover_73262101","turnover_73262103"]
        info = "pilot"
    else:
        receipt = base/"verified.json"
        info = digest(receipt)
        if digest(base/"attempts.tsv")!=read(receipt)["files"]["attempts.tsv"]:
            raise ValueError("Parent changed")
        cases = [r["case"] for r in rows(base/"attempts.tsv") if r["status"]!="complete"]
    for case in cases:
        row, = [r for r in data[index::SHARDS] if r["parent"]==case]
        root = base/case
        with timed(clock,case):
            details,record = analyze(root)
            results.extend(details)
            write(dest/(case+".json"),record)
            print(details,flush=True)
        # Verify the identity of the inputs, not their labels, after marker selection.
        inputs = read(row["truth"])
        if (digest(row["truth"])!=row["truth_sha256"] or
                {Path(r["path"]).name:r["sha256"] for r in inputs.get("prepared_inputs",inputs.get("inputs"))}
                  != {f.name:digest(f) for f in (root/"input").iterdir()}):
            raise ValueError("Changed proteomes")
    if results:
        table(dest/"options.tsv",results)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="pilot" if pilot else f"p{index}",
                clock=clock,code=digest(__file__),source=info,sha=sha,cases=cases,
                files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("sha")
    p.add_argument("--pilot",action="store_true")
    p.add_argument("--index",type=int,choices=range(SHARDS))
    args = p.parse_args()
    if args.pilot:
        run(REC/"results/R266p-pilot",0,args.sha,True)
    elif args.index is not None:
        run(REC/f"results/R266-p{args.index}",args.index,args.sha,False)
    else:
        p.error("Need --index or --pilot")
