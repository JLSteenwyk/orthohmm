"""R429. Locked transfer on 24 exposure panels with independent pair and ancestry checks."""
import os
from statistics import mean
import sys
from types import SimpleNamespace

import numpy as np
import complement_audit as audit
import event_joint as protocol
from common import HERE,REC,WORKING,PHY,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table
from reference import contains

trial = audit.trial
old = protocol.model.old
TARGET = "band"


def selected(values):
    return min((-float(r["mean_F1"]),r["experiment"]) for r in values if
               r["advance"]=="True" and r["experiment"] not in ("A","D","unfiltered"))[1]


def lock():
    protocol.validate()
    if selected(rows(HERE/"R428_screen.tsv"))!=TARGET:
        raise ValueError("Wrong candidate")
    for r in rows(HERE/"R428_jobs.tsv"):
        path = REC/f"results/R428-{r['dataset']}"
        if source(path,r["sha256"])["code"]!=digest(protocol.__file__):
            raise ValueError("Decision changed")
    return dict(source=digest(__file__),method=digest(protocol.__file__),
                model=digest(protocol.model.__file__),input=digest(HERE/"R428_jobs.tsv"),
                choice=digest(HERE/"R428_screen.tsv"),policy=TARGET)


def from_tree(d,root,z,genes,i,lca,depth,path):
    ids = {d.names[x]:x for x in genes}
    raw = root/"gene_trees"/f"Family{i:07d}.raw.nwk"
    old_pairs = z["pairs"][z["family"][z["pairs"]//d.n]==i]
    if not raw.exists():
        if len(old_pairs)!=len(genes)*(len(genes)-1)//2 or len(set(d.sp[genes]))!=len(genes):
            raise ValueError("Not bypass")
        return None
    tree,check = old.parse(root,i,ids)
    if check["species_tree_sha256"]!=digest(d.out/PHY/"species_tree.rooted.nwk"):
        raise ValueError("Different species guide")
    before,_ = old.solve.reconcile(tree,ids,d.sp,lca,depth,0,1)
    if not np.array_equal(old.flatten(before,genes,d.n)[0],old_pairs):
        raise ValueError("Reconciliation mismatch")
    resolved,_ = old.solve.reconcile(tree,ids,d.sp,lca,depth,.9,1)
    keys,flags = old.flatten(resolved,genes,d.n)
    novel = keys[(flags==7)&~contains(old_pairs,keys)]
    return protocol.model.compute(tree,genes,d.names,d.sp,lca,path,old_pairs,novel)


def roster(data):
    records = read(data/"records.json")
    checks, = (v for v in rows(data.parent/"attempts.tsv") if v["case"]==data.name)
    if int(checks["parents"])!=len(records) or bool(records)!=(data/"calls.npz").is_file():
        raise ValueError("Incomplete eligible records")
    return records


def infer(root,data):
    files,seqs,species,_,_,names,sp,groups,_ = trial.prior.load(root)
    ids = {k:i for i,k in enumerate(names)}
    n = len(names)
    d = SimpleNamespace(sp=sp,ids=ids,n=n,names=names,out=root/"out",root=root)
    cp = d.out/WORKING/"high_sensitivity_checkpoint"
    _,_,*hits = trial.prior.trial.load_accuracy_checkpoint(cp)
    g = trial.prior.projected_groups(root,ids)
    native = trial.prior.native_pairs(d.out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    with np.load(data/"projection.npz") as prior:
        if not np.array_equal(g,prior["original"]) or not np.array_equal(native,prior["native"]):
            raise ValueError("Different frozen control")
    records = roster(data)
    if not records:
        return ids,native,g,g,native[:0],dict(joins=0,added=0,parents=0,used_d=0)
    with np.load(data/"calls.npz") as bundle:
        z = dict(bundle)
    for i,genes in enumerate(records):
        if not np.array_equal(genes,np.flatnonzero(z["family"]==i)):
            raise ValueError("Different membership")
    graph = old.model.prior.extract(d,z["family"],z["pairs"],hits)
    lca = graph["lca"]
    path = protocol.model.model.distances(d,lca)
    depth = [0]*len(lca)
    for node,kids in reversed(old.model.postorder(lca,len(path))):
        for c in kids:
            depth[c] = depth[node]+1
    pieces = [from_tree(d,data,z,genes,i,lca,depth,path) for i,genes in enumerate(records)]
    active = [f for f in pieces if f is not None]
    if not active:
        return ids,native,g,g,native[:0],dict(joins=0,added=0,parents=len(pieces),used_d=0)
    data = protocol.model.assemble(active)
    data["rbh"] = contains(graph["rbh"],data["keys"])
    data["direct"] = contains(graph["keys"],data["keys"])
    inputs,state = protocol.prepare(g,sp,native,data)
    choice, = (v for label,v in protocol.decisions(inputs) if label==TARGET)
    new,extra,count = protocol.merge.selected(g,inputs["keys"],state,choice,4)
    novel = ~inputs["old"]
    meta = dict(joins=count,added=len(extra),parents=len(pieces),
                used_d=int(contains(inputs["keys"][novel],extra).sum()))
    return ids,native,g,new,extra,meta


def gates(attempts,contrasts,scores):
    for r in audit.study.gate(attempts,contrasts,audit.panel.SEEDS,True):
        subset = [v for v in scores if v["taxa"]==r["taxa"] and v["block"]=="all"]
        native = [v for v in subset if v["endpoint"]=="native"]
        low = min(v["d_f1"] for v in subset)
        ok = low>=-.005 and all(mean(v["d_"+k] for v in native)>0 for k in ("recall","f1"))
        yield dict(**r,minimum_case_f1=low,qualified=ok and r["eligible"])


def run(dest):
    binding = lock()
    dest.mkdir()
    attempts,checked,info,clock,inputs = [],[],[],{},{}
    for i in range(6):
        base = REC/f"results/R410-p{i}"
        rec, = (r for r in rows(HERE/"R410_jobs.tsv") if r["dataset"]==f"p{i}")
        meta = source(base,rec["sha256"])
        inputs[str(i)] = rec["sha256"]
        for size in audit.panel.SEEDS:
            records,folder,stamp = trial.inputs(size,i)
            if meta["controls"][str(size)]!=stamp:
                raise ValueError("Changed existing input")
            for record in records:
                name = record["parent"]
                root = folder/name/"phy"
                control = read(root/"status.json")
                if control["status"]!="complete":
                    raise ValueError("Unexpected abstention")
                with timed(clock,name):
                    values = infer(root,base/name)
                    ids,native,g,new,extra,stats = values
                    (dest/name).mkdir()
                    np.savez_compressed(dest/name/"projection.npz",original=g,native=native,final=new,
                                         extra=extra,joins=stats["joins"])
                    tag = audit.tag(record)
                    attempts.append(dict(**tag,status="complete",**stats))
                    checked.extend(dict(**tag,**row) for row in trial.previous.score(values,record,control))
                info.append((record,folder))
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",checked)
    results,verified = [],[]
    for record,folder in info:
        a,v = audit.details(dest,folder,record)
        verified.append(a)
        results.extend(v)
    intervals = list(audit.audit.summarize(results,verified))
    tests = list(gates(verified,intervals,results))
    if len(verified)!=24 or set(audit.panel.SEEDS)!={16,56} or binding!=lock():
        raise ValueError("Changed study")
    for stem,table_data in (("audit",verified),("strata",results),("intervals",intervals),("gates",tests)):
        table(dest/(stem+".tsv"),table_data)
    write(dest/"verified.json",dict(dataset="transfer",clock=clock,job=os.environ["SLURM_JOB_ID"],
          lock=binding,inputs=inputs,files={str(p.relative_to(dest)):digest(p)
            for p in dest.rglob("*") if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
