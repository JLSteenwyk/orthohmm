"""R415: retain FastTree LG and all reconciliation settings; change alignment mask only."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
import shutil
import subprocess
import sys

import numpy as np
import gap_trial as trial
import likelihood_reconcile as prior
from common import HERE,REC,PHY,WORKING,digest,frozen,read,task_cpus,timed,write
from panel import rows
from report import table

SOURCE = REC/"results/R414-qfo"


def lock():
    rec, = rows(HERE/"R414_jobs.tsv")
    proof = trial.previous.source(SOURCE,rec["sha256"])
    if not proof["proceed"] or proof["lock"]!=trial.lock():
        raise ValueError("Insufficient scope or different trimming")
    return dict(mask=rec["sha256"],control=digest(prior.__file__),code=digest(__file__),
                engine=proof["lock"]["fasttree"])


def grow(task):
    record,ordered,genes,species,guide,n,job,engine = task
    tag,name = record["source"],record["family"]
    use = record["guard"]=="use"
    if not use and record["guard"]!="bypass":
        raise ValueError("Unexpected guard in frozen mask")
    meta = dict(source=tag,index=int(record["index"]),family=name,size=len(genes),active=use)
    payload = None
    if use:
        work = job/(tag+"_"+name)
        work.mkdir()
        base = trial.previous.parent(tag)/"gene_trees"/(name+".raw.nwk")
        mask = SOURCE/(tag+"_"+name+".faa")
        if (digest(mask)!=record["masked"] or digest(base)!=record["fasttree"] or
                digest(shutil.which("FastTree"))!=engine):
            raise ValueError("Changed tree inputs")
        status = ["/usr/bin/time","-o","usage.tsv","-f","%e\t%U\t%S\t%M"]
        with (work/"tree.nwk").open("x") as tree, (work/"engine.log").open("x") as log:
            subprocess.run(status+[shutil.which("FastTree"),"-lg",str(mask)],cwd=work,
                           check=True,stderr=log,stdout=tree)
        wall,user,system,rss = map(float,(work/"usage.tsv").read_text().split())
        meta.update(wall_s=wall,cpu_s=user+system,peak_kib=int(rss),mask=record["masked"],
                    engine_log=digest(work/"engine.log"),raw=digest(work/"tree.nwk"))
        payload = (base.read_text(),(work/"tree.nwk").read_text())
    old,new,rf = prior.reconcile((name,ordered,genes,species,guide,payload,n))
    return old,new,dict(**meta,shared=len(np.intersect1d(old[1]//2,new[1]//2,assume_unique=True)),
                     unrooted_rf=rf,root_change=not np.array_equal(old[0],new[0]))


def verify_record(ordered,control,predicted,old,labels,n):
    if (not np.array_equal(old[0],labels[ordered]) or not np.array_equal(old[1],control)
            or len(predicted[0])!=len(ordered)):
        raise ValueError("Control replay differs")
    for roots,encoded in (old,predicted):
        k = encoded//2
        a,b = np.divmod(k,n)
        if (np.any(np.diff(k)<=0) or np.any(a>=b) or not np.isin(roots,ordered).all()
                or not np.isin(np.r_[a,b],ordered).all()):
            raise ValueError("Invalid keys")
        if np.any(roots[np.searchsorted(ordered,a)]!=roots[np.searchsorted(ordered,b)]):
            raise ValueError("Cross-root call")


def run(dest):
    start = lock()
    dest.mkdir()
    clock = {}
    with timed(clock,"prepare"):
        root = frozen("qfo")
        files = sorted(x.name for x in (root/"input").iterdir())
        seqs,sp = prior.p._load_sequence_data(str(root/"input"),files)
        del seqs
        names = (root/"out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
        guide = prior.parse_species_tree(root/"out"/PHY/"species_tree.rooted.nwk",files)
        text = guide.tree.as_string(schema="newick",suppress_rooting=False,preserve_spaces=True)
        n = len(names)
        cases,control,labels = {},{},{}
        for tag in trial.previous.PARENTS:
            folder = trial.previous.parent(tag)
            cases[tag] = read(folder/"records.json")
            with np.load(folder/"calls.npz") as z:
                labels[tag] = z["roots"]
                parent = z["family"][z["pairs"]//n]
                encoded = 2*z["pairs"]+z["high"].astype(np.int64)
                control[tag] = [encoded[parent==i] for i in range(len(cases[tag]))]
                if np.any(parent<0) or sum(map(len,control[tag]))!=len(encoded):
                    raise ValueError("Unmatched control")
        tasks = []
        plan = sorted(rows(SOURCE/"mask.tsv"),key=lambda q:-int(q["cells"]))
        if len(plan)!=sum(map(len,cases.values())):
            raise ValueError("Different roster")
        for r in plan:
            genes = cases[r["source"]][int(r["index"])]
            tokens = tuple(names[j] for j in genes)
            tasks.append((r,genes,tokens,{g:sp[g] for g in tokens},text,n,dest,start["engine"]))
    with timed(clock,"reconcile"):
        family = np.full(n,-1,np.int32)
        orig,new = np.arange(n,dtype=np.int32),np.arange(n,dtype=np.int32)
        before,after,results = [],[],[]
        with ProcessPoolExecutor(task_cpus(),mp_context=multiprocessing.get_context("spawn")) as pool:
            for task,(old,predicted,meta) in zip(tasks,pool.map(grow,tasks),strict=True):
                tag,i = meta["source"],meta["index"]
                ordered = task[1]
                if np.any(family[ordered]>=0) or ordered!=sorted(ordered):
                    raise ValueError("Overlapping or unordered input")
                verify_record(ordered,control[tag][i],predicted,old,labels[tag],n)
                family[ordered] = len(results)
                orig[ordered],new[ordered] = old[0],predicted[0]
                before.append(old[1])
                after.append(predicted[1])
                results.append(dict(**meta,control=len(old[1]),masked=len(predicted[1]),matched=True))
                if len(results)%25==0:
                    print("replayed",len(results),flush=True)
    with timed(clock,"confirm"):
        data = {}
        for key,array in (("control",before),("alternative",after)):
            packed = np.sort(np.concatenate(array))
            data[key],data[key+"_high"] = packed//2,packed%2==1
            if np.any(np.diff(data[key])<=0):
                raise ValueError("Repeated prediction")
        np.savez_compressed(dest/"forest.npz",family=family,original=orig,alternative_roots=new,**data)
        table(dest/"families.tsv",results)
        if start!=lock():
            raise ValueError("Inputs changed")
    write(dest/"verified.json",dict(dataset="qfo",lock=start,job=os.environ["SLURM_JOB_ID"],clock=clock,
        files={f:digest(dest/f) for f in ("families.tsv","forest.npz")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
