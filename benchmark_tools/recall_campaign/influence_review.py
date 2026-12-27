"""R581: independent raw partition readback and paired seed uncertainty on exposed challenge."""
from collections import defaultdict
import os
import sys

import numpy as np

import influence_transfer as study
from common import REC,WORKING,digest,equivalent,labels,read,read_groups,timed,write
from panel import rows
from report import table


def metrics(g,sp,x,y):
    """Avoid the original set enumeration: count all cross-species products."""
    if np.any(g<0) or g.shape!=sp.shape or np.any(sp[x]==sp[y]):
        raise ValueError("Invalid truth or product")
    def pairs(v):
        n = np.unique(v,return_counts=True)[1]
        return int(n @ (n-1))//2
    total = pairs(g)-pairs(g.astype(np.int64)*(int(sp.max())+1)+sp)
    tp = int(np.sum(g[x]==g[y]))
    p = tp/total if total else 0.
    r = tp/len(x)
    return dict(tp=tp,fp=total-tp,fn=len(x)-tp,precision=p,recall=r,
                f1=2*p*r/(p+r) if p+r else 0.)


def verify_case(root,control,info,placement,expected,n):
    path = root/"out"/WORKING/"high_sensitivity_checkpoint"
    ids = {v:i for i,v in enumerate((path/"gene_names.txt").read_text().splitlines())}
    sp = np.load(path/"gene_to_species.npy")
    if (digest(root/"audit.json")!=control["audit"] or digest(info["truth"])!=info["truth_sha256"]
            or len(ids)!=len(sp) or len(np.unique(sp))!=n):
        raise ValueError("Wrong biological universe")
    truth = read(info["truth"])
    x,y = np.array([(ids[a],ids[b]) for a,b in truth["ortholog_pairs"]],np.int64).T
    if len(x)!=truth["ortholog_pair_count"] or len(np.unique(np.minimum(x,y)*len(ids)+np.maximum(x,y)))!=len(x):
        raise ValueError("Invalid reference positives")
    with np.load(placement) as f:
        partitions = dict(f)
    original = labels(read_groups(root/"out"/"orthohmm_orthogroups.txt",ids,named=True),len(ids))
    if not equivalent(original,partitions["control"]):
        raise ValueError("Changed prior groups")
    before = metrics(original,sp,x,y)
    if any(abs(v-float(control[k]))>1e-13 for k,v in before.items()):
        raise ValueError("Changed original metrics")
    for name in study.CODES:
        new = partitions[name]
        pair = np.unique(original.astype(np.int64)*len(ids)+new)
        if len(pair)!=len(np.unique(original)):
            raise ValueError("Split control groups")
        item = expected.pop((n,int(control["seed"]),control["condition"],name))
        if digest(placement)!=item["projection"]:
            raise ValueError("Changed projection")
        after = metrics(new,sp,x,y)
        delta = {"d_"+k:after[k]-v for k,v in before.items()}
        if (any(abs(v-float(item[k]))>1e-13 for k,v in {**after,**delta}.items())
                or delta["d_tp"]!=int(item["added_tp"]) or delta["d_fp"]!=int(item["added_fp"])):
            raise ValueError("Independent inference readback mismatch")
        yield dict(taxa=n,seed=int(control["seed"]),condition=control["condition"],policy=name,
                   **delta,novel=int(item["novel"]),tested=int(item["tested"]),
                   cost=float(item["search_cpu"]),projection_cpu=float(item["project_cpu"]))


def summarize(records):
    slices = defaultdict(list)
    for row in records:
        slices[row["policy"],row["taxa"],row["condition"]].append(row)
    if len(slices)!=8:
        raise ValueError("Missing panels")
    seen = {}
    for (policy,n,condition),entries in sorted(slices.items()):
        items = sorted(entries,key=lambda v:v["seed"])
        ids = tuple(r["seed"] for r in items)
        if len(set(ids))!=10 or len(ids)!=10 or seen.setdefault(n,ids)!=ids:
            raise ValueError("Unpaired histories")
        vector = lambda k:np.array([r[k] for r in items])
        samples = np.random.default_rng(61125).integers(10,size=(20000,10))
        out = {}
        for k in ("d_precision","d_recall","d_f1"):
            a = vector(k)
            out[k] = a.mean()
            out[k+"_lo"],out[k+"_hi"] = np.quantile(a[samples].mean(axis=1),[.025,.975])
        tp,fp = vector("d_tp").sum(),vector("d_fp").sum()
        passed = min(out[k] for k in ("d_precision","d_recall","d_f1"))>=0 and vector("d_f1").min()>=-.005
        yield dict(policy=policy,taxa=n,condition=condition,histories=len(items),tp=tp,fp=fp,
             active=int(np.sum(vector("d_tp")+vector("d_fp")>0)),declines=int(np.sum(vector("d_precision")<0)),
             min_dp=vector("d_precision").min(),min_df=vector("d_f1").min(),passed=passed,
             tested=vector("tested").sum(),novel=vector("novel").sum(),cpu_s=vector("cost").sum(),
             project_cpu=vector("projection_cpu").sum(),**out)


def verdict(verified,results):
    for policy in study.CODES:
        arms = [v for v in results if v["policy"]==policy]
        if len(arms)!=4:
            raise ValueError("Missing stratum")
        active = [len({r["seed"] for r in verified if r["policy"]==policy and r["taxa"]==n
                  and r["d_tp"]+r["d_fp"]>0}) for n in (24,40)]
        yield dict(policy=policy,rule=study.CODES[policy],active24=active[0],active40=active[1],
                passed=sum(int(r["passed"]) for r in arms),
                advance=all(r["passed"] for r in arms) and min(active)>=2)


def run(dest):
    dest.mkdir()
    lock = study.protocol()
    verified,stamps,clock = [],{},{}
    for i in range(4):
        with timed(clock,f"part{i}"):
            src = REC/f"results/R580-p{i}"
            r = read(src/"verified.json")
            if (r["dataset"]!=f"p{i}" or r["code"]!=digest(study.__file__) or r["lock"]!=lock
                    or digest(src/"cases.tsv")!=r["files"]["cases.tsv"]):
                raise ValueError("Incorrect evidence")
            stamps[str(i)] = digest(src/"verified.json")
            expected = {(int(t["taxa"]),int(t["seed"]),t["condition"],t["policy"]):t for t in rows(src/"cases.tsv")}
            if len(expected)!=20:
                raise ValueError("Unbalanced projection")
            for size in (24,40):
                folder,stamp,items = study.histories.parent(i,size)
                if stamp!=r["parents"][str(size)]:
                    raise ValueError("Changed control")
                for control in rows(folder/"attempts.tsv"):
                    name = control["case"]
                    verified.extend(verify_case(folder/name,control,items.pop(name),
                                               src/name/"groups.npz",expected,size))
            if expected:
                raise ValueError("Missing verification")
    results = list(summarize(verified))
    table(dest/"verified.tsv",verified)
    table(dest/"intervals.tsv",results)
    table(dest/"decision.tsv",list(verdict(verified,results)))
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
        sources=stamps,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
