"""R511: independent provider and prediction readers, paired block bootstrap."""
from itertools import combinations,product
import os
import sys
import numpy as np

import synteny_score as trial
from common import HERE,PHY,REC,digest,read,timed,write
from panel import rows
from report import table
from synteny_source import BASE,DATA
from benchmark_tools.audit_orthofinder_pair_tables import read_table


def prior(directory,sha):
    obj=read(directory/"verified.json")
    if digest(directory/"verified.json")!=sha or any(digest(directory/k)!=v for k,v in obj["files"].items()):
        raise ValueError("Invalid receipt")
    return obj


def rebuild(ds,probe):
    genes=list(rows(REC/f"results/R506-{ds}/mapping.tsv"))
    idx={r["gene"]:i for i,r in enumerate(genes)}
    source={r["provider"]:i for i,r in enumerate(genes)}
    original={int(r["SITE"]):r for r in rows(BASE/(DATA[ds]+"_bestorthos.txt"))}
    if not len(idx)==len(source)==len(genes) or sorted(original)!=list(range(len(original))):
        raise ValueError("Provider key mismatch")
    owners={g:f'S{int(genes[i]["species"]):02d}' for g,i in idx.items()}
    seen=set()
    cells=[]
    for site,r in original.items():
        conf=float(r["BESTPROB"])
        taxa={}
        for col,name in list(r.items())[2:]:
            if name=="NONE":
                continue
            i=source[name]
            item=genes[i]
            which=(list(r).index(col)-2)//2
            allele=int(col[-1])-1
            if (i in seen or int(item["species"])!=which or int(item["track"])!=allele or
                float(item["confidence"])!=conf or int(item["site"])!=site):
                raise ValueError("Failed provider readback")
            seen.add(i)
            taxa.setdefault(which,[]).append((i,allele))
        for a,b in combinations(taxa.values(),2):
            for (x,l),(y,m) in product(a,b):
                clean=genes[x]["repair"]==genes[y]["repair"]=="0"
                cells.append((min(x,y)*len(idx)+max(x,y),site,l==m,conf>=.95,clean,len(a)+len(b)-2))
    if seen!=set(range(len(idx))):
        raise ValueError("Missing input")
    order=np.argsort(probe["keys"])
    keys=("keys","site","positive","high","clean","duplicates")
    if not np.array_equal(np.column_stack([probe[k][order] for k in keys]),np.asarray(sorted(cells))):
        raise ValueError("Different labelled pairs or strata")
    return idx,owners,len(original)


def from_groups(path,ids,owners):
    k=[]
    groups={}
    n=len(ids)
    with path.open() as f:
        for j,line in enumerate(f):
            token,*names=line.split()
            if not token.endswith(":") or not names:
                raise ValueError("Incomplete groups")
            for a in names:
                if a in groups:
                    raise ValueError("Repeated gene")
                groups[a]=j
            k.extend(ids[a]*n+ids[b] for a,b in combinations(sorted(names,key=ids.get),2)
                     if owners[a]!=owners[b])
    if groups.keys()!=ids.keys():
        raise ValueError("Partial inventory")
    return np.sort(k),np.asarray([groups[x] for x in ids])


def native(root,arm,ids,owners):
    n=len(ids)
    def key(a,b):
        x,y=ids[a],ids[b]
        return min(x,y)*n+max(x,y)
    pairs=set()
    repeated=0
    if arm=="of":
        folder,=(root/"out").glob("Results_*/Orthologues")
        for a,b in combinations(sorted(set(owners.values()),reverse=True),2):
            path=folder/f"Orthologues_{a}"/f"{a}__v__{b}.tsv"
            relations,meta=read_table(path,a,b,owners)
            pairs.update(key(x,y) for x,y in relations)
            repeated+=meta["duplicate_relations"]
    else:
        for r in rows(root/"out"/PHY/"orthohmm_pairwise_orthologs.tsv"):
            a,b=r["gene_a"],r["gene_b"]
            p=key(a,b)
            if p in pairs or owners[a]==owners[b]:
                raise ValueError("Invalid relation")
            pairs.add(p)
    return np.asarray(sorted(pairs),dtype=np.int64),repeated


def check_output(r,ids,owners,arr):
    root=REC/"results"/r["run"]
    prior(root,r["sha256"])
    arm,mode=r["arm"],r["mode"]
    stem=arm+"_"+mode+"_"
    if arm=="of":
        path,=(root/"out").glob("Results_*/Orthogroups/Orthogroups.txt")
    else:
        path=root/"out/orthohmm_orthogroups.txt"
    closure,labels=from_groups(path,ids,owners)
    earlier=arr[stem+"groups"]
    mapping=set(zip(earlier,labels))
    if not len(mapping)==len(set(earlier))==len(set(labels)):
        raise ValueError("Different partition")
    keys=arr["keys"]
    x,y=np.divmod(keys,len(labels))
    if (not np.array_equal(closure,arr[stem+"membership_pairs"]) or
        not np.array_equal(labels[x]==labels[y],arr[stem+"membership"])):
        raise ValueError("Different closure")
    duplicates=0
    if mode=="phy":
        calls,duplicates=native(root,arm,ids,owners)
        if (not np.array_equal(calls,arr[stem+"native_pairs"]) or
            not np.array_equal(np.isin(keys,calls),arr[stem+"native"])):
            raise ValueError("Different native predictions")
    return duplicates


def blocks(arr,pred,mask,size,n):
    right=arr["positive"]
    groups=arr["site"]//size
    return np.stack([np.bincount(groups[mask&flag],minlength=(n+size-1)//size) for flag in
                    (right&pred,~right&pred,right&~pred,~right&~pred)],axis=1)


def ratios(data):
    tp,fp,fn,tn=data.T
    def ratio(a,b):
        return np.divide(a,b,out=np.full_like(a,np.nan,dtype=float),where=b!=0)
    return dict(precision=ratio(tp,tp+fp),recall=ratio(tp,tp+fn),f1=ratio(2*tp,2*tp+fp+fn),
                fpr=ratio(fp,tn+fp),fnr=ratio(fn,fn+tp))


def paired(arms,rng,replicates=20000):
    k,=set(len(m) for m in arms.values())
    if k<2:
        raise ValueError("Only one block")
    # Shared weights across arms; complete final (possibly shorter) block.
    draws=rng.multinomial(k,np.full(k,1./k),size=replicates)
    counts=np.vstack((np.ones(k),draws))
    samples={name:ratios(counts@values) for name,values in arms.items()}
    for prior_arm in ("original","of"):
        for key,v in samples["recovery"].items():
            other=samples[prior_arm][key]
            diff=v-other
            valid=diff[1:][np.isfinite(diff[1:])]
            row=dict(against=prior_arm,metric=key,blocks=k,resamples=replicates,valid=len(valid))
            for col,x in (("reference",other[0]),("recovery",v[0]),("delta",diff[0])):
                row[col]=float(x) if np.isfinite(x) else None
            lo,hi=(np.quantile(valid,(.025,.975)) if len(valid) else (None,None))
            yield dict(**row,lo=lo,hi=hi)


def contrasts(arr,scores,n):
    gen=np.random.default_rng(611352)
    values=[]
    for mode,endpoint in (("seq","membership"),("phy","native"),("phy","membership")):
        for subset,select in trial.masks(arr):
            tag=dict(mode=mode,endpoint=endpoint,subset=subset)
            parts={}
            for arm in trial.run.ARMS:
                pred=arr["_".join((arm,mode,endpoint))]
                for i,scope in enumerate(trial.SCOPES):
                    mask=select if not i else select&(arr["duplicates"]==i-1)
                    matrix=blocks(arr,pred,mask,trial.BLOCK,n)
                    reported,=(r for r in scores if r["arm"]==arm and r["scope"]==scope
                               and all(r[k]==v for k,v in tag.items()))
                    totals=matrix.sum(axis=0,keepdims=True)
                    check={k:int(v) for k,v in zip(("tp","fp","fn","tn"),totals[0],strict=True)}
                    for name,v in ratios(totals).items():
                        check[name]=v[0] if np.isfinite(v[0]) else None
                    for k,v in check.items():
                        if not (reported[k]=="NA" if v is None else float(reported[k])==v):
                            raise ValueError("Count disagreement")
                    if not i:
                        parts[arm]=matrix
            values.extend(dict(**tag,**r) for r in paired(parts,gen))
    return values


def run(ds,dest):
    job,=(v for v in rows(HERE/"R510_jobs.tsv") if v["dataset"]==ds)
    folder=REC/f"results/R510-{ds}"
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        ref=prior(folder,job["sha256"])
        if ref["code"]!=digest(trial.__file__):
            raise ValueError("Changed scoring code")
        prior(REC/f"results/R506-{ds}",ref["source"])
        arr=dict(np.load(folder/"decisions.npz"))
        idx,owners,n=rebuild(ds,arr)
    records=[]
    sources=list(rows(folder/"sources.tsv"))
    if {(s["mode"],s["arm"]) for s in sources}!=set(product(trial.MODES,trial.run.ARMS)) or len(sources)!=6:
        raise ValueError("Missing method")
    for r in sources:
        with timed(clock,r["run"]):
            dup=check_output(r,idx,owners,arr)
            records.append(dict(run=r["run"],source=r["sha256"],reverse_repeats=dup))
    scores=list(rows(folder/"scores.tsv"))
    if len(scores)!=108:
        raise ValueError("Missing score rows")
    with timed(clock,"bootstrap"):
        values=contrasts(arr,scores,n)
        table(dest/"intervals.tsv",values)
        table(dest/"checks.tsv",records)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,code=digest(__file__),
          source=job["sha256"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
