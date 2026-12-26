"""R492. Score the fresh CLI partitions and native pairs, and count label mixing."""
from collections import Counter,defaultdict
from itertools import combinations
import os
import sys

import numpy as np
from common import HERE,PHY,REC,digest,frozen,labels,read,read_groups,timed,write
from panel import rows
from reference import Dataset,native_pairs
from report import table
from scores import Outcome,group_stats


def vgnc_negatives(labels,sp):
    by=defaultdict(Counter)
    for gene,name in labels.items():
        by[sp[gene]][name]+=1
    count=0
    for a,b in combinations(by.values(),2):
        shared=a.keys()&b.keys()
        count+=(sum(a[k] for k in shared)*sum(b[k] for k in shared)-
                sum(a[k]*b[k] for k in shared))
    return count


def negative_counts(ref,fp):
    if ref.macro:
        count=int((~ref.positive).sum())
        eligible=int((ref.eligible&~ref.positive).sum())
    elif ref.name=="VGNC":
        count=eligible=vgnc_negatives(ref.vgnc,ref.sp)
    elif ref.name=="Three Kingdoms":
        n=len(ref.selected)
        count=eligible=n*(n-1)//2-int(ref.positive.sum())
    elif ref.name=="OrthoBench":
        return dict(negatives=None,eligible_negatives=None,tn_raw=None,fpr_raw=None,
                    fpr_eligible=None)
    else:
        raise ValueError("Unknown endpoint")
    if not 0<=fp<=eligible<=count:
        raise ValueError("Invalid negative support")
    return dict(negatives=count,eligible_negatives=eligible,tn_raw=count-fp,
                fpr_raw=fp/count if count else None,fpr_eligible=fp/eligible if eligible else None)


def labelled(ref):
    if ref.groups:
        return ref.groups,"curated_RefOG" if ref.name=="OrthoBench" else "BUSCO_group"
    mapping=defaultdict(set)
    if ref.name=="VGNC":
        for gene,label in ref.vgnc.items():
            mapping[label].add(gene)
        return mapping,"VGNC_symbol"
    if not ref.macro:
        raise ValueError("Undefined reference labels")
    for fi,x,y in zip(ref.fi,ref.x,ref.y,strict=True):
        for gene in (x,y):
            if gene>=0:
                mapping[fi].add(gene)
    return mapping,"annotated_tree_not_OG"


def mixture(groups,ref):
    touched=defaultdict(set)
    labels=defaultdict(set)
    for name,genes in ref.items():
        for i in genes:
            touched[name].add(groups[i])
            labels[groups[i]].add(name)
    if not touched or len(touched)!=len(ref) or sum(map(len,touched.values()))!=sum(map(len,labels.values())):
        raise ValueError("Missing labelled group")
    mixed={i for i,items in labels.items() if len(items)>1}
    return dict(reference_labels=len(touched),split_labels=sum(len(x)>1 for x in touched.values()),
                pieces=sum(map(len,touched.values())),max_pieces=max(map(len,touched.values())),
                touching_groups=len(labels),mixed_label_groups=len(mixed),
                labels_mixed=sum(bool(set(v)&mixed) for v in touched.values()),
                max_labels_per_group=max(map(len,labels.values())))


def coverage(g,sp,pairs):
    sizes=np.bincount(g)
    stats=group_stats(g,sp)
    genes=np.zeros(len(g),bool)
    if pairs is None:
        lo=np.full(len(sizes),sp.max())
        hi=np.zeros(len(sizes),sp.dtype)
        np.minimum.at(lo,g,sp)
        np.maximum.at(hi,g,sp)
        genes[:]=lo[g]!=hi[g]
        calls,cross=stats["cross_pairs"],0
    else:
        x,y=np.divmod(pairs,len(g))
        genes[x]=genes[y]=True
        calls,cross=len(pairs),int(np.count_nonzero(g[x]!=g[y]))
    return dict(**stats,proteins=len(g),species=len(set(sp)),singleton_gene_fraction=stats["singletons"]/len(g),
                singleton_group_fraction=stats["singletons"]/stats["groups"],
                predicted_cross_species_pairs=calls,pair_covered_genes=int(genes.sum()),
                pair_gene_fraction=float(genes.mean()),pairs_outside_final_groups=cross)


def parse(d,mode,receipt):
    if receipt:
        label=receipt["experiment"]
        root=REC/("production" if label=="R139" else "confirmation")/f"{label}-{d.name}-{mode}"
        if digest(root/"verified.json")!=receipt["execution"] or receipt["dataset"]!=d.name or receipt["mode"]!=mode:
            raise ValueError("Different CLI")
    else:
        root=frozen(d.name,mode)
    out=root/"out"
    source=out/"orthohmm_orthogroups.txt"
    g=labels(read_groups(source,d.ids,named=True),d.n)
    docs=dict(membership=digest(source))
    pairs=None
    if mode=="phy":
        path=out/PHY/"orthohmm_pairwise_orthologs.tsv"
        docs["pairs"]=digest(path)
        pairs=native_pairs(path,d.ids,d.sp)
    if receipt and any(receipt[k]!=v for k,v in docs.items()):
        raise ValueError("Different native files")
    return g,pairs,docs


def score(d,mode):
    ledger,=(r for r in rows(HERE/"R222_ledger.tsv") if d.name==r["dataset"] and r["mode"]==mode)
    ctrl=read(REC/f"results/R002-{d.name}/verified.json")["arms"][mode]["endpoints"]
    candidate={r["endpoint"]:r for r in rows(HERE/"R135_scores.tsv") if r["mode"]==mode and r["dataset"]==d.name}
    before={}
    for arm,rc,expected in (("control",None,ctrl),("recovery",ledger,candidate)):
        g,pairs,files=parse(d,mode,rc)
        general=coverage(g,d.sp,pairs)
        if rc and any(general[k]!=int(rc[q]) for k,q in (("groups","orthogroups"),("singletons","singletons"),("proteins","genes"))):
            raise ValueError("Different CLI inventory")
        for ref in d.refs:
            result=Outcome(ref,pairs=pairs) if ref.qfo and mode=="phy" else Outcome(ref,groups=g)
            scope,unit=labelled(ref)
            mix=mixture(g,scope)
            record=expected[ref.name]
            changes={}
            if rc:
                changes=result.change(before[ref.name])
            else:
                before[ref.name]=result
            audit={**result.summary,**changes}
            if ref.groups:
                audit.update(pieces=mix["pieces"],fragmented=mix["split_labels"])
            for field,value in audit.items():
                if value is not None and float(record[field])!=value:
                    raise ValueError(f"Unmatched {arm} {mode} {ref.name} {field}")
            if rc and (int(record["cross_pairs"])!=general["cross_pairs"] or
                    (mode=="phy" and int(record["native"])!=len(pairs))):
                raise ValueError("Inconsistent pair inventory")
            others=negative_counts(ref,len(result.fp))
            if ref.macro and others["tn_raw"]!=result.summary["tn"]:
                raise ValueError("TN disagreement")
            yield dict(arm=arm,mode=mode,endpoint=ref.name,
                       unit="native" if mode=="phy" and ref.qfo else "membership",
                       **result.summary,**changes,**general,reference_type=unit,**mix,**others,
                       eligible_positives=int((ref.eligible&ref.positive).sum()),**files)


def run(name,dest):
    dest.mkdir()
    clock={}
    with timed(clock,"annotations"):
        d=Dataset(name)
    records=[]
    for mode in ("seq","phy"):
        with timed(clock,mode):
            records.extend(score(d,mode))
    if len(records)!=4*len(d.refs):
        raise ValueError("Incomplete scores")
    table(dest/"audit.tsv",records)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),files={"audit.tsv":digest(dest/"audit.tsv")},
          inputs={f:digest(HERE/f) for f in ("R135_scores.tsv","R222_ledger.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
