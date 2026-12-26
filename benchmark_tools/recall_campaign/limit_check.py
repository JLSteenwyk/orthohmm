"""R562: independent CLI product readback, sparse bipartite reachability and rational scores."""
from collections import Counter
from fractions import Fraction
import os
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from common import HERE, REC, WORKING, digest, labels, read_groups, write, timed
from endpoint_audit import parse
from panel import rows
from precision_headroom import POOLED, TARGETS, first
from reference import Dataset
from report import table


def accessible(parent,group):
    """Use a disjoint namespace for candidate labels and final group labels."""
    if not len(group) or len(parent)!=len(group) or min(group.min(),parent.min())<0:
        raise ValueError("Invalid labels")
    _,left = np.unique(parent,return_inverse=True)
    _,right = np.unique(group,return_inverse=True)
    right += left.max()+1
    n = right.max()+1
    graph = coo_matrix((np.ones(len(left),bool),(left,right)),shape=(n,n)).tocsr()
    count,label = connected_components(graph,directed=False)
    if not np.array_equal(label[left],label[right]) or len(np.unique(label[left]))!=count:
        raise ValueError("Invalid bipartite reachability")
    return label[left]


def scores(endpoint,counts,clean=False):
    if not counts or any(t<0 or f<0 or m<0 for t,f,m,_ in counts):
        raise ValueError("Invalid contingency")
    if clean:
        counts = [(t,0,m,w) for t,f,m,w in counts]
    if endpoint in {"SwissTrees","TreeFam-A"}:
        p = sum(Fraction(t+2,t+f+4) for t,f,m,w in counts)/len(counts)
        r = sum(Fraction(t+2,t+m+4) for t,f,m,w in counts)/len(counts)
        p,r = round(float(p),8),round(float(r),8)
    else:
        t,f,m = (sum(Fraction(row[j],row[3]) for row in counts) for j in range(3))
        p,r = float(t/(t+f)) if t+f else 0.,float(t/(t+m))
    return p,r,(2*p*r/(p+r) if p+r else 0.)


def supporting(ref,g,keys):
    if ref.qfo:
        pred = ref.eligible & np.isin(ref.keys,keys,kind="sort")
    else:
        pred = g[ref.x]==g[ref.y]
    fp = Counter()
    if ref.macro:
        fp.update(ref.fi[pred & ~ref.positive].tolist())
    elif ref.name=="VGNC":
        keep = np.zeros(ref.n,bool)
        keep[list(ref.vgnc)] = True
        a,b = np.divmod(keys,ref.n)
        eligible = keep[a] & keep[b]
        negative = set((ref.sp[k],label) for k,label in ref.vgnc.items())
        for x,y in zip(a[eligible],b[eligible],strict=True):
            fx,fy = ref.vgnc[x],ref.vgnc[y]
            sx,sy = ref.sp[x],ref.sp[y]
            if fx!=fy and sx!=sy and (sx,fy) in negative and (sy,fx) in negative:
                fp[0]+=1
    elif ref.name=="Three Kingdoms":
        called = Counter(g[list(ref.selected)].tolist())
        fp[0] = sum(s*(s-1)//2 for s in called.values())-int(pred.sum())
    else:
        for k,truth in ref.groups.items():
            mult = Counter(g[list(truth)].tolist())
            for z in np.flatnonzero(np.isin(g,list(mult))):
                if z not in truth and z not in ref.excluded[k]:
                    fp[k] += mult[g[z]]
    return pred & ref.positive,fp


def counts(ref,pred,fp):
    if ref.name in POOLED:
        return [(int(pred.sum()),sum(fp.values()),int(ref.positive.sum()-pred.sum()),1)]
    tp = Counter(ref.fi[pred].tolist())
    fn = Counter(ref.fi[ref.positive & ~pred].tolist())
    return [(tp[i],fp[i],fn[i],len(ref.groups[i])-1 if not ref.macro else 1)
            for i in range(len(ref.families))]


def compare(ref,g,keys,bipartite,can,reported,prior):
    pred,fp = supporting(ref,g,keys)
    x,y = ref.x,ref.y
    usable = ref.eligible & ref.positive & ~pred
    direct = usable & (can[x]==can[y])
    add = usable & (bipartite[x]==bipartite[y])
    if (np.any(direct & ~add) or np.any(pred & (bipartite[x]!=bipartite[y]))
            or int(prior["tp"])!=int(pred.sum()) or int(prior["fp"])!=sum(fp.values())):
        raise ValueError("Conflicting counts")
    start = counts(ref,pred,fp)
    best = counts(ref,pred|add,fp)
    p,r,f = scores(ref.name,start)
    a,b,c = scores(ref.name,best)
    u,v,w = scores(ref.name,best,clean=True)
    values = (p,r,f,a,b,c,u,v,w)
    from_file = tuple(float(prior[k]) for k in ("precision","recall","f1"))+tuple(
       float(reported[k]) for k in ("retain_p","recall","retain_f","remove_all_p","recall","remove_all_f"))
    error = max(abs(x-y) for x,y in zip(values,from_file,strict=True))
    if error>1e-13 or int(add.sum())!=int(reported["available"]):
        raise ValueError((ref.name,error,values,from_file))
    result = dict(endpoint=ref.name,tp=int(pred.sum()),fp=sum(fp.values()),direct=int(direct.sum()),
            closure=int(add.sum()),extra_by_indirect=int((add&~direct).sum()),observed=f,keep_prior_fp=c,
            remove_all_fp=w,max_abs_diff=error)
    if ref.name in POOLED:
        t,errors,m,weight = best[0]
        remaining = int((usable&~add).sum())
        for assumption,clear in (("retain",False),("perfect",True)):
            def reaches(k):
                return scores(ref.name,[(t+k,errors,m-k,weight)],clean=clear)[2]>=TARGETS[ref.name]
            need = first(remaining,reaches)
            result["outside_needed_"+assumption] = need
            if need is not None and (not reaches(need) or need>0 and reaches(need-1)):
                raise ValueError("Not minimal")
    return result


def run(ds,dest):
    clock = {}
    dest.mkdir()
    with timed(clock,"read"):
        d = Dataset(ds)
        ledger, = (r for r in rows(HERE/"R222_ledger.tsv") if r["dataset"]==ds and r["mode"]=="phy")
        path = REC/("production" if ds=="qfo" else "confirmation")/f"{ledger['experiment']}-{ds}-phy"
        source = path/"out"/WORKING/"phylogeny_candidate_superfamilies.txt"
        if digest(source)!=ledger["candidate"]:
            raise ValueError("Changed candidate partition")
        can = labels(read_groups(source,d.ids),d.n)
        g,keys,proof = parse(d,"phy",ledger)
        bipartite = accessible(can,g)
        reported = {r["endpoint"]:r for r in rows(HERE/"R560b_bounds.tsv") if r["layer"]=="closure"}
        prior = {r["endpoint"]:r for r in rows(HERE/"R492_audit.tsv")
                 if r["arm"]=="recovery" and r["mode"]=="phy"}
    with timed(clock,"verify"):
        records = [compare(ref,g,keys,bipartite,can,reported[ref.name],prior[ref.name]) for ref in d.refs]
        table(dest/"check.tsv",records)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],code=digest(__file__),
         inputs=proof,candidate=digest(source),clock=clock,
         reports={f:digest(HERE/f) for f in ("R222_ledger.tsv","R492_audit.tsv","R560b_bounds.tsv")},
         files={"check.tsv":digest(dest/"check.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
