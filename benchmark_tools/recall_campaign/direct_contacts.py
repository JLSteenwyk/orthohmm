"""R842. Scorable pairs in the union of both HMM searches, before label-based bounds."""
from collections import defaultdict
import os
import shutil
import sys

import numpy as np

from second_flows import design, checked
from boundary_units import inputs
from common import REC,digest,read,task_cpus,write
from reference import contains,packed
from report import table
from scores import Outcome
from search_contrast import checkpoint
from validation_register import records


ORDERS = ("absolute_any","absolute_both","relative_any","relative_both")


def watched(d):
    mask = np.zeros(d.n,bool)
    for ref in d.refs:
        mask[list(ref.selected)] = True
    return mask


def directed(n,sp,batches,watch,one_sided):
    ns = int(sp.max())+1
    best = np.zeros((n,ns),float)
    seen = []
    for q,t,w in batches:
        if (not q.shape==t.shape==w.shape or q.ndim!=1 or np.any(q<0) or np.any(t<0) or
                np.any(q>=n) or np.any(t>=n) or not np.all(np.isfinite(w)) or np.any(w<=0)):
            raise ValueError("Invalid hit")
        ok = q!=t
        np.maximum.at(best,(q[ok],sp[t[ok]]),w[ok])
        relevant = (watch[q]|watch[t]) if one_sided else (watch[q]&watch[t])
        keep = relevant&ok
        seen.append((q[keep],t[keep],w[keep]))
    a,b,s = (np.concatenate(v) for v in zip(*seen,strict=True))
    code = 2*packed(a,b,n)+(a>b)
    if len(np.unique(code))!=len(code):
        raise ValueError("Repeated direction")
    keys,i = np.unique(code//2,return_inverse=True)
    absolute = np.zeros((len(keys),2),float)
    relative = np.zeros_like(absolute)
    direction = (i,code%2)
    absolute[direction] = s
    relative[direction] = s/best[a,sp[b]]
    return keys,dict(absolute_any=absolute.max(axis=1),absolute_both=absolute.min(axis=1),
                     relative_any=relative.max(axis=1),relative_both=relative.min(axis=1))


def search(d):
    fp = design.artifact("R003",d.name,"trace.npz")
    primary = read(fp.parent/"verified.json")["checkpoint"]
    x,y,w = checkpoint(d.checkpoint,primary)
    folder,_,novel = design.verified("R053",d.name)
    _,stored,proof = design.verified("R832",d.name)
    item, = records("R832_design",dataset=d.name)
    if stored["source"]!=novel:
        raise ValueError("Different secondary scores")
    with np.load(folder/"novel.npz") as reader:
        extra = tuple(reader[k] for k in ("x","y","score"))
    if len(extra[0])!=int(item["novel"]):
        raise ValueError("Different supplement")
    def batches():
        step = 1000000
        for j in range(0,len(x),step):
            yield x[j:j+step],y[j:j+step],w[j:j+step]
        yield extra
    keys,values = directed(d.n,d.sp,batches(),watched(d),d.name=="ob")
    return keys,values,dict(primary=primary,secondary=novel,repeat=proof)


def ob_errors(ref,q,t):
    families = defaultdict(list)
    for i,members in ref.groups.items():
        for x in members:
            families[x].append(i)
    for a,b in ((q,t),(t,q)):
        for j,(x,y) in enumerate(zip(a.tolist(),b.tolist(),strict=True)):
            for i in families.get(x,()):
                if y not in ref.groups[i] and y not in ref.excluded[i]:
                    yield (i,j)


def incidence(ref,keys):
    # Position in the one-copy undirected dictionary; multiple family-indexed
    # errors or positives are separate scoring incidences but never split ties.
    i = np.searchsorted(keys,ref.keys)
    present = ref.eligible & contains(keys,ref.keys)
    index = ref.fi if ref.macro or ref.name=="OrthoBench" else np.zeros(len(i),int)
    if ref.macro:
        return index[present],i[present],ref.positive[present]
    if not ref.positive.all():
        raise ValueError("Unexpected reference polarity")
    a,b = np.divmod(keys,ref.n)
    if ref.name=="OrthoBench":
        unit,errors = np.array(list(ob_errors(ref,a,b)),int).reshape(-1,2).T
    elif ref.name=="Three Kingdoms":
        owner = np.full(ref.n,-1,int)
        for gene,family in ref.owner.items():
            owner[gene] = family
        errors, = np.where((owner[a]>=0)&(owner[b]>=0)&(owner[a]!=owner[b]))
        unit = np.zeros(len(errors),int)
    elif ref.name=="VGNC":
        relevant = np.zeros(ref.n,bool)
        relevant[list(ref.vgnc)] = True
        ok = relevant[a]&relevant[b]
        rejected = ref.vgnc_negatives(zip(a[ok].tolist(),b[ok].tolist(),strict=True))
        x,y = np.array(sorted(rejected),np.int64).reshape(-1,2).T
        errors = np.searchsorted(keys,packed(x,y,ref.n))
        unit = np.zeros(len(errors),int)
    else:
        raise ValueError("Unknown reference")
    return (np.r_[index[present],unit],np.r_[i[present],errors],
            np.r_[np.ones(int(present.sum()),bool),np.zeros(len(errors),bool)])


def measured(ref,keys,values,groups,calls,closure):
    unit,i,truth = incidence(ref,keys)
    a,b = np.divmod(keys[i],ref.n)
    called = contains(calls,keys[i]) if ref.qfo else groups[a]==groups[b]
    outside = closure[a]!=closure[b]
    if np.any(outside&called) or np.any(a>=b) or (ref.qfo and np.any(ref.sp[a]==ref.sp[b])):
        raise ValueError("Unexpected closure or eligibility")
    known = records("R834b_channels",mode="phy",endpoint=ref.name)
    accounted = [r for r in known if r["support"]!="neither"]
    if (len(accounted)!=2 or
            (called&truth).sum()!=sum(int(r["retained_tp"])+int(r["added_tp"]) for r in accounted)
            or (called&~truth).sum()!=sum(int(r["retained_fp"])+int(r["added_fp"]) for r in accounted)):
        raise ValueError("Current scored hits disagree")
    rest = ~called
    data = dict(unit=unit[rest],truth=truth[rest],outside=outside[rest],keys=keys[i[rest]],
                **{k:v[i[rest]] for k,v in values.items()})
    ledger = []
    for z in records("R839_units",mode="phy",endpoint=ref.name):
        j = int(z["index"])
        mask = data["unit"]==j
        if (mask&data["truth"]).sum()!=int(z["existing"]):
            raise ValueError("Different positive opportunities")
        r, = records("R678_units",endpoint=ref.name,index=z["index"])
        for ext in (0,1):
            valid = mask&(data["outside"]==ext)
            tp = int((valid&data["truth"]).sum())
            if tp>(int(z["all_eligible"])-int(r["closure"]) if ext else int(r["closure"])):
                raise ValueError("Impossible reachability")
            both = valid&(data["absolute_both"]>0)
            ledger.append(dict(endpoint=ref.name,index=j,outside=ext,positive=tp,
                          negative=int((valid&~data["truth"]).sum()),
                          two_positive=int((both&data["truth"]).sum()),
                          two_negative=int((both&~data["truth"]).sum())))
    if sum(r["positive"]+r["negative"] for r in ledger)!=int(rest.sum()):
        raise ValueError("Extra scoring unit")
    return ledger,data


def bind(endpoint,proof):
    # R668 identifies each Phy execution by its pair file, even on
    # membership endpoints. Check the partition independently as well.
    previous, = records("R492_audit",mode="phy",arm="recovery",endpoint=endpoint)
    if any(proof[k]!=previous[k] for k in ("membership","pairs")):
        raise ValueError("Unmatched Phy execution")
    return proof["pairs"]


def run(label):
    _,ds = label.split("-")
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Check deployment budget")
    dest = REC/"results"/label
    dest.mkdir()
    d,calls,p,proof = inputs(ds)
    print("partitions",ds,flush=True)
    keys,values,evidence = search(d)
    print("contact pairs",len(keys),flush=True)
    all_rows = []
    for ref in d.refs:
        state = Outcome(ref,pairs=calls) if ref.qfo else Outcome(ref,groups=p["membership"])
        checked(ref,"OrthoHMM2-Phy","recovery",bind(ref.name,proof),state)
        ledger,data = measured(ref,keys,values,p["membership"],calls,p["closure"])
        all_rows.extend(ledger)
        np.savez(dest/(ref.name+".npz"),**data)
        print(ref.name,len(data["unit"]),flush=True)
    table(dest/"inventory.tsv",all_rows)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],sources=proof,
          script=digest(__file__),hits=evidence,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
