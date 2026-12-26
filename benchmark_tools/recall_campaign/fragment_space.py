"""R309/310. Fragment opportunity audit, using only the R138 inputs and retained hits."""
import os
import sys

import numpy as np

import fragment_inputs as source
from fragment_inputs import trial
from common import REC,read,digest,timed,write
from family_space import compact,between,edge_keys
from flow_capacity import ceiling
from reference import Dataset,contains
from screen_combine import cache
from screen_sparse import read_extra
from scores import Outcome
from stages import checked
from report import table


def evidence(g,sp,length,h,hits,questions,mode):
    n = len(g)
    x,y = np.divmod(questions,n)
    a,b = g[x],g[y]
    size,taxa,mask = trial.rec.composition(g,sp)
    keys = edge_keys(g,x,y)
    unique,idx = np.unique(keys,return_inverse=True)
    separate = a!=b
    gap = separate&~np.any(mask[a]&mask[b],axis=1)
    small = np.minimum(length[x],length[y])
    large = np.maximum(length[x],length[y])
    def joined(q,t):
        return between(g,unique,q,t)[idx]>0
    genes = np.arange(n,dtype=np.int32)
    def direct(q,t):
        return between(genes,questions,q,t)>0
    q = np.repeat(genes,np.diff(h.offsets))
    any_direct = direct(q,h.target)
    any_leader = joined(q,h.target)
    primary,supplement = hits
    any_family = joined(*primary)|joined(*supplement)
    if (any_leader&~any_family).any():
        raise ValueError("Leaders outside hits")
    # Reassess the per-edge filters on surviving groups. Not a causal intervention.
    links,_ = trial.rec.evidence.collect(sp,h,g,genes,size,mask)
    u,v = links.left,links.right
    floor = .75 if mode=="phy" else .50
    ok = links.gap>=.15
    if mode=="seq":
        ok &= links.copy_margin>=0
    length_ok = np.minimum(length[u],length[v])>=floor*np.maximum(length[u],length[v])
    def via(take):
        return contains(np.unique(edge_keys(g,u[take],v[take])),keys)
    supported = gap&via(ok)
    compatible = gap&via(ok&length_ok)
    one = np.minimum(size[a],size[b])==1
    library = gap&(np.maximum(taxa[a],taxa[b])>=2)
    return dict(same=~separate,overlap=separate&~gap,disjoint=gap,
                unequal=gap&(small<floor*large),direct=gap&(direct(*primary)|direct(*supplement)),
                direct_leader=gap&any_direct,family_hit=gap&any_family,leader=gap&any_leader,
                link=supported,mutual=gap&via(ok&links.reciprocal),passes=compatible,
                length_only=supported&~compatible,short_mutual=gap&via(ok&links.reciprocal)&~compatible,
                profile=library,profile_one=library&one,profile_short=library&(small<floor*large),
                profile_no_hit=library&~any_family,profile_no_leader=library&~any_leader,
                profile_simple=library&(taxa[a]==size[a])&(taxa[b]==size[b]))


def segments(names,mask,keys):
    codes = np.array([{"left":1,"right":2,None:0}[mask.get(g)] for g in names])
    a,b = codes[keys//len(names)],codes[keys%len(names)]
    return np.select([(a==0)&(b==0),(a==0)|(b==0),a==b],
                     ["neither","one","same"],"opposite")


def dev_one(root,inputs,mask):
    events = []
    clean = {}
    for context in ("clean","censored"):
        _,names,sp,length,h,arms,truth,hits = source.observation(root,inputs[context],context)
        bins = segments(names,mask,truth)
        if context=="clean":
            previous = names,truth
        elif names!=previous[0] or not np.array_equal(truth,previous[1]) or set(arms)!=set(clean):
            raise ValueError("Not matched")
        for mode,(g,keys) in arms.items():
            print(root.name,context,mode,"crossing",source.crossing(mode,g,keys),flush=True)
            assigned = contains(keys,truth)
            if context=="clean":
                clean[mode] = assigned
            feature = evidence(g,sp,length,h,hits,truth,mode)
            for label in ("neither","one","same","opposite"):
                where = bins==label
                for presence,known in (("prior",clean[mode]),("miss",~clean[mode])):
                    chosen = where&known
                    missing = chosen&~assigned
                    events.append(dict(condition=root.name.rsplit("_",1)[0],seed=int(root.name.split("_")[-1]),
                         mode=mode,context=context,segment=label,clean_call=presence,positive=int(chosen.sum()),
                         called=int((chosen&assigned).sum()),lost=int(missing.sum()),
                         **{k:int((v&missing).sum()) for k,v in feature.items()}))
    return events


def real(name,clock):
    with timed(clock,"inputs"):
        d = Dataset(name)
        length = checked(REC/f"results/R003-{name}","trace.npz","trace")["lengths"]
        h = cache(d,"R201","prior")
        leaders = trial.rec.evidence.Leaders(*(h[k] for k in ("offset","target","score","runner")))
        fields = read_extra(d,"R053")
        hits = (trial.get_hits(d)[:2],(fields["x"],fields["y"]))
    output = []
    for mode in ("seq","phy"):
        with timed(clock,mode):
            arm = cache(d,"R135",mode)
            g = compact(arm["groups"])
            pairs = arm["keys"]
            records = []
            for r in d.refs:
                base = Outcome(r,pairs=pairs) if r.qfo and mode=="phy" else Outcome(r,groups=g)
                missing = r.positive&r.eligible&~base.pred
                records.append((r,base,missing))
            keys = np.unique(np.concatenate([r.keys[m] for r,_,m in records]))
            if not len(keys):
                raise ValueError("No positive opportunities")
            features = evidence(g,d.sp,length,leaders,hits,keys,mode)
            for r,base,missing in records:
                idx = np.searchsorted(keys,r.keys[missing])
                for policy,bits in features.items():
                    yes = np.zeros(len(missing),bool)
                    yes[missing] = bits[idx]
                    output.append(dict(mode=mode,endpoint=r.name,policy=policy,
                                  eligible=int(missing.sum()),**ceiling(r,base,yes)))
    return output


def run(name,dest):
    source.validate()
    dest.mkdir()
    clock = {}
    if name=="dev":
        report = []
        for root,prepared,mask in source.cases():
            with timed(clock,root.name):
                report.extend(dev_one(root,prepared,mask))
    else:
        report = real(name,clock)
    table(dest/"space.tsv",report)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=name,clock=clock,
          driver=digest(__file__),inputs=digest(source.__file__),files={"space.tsv":digest(dest/"space.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
