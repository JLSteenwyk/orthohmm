"""R730. Attribute Phy recall differences on each reference's own scale."""
import numpy as np

from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS
from report import table
from validation_register import check, records


SCOPES = {
    "control_hit": ("control_hit",),
    "ineligible": ("not_in_input","within_species"),
    "candidate": ("membership","root_split","duplication"),
    "earlier_partition": ("copy_or_refinement","transient_cluster"),
    "connected": ("different_leiden",),
    "significant": ("discarded_edge",),
    "unscored_passing": ("missed_candidate_passes_hmm",),
    "weak": ("insufficient_direct_score",),
}
KINDS = ("both","oh_only","of_only","neither")
REASONS = [k for s in SCOPES.values() for k in s]
PEER = dict(configuration="OrthoHMM2-Phy",other="OrthoFinder-Phy")


def assemble(items, origins):
    # Compress histories only after checking all exclusive R644c reasons.
    keyed(items,"reason","index")
    old = keyed(origins,"reason")
    if set(REASONS[1:]) != {k for (k,) in old}:
        raise ValueError("Missing original reason")
    indices = {int(r["index"]) for r in items}
    if indices != set(range(len(indices))) or not indices:
        raise ValueError("Missing family index")
    labels = np.zeros((len(indices),len(REASONS),len(KINDS)),dtype=np.int64)
    for r in items:
        v = [int(r[k]) for k in KINDS]
        if min(v)<0 or not any(v):
            raise ValueError("Invalid positive counts")
        labels[int(r["index"]),REASONS.index(r["reason"])] = v
    for (reason,), row in old.items():
        totals = labels[:,REASONS.index(reason)].sum(axis=0)
        check(totals.sum(),row["misses"],reason)
        check(totals[:2].sum(),row["recovered"],reason)
    return np.stack([labels[:,[REASONS.index(k) for k in names]].sum(axis=1)
                     for names in SCOPES.values()],axis=1)


def totals(e, counts):
    own = counts[:,:,:2].sum(axis=(1,2))
    other = counts[:,:,[0,2]].sum(axis=(1,2))
    original = counts[:,0].sum(axis=1)
    n = counts.sum(axis=(1,2))
    total = counts.sum(axis=(0,1))
    crossing, = records("R670_overlaps",endpoint=e,**PEER)
    for k,v in zip(("both_tp","recovery_only_tp","other_only_tp","both_missed"),total,strict=True):
        check(crossing[k],v,k)
    contrast, = records("R719_contrasts",study="principal",setting=e,mode="phy")
    for k,v in zip(("retained_tp","lost_tp","added_tp"),(counts[:,0,:2],counts[:,0,2:],counts[:,1:,:2]),strict=True):
        check(contrast[k],v.sum(),k)
    base = records("R720a_moves",endpoint=e,mode="phy")
    if e in ("VGNC","TreeFam-A"):
        if base or len(n)!=1:
            raise ValueError("Unexpected family resolution")
        return n,np.ones_like(n,dtype=float),contrast
    a = keyed(base,"index")
    b = keyed(records("R668_units",endpoint=e,configuration=PEER["other"]),"index")
    if set(a)!=set(b) or len(a)!=len(n):
        raise ValueError("Different unit roster")
    weights = []
    for i in range(len(n)):
        r,s = a[str(i),],b[str(i),]
        check(n[i],r["positives"],"reference")
        check(n[i],float(s["tp"])+float(s["fn"]),"other reference")
        check(s["weight"],r["weight"],"weight")
        check(other[i],s["tp"],"competitor")
        for k,v in (("retained_tp",counts[i,0,:2]),("lost_tp",counts[i,0,2:]),
                    ("added_tp",counts[i,1:,:2])):
            check(v.sum(),r[k],k)
        weights.append(float(r["weight"]))
    check(original.sum(),float(contrast["retained_tp"])+float(contrast["lost_tp"]),"prior TP")
    check(own.sum(),float(contrast["retained_tp"])+float(contrast["added_tp"]),"new TP")
    return n,np.array(weights),contrast


def scale(e, n, weights, sample):
    # Constant terms in the smoothed recalls cancel only in differences.
    if np.any(n<=0) or np.any(weights<=0) or np.any(sample.sum(axis=1)==0):
        raise ValueError("Empty denominator")
    if e in ("SwissTrees","TreeFam-A"):
        coef = sample / (n+4) / sample.sum(axis=1,keepdims=True)
        return coef, 2*coef.sum(axis=1)
    masses = sample * weights
    return masses/(masses@n)[:,None], np.zeros(len(sample))


def effects(counts):
    both, oh, of, neither = np.moveaxis(counts,2,0)
    # None of the labels in the first scope can be newly rescued.
    delta = both + oh
    delta[:,0] = -of[:,0]-neither[:,0]
    return np.stack([delta,oh-of],axis=2)


def with_total(z):
    return np.concatenate([z,z.sum(axis=1,keepdims=True)],axis=1)


def intervals(e, n, weights, changes, draws=20000):
    if len(n)==1:
        return np.full((2,*changes.shape[1:]),None)
    rng = np.random.default_rng(61125)
    sims = []
    for start in range(0,draws,500):
        sample = rng.multinomial(len(n),np.full(len(n),1/len(n)),size=min(draws-start,500))
        coef, _ = scale(e,n,weights,sample)
        sims.append(coef@changes.reshape(len(n),-1))
    values = np.concatenate(sims).reshape(draws,*changes.shape[1:])
    return np.quantile(values,[.025,.975],axis=0)


def analyze(e, items, origins):
    data = assemble(items,origins)
    n,w,contrast = totals(e,data)
    counts = with_total(data)
    changes = with_total(effects(data))
    cf,offset = scale(e,n,w,np.ones((1,len(n))))
    scale0 = cf[0]
    added = np.einsum("i,ijk->jk",scale0,changes)
    fractions = np.einsum("i,ijk->jk",scale0,counts)
    limits = intervals(e,n,w,changes)
    bench, = records("R330_scores",endpoint=e,mode="phy")
    orig = fractions[0].sum() + offset[0]
    ours = fractions[-1,:2].sum() + offset[0]
    peer = fractions[-1,[0,2]].sum() + offset[0]
    check(added[-1,0],ours-orig,"closure original")
    check(added[-1,1],ours-peer,"closure other")
    for x,target in ((orig,contrast["recall_control"]),(ours,contrast["recall_recovery"]),
                     (ours,bench["recall"]),(peer,bench["of_recall"])):
        check(round(float(x),8) if e in ("SwissTrees","TreeFam-A") else x,target,"observed")
    if len(n)>1:
        rival, = records("R669_deltas",endpoint=e,metric="recall",**PEER)
        for q,key in enumerate(("low","high")):
            check(limits[q,-1,1],rival[key],"paired competitor interval")
            check(limits[q,-1,0],contrast["recall_"+key],"paired control interval")
    for i,k in enumerate((*SCOPES,"total")):
        row = dict(endpoint=e,scope=k,units=len(n),draws=20000 if len(n)>1 else 0)
        for j,field in enumerate(KINDS):
            row[field] = counts[:,i,j].sum()
            row[field+"_mass"] = fractions[i,j]
        for j,key in enumerate(("vs_control","vs_of")):
            row[key] = added[i,j]
            row[key+"_low"],row[key+"_high"] = limits[:,i,j]
        yield row


def run():
    result = []
    for e in ENDPOINTS:
        result.extend(analyze(e,records("R729_labels",endpoint=e),records("R644c_origins",endpoint=e)))
    table(HERE/"R730_paths.tsv",result)


if __name__=="__main__":
    run()
