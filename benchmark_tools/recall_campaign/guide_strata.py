"""R762. Post hoc marker-occupancy strata; no recalibration or new species trees."""
import os
import sys

import numpy as np

import expansion_outcomes as base
import expansion_cross as cross
from expansion_inputs import compact
from expansion_marker_support import ARMS,coverage
from expansion_summary import CROSS,SEQ,RS,RP,item
from common import REC,digest,write
from guide_balance import BINS,TRANSITIONS
from official_recall import closure
from reference import contains
from report import table
from validation_register import records


def buckets(d):
    tip_table = records("R737_tips",dataset=d.name)
    index = {int(r["taxon"]):r["proteome"] for r in tip_table}
    order = sorted(index.values())
    if (len(order)!=len(set(order)) or len(order)!=len(tip_table)
            or set(index)!=set(d.sp) or set(index)!=set(range(len(order)))):
        raise ValueError("Changed taxa")
    counts = []
    for arm in ARMS:
        source = item(d.name,"R760_sources",arm=arm)
        if source["tip_order"]!=compact(order):
            raise ValueError("Changed marker indexing")
        markers = records("R760_markers",dataset=d.name,arm=arm)
        occupancy,_ = coverage(markers,len(order),int(source["core"]))
        counts.append([occupancy[order.index(index[i])] for i in range(len(order))])
    if {r["tree"] for r in records("R696_products",dataset=d.name,mode="phy")}!={source["guide"]}:
        raise ValueError("Recovery used a different guide")
    lower = np.minimum(*counts)
    values = np.where(lower>=4,3,np.where(lower>=2,2,1))
    for t in (1,2,4):
        r = item(d.name,"R761_splits",unit="split",minimum=str(t))
        if int(r["retained"])!=np.count_nonzero(lower>=t):
            raise ValueError("Inconsistent marker set")
    return values[d.sp]


def stratum(categories,x,y):
    return np.where((x<0)|(y<0),0,np.minimum(categories[x],categories[y]))


def by_count(series):
    return np.bincount(series,minlength=len(BINS))


def identities(ref,pairs,groups,stats):
    result = (base.Outcome(ref,pairs=pairs) if ref.qfo and pairs is not None
              else base.Outcome(ref,groups=groups))
    if any(float(stats[k])!=result.summary[k] for k in ("tp","fp","fn",*base.PRF)):
        raise ValueError("Changed reference prediction")
    errors = ({(int(ref.x[i]),int(ref.y[i])) for i in result.fp} if ref.macro else result.fp)
    if len(errors)!=len(result.fp):
        raise ValueError("Repeated directional pair")
    return result.tp,errors


def score_change(ref,cat,start,end):
    before,fp = start
    after,other = end
    index = stratum(cat,ref.x,ref.y)
    profile = {k:by_count(index[mask]) for k,mask in (
        ("positives",ref.positive),("eligible",ref.eligible&ref.positive),
        ("retained_tp",before&after),("added_tp",after&~before),("lost_tp",before&~after))}
    for k,sub in (("retained_fp",fp&other),("removed_fp",fp-other),("added_fp",other-fp)):
        x,y = np.asarray(sorted(sub),dtype=np.int64).reshape(-1,2).T
        profile[k] = by_count(stratum(cat,x,y))
    return profile


def paired(cat,source,rival):
    seen = np.zeros(len(BINS),int)
    lost = seen.copy()
    for start in range(0,len(source),262144):
        sample = source[start:start+262144]
        hit = contains(rival,sample)
        index = stratum(cat,*np.divmod(sample,len(cat)))
        seen += by_count(index[hit])
        lost += by_count(index[~hit])
    return seen,lost


def calls(cat,start,end):
    common,losses = paired(cat,start,end)
    copy,gains = paired(cat,end,start)
    if not np.array_equal(common,copy):
        raise ValueError("Inconsistent join")
    return dict(common=common,added=gains,lost=losses)


def products(d):
    for cell,g,pairs,stamp in cross.products(d):
        yield cell,g,pairs,stamp
    for cell,mode,trial in ((SEQ,"seq",False),(RS,"seq",True),(RP,"phy",True)):
        data = item(d.name,"R222_ledger",mode=mode) if trial else None
        g,pairs,files = base.ep.parse(d,mode,data)
        yield cell,g,pairs,(data["execution"] if trial else files["membership"])


def run(name):
    ds = name.split("-")[1]
    if ds not in ("qfo","three"):
        raise ValueError("Only the studies with a guide change")
    dest = REC/"results"/name
    dest.mkdir()
    d = base.dataset(ds)
    categories = buckets(d)
    states,unrestricted = {},{}
    for cell,g,pairs,stamp in products(d):
        source = "R665_cells" if cell in CROSS else "R662_cells"
        for ref in d.refs:
            reference = item(ds,source,cell=cell,endpoint=ref.name)
            if reference["source_sha"]!=stamp:
                raise ValueError("Different result file")
            states[cell,ref.name] = identities(ref,pairs,g,reference)
        count = int(reference["predicted_cross_species_pairs"])
        keys = closure(g,d.sp,count) if pairs is None else pairs
        if len(keys)!=count:
            raise ValueError("Different coverage")
        unrestricted[cell] = keys
        print(cell,count,flush=True)
    counts,totals = [],[]
    for start,end in TRANSITIONS:
        movement = calls(categories,unrestricted[start],unrestricted[end])
        for i,level in enumerate(BINS):
            totals.append(dict(before=start,after=end,coverage=level,**{k:v[i] for k,v in movement.items()}))
        for ref in d.refs:
            profile = score_change(ref,categories,states[start,ref.name],states[end,ref.name])
            for i,level in enumerate(BINS):
                counts.append(dict(before=start,after=end,endpoint=ref.name,coverage=level,
                              **{k:v[i] for k,v in profile.items()}))
    table(dest/"counts.tsv",counts)
    table(dest/"calls.tsv",totals)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          files={k:digest(dest/k) for k in ("counts.tsv","calls.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
