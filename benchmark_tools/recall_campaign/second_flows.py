"""R833. Where could the *direct* secondary search supply evidence for scored pairs?"""
import csv
import os
import sys

import numpy as np
import matched_calls as cli
from common import HERE,REC,digest,read,task_cpus,write
from recall_origins import checked
from reference import contains,packed
from report import table
from screen_combine import cache
import second_opportunities as design
from validation_register import records


STEPS = ("represented", "singleton", "not_chosen", "no_proposal", "other_target",
         "below_cutoff", "hit")
FORCED = ("weak", "unavailable", "available")
POSITIVE = ("missed_both", "lost_tp", "added_tp", "retained_tp")
NEGATIVE = ("uncalled", "removed_fp", "added_fp", "retained_fp")


class Opportunities:
    def __init__(self, sp, groups, genes, choice, accepted):
        self.sp = sp
        self.groups = groups
        self.size = np.bincount(groups)
        self.present = np.zeros((len(self.size),int(sp.max())+1), bool)
        self.present[groups,sp] = True
        self.row = np.full(len(sp),-1,np.int32)
        self.row[genes] = np.arange(len(genes))
        reps = np.bincount(groups[genes],minlength=len(self.size))
        expected = np.where((self.size>1)&~self.present.all(axis=1),np.minimum(3,self.size),0)
        if (choice.shape!=(len(genes),self.present.shape[1]) or choice.shape!=accepted.shape or
                np.count_nonzero(self.row>=0)!=len(genes) or not np.array_equal(expected,reps) or
                np.any(accepted & (choice<0)) or np.any((choice>=0)&self.present[groups[genes]])):
            raise ValueError("Invalid nomination matrix")
        self.choice = choice
        self.accepted = accepted

    def stage(self,q,t):
        taxon = self.sp[t]
        g, r = self.groups[q], self.row[q]
        # Earlier exclusions take precedence, even for absent representatives.
        target = self.choice[r,taxon]
        return np.select((self.present[g,taxon],self.size[g]==1,r<0,target<0,target!=t,
                          ~self.accepted[r,taxon]), range(6), default=6).astype(np.int8)


def directed(trace, n, q, t):
    half = len(trace["x"])//2
    a,b = trace["x"][:half], trace["y"][:half]
    keys = packed(a,b,n)
    hit = trace["found"]>0
    passed = trace["evalue"]<1e-4
    if (not np.all(a<b) or not np.all(np.diff(keys)>0)
            or not np.array_equal(trace["x"][half:],b) or not np.array_equal(trace["y"][half:],a)
            or np.any(hit & ~passed)):
        raise ValueError("Unpaired directed primary trace")
    requested = packed(q,t,n)
    i = np.searchsorted(keys,requested)
    if np.any(i>=half) or not np.array_equal(keys[i],requested):
        raise ValueError("Absent reference trace")
    forward = i+(q>t)*half
    reverse = i+(t>q)*half
    return (hit[forward]|hit[reverse]),passed[forward],passed[reverse]


def availability(fwd,rev,a,b):
    # A forced pass in the direction with no request is not an available pass.
    for level,passed in ((fwd,a),(rev,b)):
        if np.any(((level==6)&~passed)|((level==5)&passed)):
            raise ValueError("Primary forced and secondary observed scores disagree")
    return np.where(((fwd>=3)&a)|((rev>=3)&b),2,np.where(a|b,1,0))


def aggregate(primary, level, status, fields, opportunity=None):
    if not (len(primary)==len(level)==len(status)) or (fields==NEGATIVE and np.any(status==0)):
        raise ValueError("Unpaired rows or an uncalled error")
    categories = 1 if opportunity is None else len(FORCED)
    code = (primary.astype(np.int32)*len(STEPS)+level)*categories
    if opportunity is not None:
        code += opportunity
    cells = np.bincount(4*code+status,minlength=4*len(STEPS)*2*categories).reshape(-1,4)
    for value in np.flatnonzero(cells.sum(axis=1)):
        high, state = divmod(value,categories)
        hit, stage = divmod(high,len(STEPS))
        record = dict(primary=int(hit),stage=STEPS[stage])
        if opportunity is not None:
            record["forced"] = FORCED[state]
        record.update({k:int(v) for k,v in zip(fields,cells[value],strict=True) if k!="uncalled"})
        yield record


def one(ref,mode,old,new,op,first,trace,ev):
    active = ref.positive
    if (not ref.present.all() or any(not np.array_equal(getattr(ref,k),ev[k])
                                   for k in ("x","y","positive","fi"))
            or not np.array_equal(old.pred,ev["final" if mode=="phy" else "seq"])):
        raise ValueError("Changed labels or control")
    q,t = ref.x[active],ref.y[active]
    direct,a,b = directed(trace,ref.n,q,t)
    fwd,rev = op.stage(q,t),op.stage(t,q)
    possible = availability(fwd,rev,a,b)
    if (not np.array_equal(ev["significant"][active],direct) or
            not np.array_equal(ev["would_pass"][active],a|b)):
        raise ValueError("Different primary support")
    state = old.tp[active].astype(int)+2*new.tp[active]
    positives = list(aggregate(direct,np.maximum(fwd,rev),state,POSITIVE,possible))
    # Preserve family-indexed identities for OrthoBench and the exact VGNC
    # exclusivity rule in Outcome. Do not treat unlabelled calls as errors.
    union = sorted(old.fp|new.fp)
    state = np.array([int(x in old.fp)+2*int(x in new.fp) for x in union],int)
    if ref.macro:
        idx = np.array(union,int)
        q,t = ref.x[idx],ref.y[idx]
    else:
        q,t = np.array([pair[-2:] for pair in union],np.int64).reshape(-1,2).T
    direct = contains(first,q.astype(np.int64)*ref.n+t)|contains(first,t.astype(np.int64)*ref.n+q)
    errors = list(aggregate(direct,np.maximum(op.stage(q,t),op.stage(t,q)),state,NEGATIVE))
    expected, = records("R493_deltas",mode=mode,endpoint=ref.name)
    for data, columns in ((positives,POSITIVE[1:]),(errors,NEGATIVE[1:])):
        if any(sum(r[k] for r in data)!=int(expected[k]) for k in columns):
            raise ValueError("Unmatched control or recovery incidence")
    return positives,errors


def export(dest,name,data):
    path = dest/(name+".tsv")
    if data or name!="errors":
        table(path,data)
        return
    # A verified zero FP union has a schema but no observations.
    with path.open("x",newline="") as handle:
        csv.writer(handle,delimiter="\t",lineterminator="\n").writerow(
            ("mode","endpoint","primary","stage",*NEGATIVE[1:]))


def run(label):
    if task_cpus()!=1:
        raise ValueError("Single evaluator")
    ds = label.split("-")[1]
    dest = REC/"results"/label
    dest.mkdir()
    folder, receipt, stamp = design.verified("R832",ds)
    if receipt["script"]!=digest(design.__file__):
        raise ValueError("Different design")
    d = cli.Dataset(ds)
    groups = np.load(design.artifact("R001",ds,"seq.npy"))
    with np.load(folder/"matrix.npz") as z:
        op = Opportunities(d.sp,groups,z["genes"],z["choice"],z["accepted"])
    trace = dict(np.load(design.artifact("R003",ds,"trace.npz")))
    row, = records("TRACE_inventory",experiment="R005",dataset=ds)
    if digest(REC/f"results/R005-{ds}"/row["receipt"])!=row["sha256"]:
        raise ValueError("Different labels")
    first = np.load(d.checkpoint/"hit_queries.npy",mmap_mode="r").astype(np.int64)
    first *= d.n
    first += np.load(d.checkpoint/"hit_targets.npy",mmap_mode="r")
    first.sort()
    output = dict(positives=[],errors=[])
    for mode,key in zip(("seq","phy"),cli.OUR,strict=True):
        arms = {(ep,arm):(state,h) for arm,ep,state,h in cli.ours(d,key)}
        for ref in d.refs:
            old,new = arms[ref.name,"control"], arms[ref.name,"recovery"]
            for arm,(response,link) in (("control",old),("recovery",new)):
                checked(ref,key,arm,link,response)
            data = one(ref,mode,old[0],new[0],op,first,trace,cache(d,"R005",ref.name))
            for column,items in zip(output,data,strict=True):
                output[column].extend(dict(mode=mode,endpoint=ref.name,**r) for r in items)
            print(mode,ref.name,len(data[0]),len(data[1]),flush=True)
    for name,records_ in output.items():
        export(dest,name,records_)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,script=digest(__file__),
         design=stamp,primary=row["sha256"],comparison=digest(HERE/"R493_deltas.tsv"),
         files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
