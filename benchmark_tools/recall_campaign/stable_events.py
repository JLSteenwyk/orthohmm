"""R481. Pair vs event-level replication after two distinct phylogeny perturbations.

Diagnostic only: no inference of membership or transfer of reference labels.
"""
import os
import sys
import numpy as np

from common import HERE,REC,timed,digest,write
from event_diagnostic import cohort,source,validate
from flow_capacity import ceiling
from gap_effect import data as trimmed
from panel import rows
from reference import contains,Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition


def events(parent,event):
    if len(parent)!=len(event) or np.any(parent<0) or np.any(event<0):
        raise ValueError("Invalid event")
    width = int(np.max(event,initial=0))+1
    if width*(int(np.max(parent,initial=0))+1)>2**63-1:
        raise OverflowError("Event IDs too large")
    return np.unique(parent.astype(np.int64)*width+event,return_inverse=True)[1]


def replicated(index,support):
    # Every pair from this call-producing node must be supported by one solver.
    if len(index)!=len(support) or support.dtype!=bool:
        raise ValueError("Different cohorts")
    return np.bincount(index[~support],minlength=int(np.max(index,initial=-1))+1)[index]==0


def consistency(z,iq,mask):
    idx = events(z["source"],z["event"])
    all_iq,all_mask = (replicated(idx,ok) for ok in (iq,mask))
    answer = {"original":np.ones(len(iq),bool)}
    for kind,a,b in (("pair",iq,mask),("event",all_iq,all_mask)):
        answer.update({kind+"_iq":a,kind+"_trim":b,kind+"_either":a|b,kind+"_both":a&b})
    return idx,answer


def rules(z):
    valid = z["valid"]&(z["votes"]>=3)
    calibrated = valid&(z["local"]>=.5)&(z["local"]<=2.)
    high = z["rbh"]
    inside = z["inside"]
    for tag,test in (("any",np.ones(len(valid),bool)),("strict",z["strict"]),
            ("rate",z["strict"]&calibrated)):
        for method,ok in (("all",True),("direct",z["direct"]),("mutual",high),("closer",inside),
                ("both",high&inside),("either",high|inside)):
            yield tag+":"+method,test&ok


def load(d):
    one, = rows(HERE/"R389_jobs.tsv")
    two, = rows(HERE/"R415_jobs.tsv")
    iqbase = REC/"results/R389-qfo"
    path = REC/"results/R415-qfo"
    receipt = source(iqbase,one["sha256"])
    if receipt["code"]!=digest(HERE/"likelihood_reconcile.py"):
        raise ValueError("Unexpected tree model")
    iq = cache(d,"R389","forest")
    gap = trimmed(path,two["sha256"])
    m = list(rows(iqbase/"families.tsv"))
    g = list(rows(path/"families.tsv"))
    names = {(r["source"],r["index"]):i for i,r in enumerate(m)}
    mapped = np.array([names[r["source"],r["index"]] for r in g])
    if (len(m)!=len(g) or len(m)!=len(names) or len(np.unique(mapped))!=len(m)
         or not all(r["matched"]==r["complete"]=="True" for r in m)
         or not np.array_equal(gap["family"]>=0,iq["family"]>=0)):
        raise ValueError("Different parents")
    live = iq["family"]>=0
    if (not np.array_equal(iq["family"][live],mapped[gap["family"][live]])
         or not all(np.array_equal(iq[k],gap[k]) for k in ("original","control","control_high"))
         or not np.array_equal(iq["control"],cache(d,"R400","graph")["tree"])):
        raise ValueError("Different control partition or products")
    z = cohort(d)
    if not contains(iq["control"],z["keys"]).all():
        raise ValueError("Not a subset")
    return z,consistency(z,contains(iq["alternative"],z["keys"]),
                         contains(gap["alternative"],z["keys"]))


def diagnostic(d,z,evidence,base):
    idx,replicas = evidence
    keys = z["keys"]
    prior = {ref.name:Outcome(ref,pairs=base["keys"]) for ref in d.refs}
    novel = ~contains(base["keys"],keys)
    crossing = base["groups"][keys//d.n]!=base["groups"][keys%d.n]
    if (np.any(~novel&crossing) or np.any(np.diff(keys)<=0) or
            np.any(d.sp[keys//d.n]==d.sp[keys%d.n])):
        raise ValueError("Not unique cross-species transactions")
    result = []
    for tag,mask in rules(z):
        for version,confirmed in replicas.items():
            active = novel&mask&confirmed
            extra = keys[active]
            n_sources = int(np.unique(z["source"][active]).size)
            n_events = int(np.unique(idx[active]).size)
            for ref in d.refs:
                old = prior[ref.name]
                out = addition(ref,old,extra)
                change = out.change(old)
                upper = ceiling(ref,old,contains(extra,ref.keys))
                if (upper["available"]!=change["added_tp"] or change["lost_tp"] or change["removed_fp"]):
                    raise ValueError("Nonadditive result")
                result.append(dict(rule=tag,match=version,endpoint=ref.name,extra=len(extra),
                    cross=int(np.sum(active&crossing)),sources=n_sources,events=n_events,
                    **out.summary,**change,**upper))
    return result


def run(dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset("qfo")
        base = cache(d,"R135","phy")
        z,ev = load(d)
    with timed(clock,"diagnosis"):
        result = diagnostic(d,z,ev,base)
        if len(result)!=162*3:
            raise ValueError("Incomplete panel")
        table(dest/"scores.tsv",result)
    write(dest/"verified.json",dict(dataset="qfo",clock=clock,job=os.environ["SLURM_JOB_ID"],
            code=digest(__file__),parents={k:digest(HERE/(k+"_jobs.tsv")) for k in ("R389","R415","R424")},
            files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
