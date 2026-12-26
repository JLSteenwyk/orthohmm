"""R493. Verify all three matched panels from source scores and fresh-file readbacks."""
from math import isclose
from statistics import mean

from common import HERE,REC,digest,read
from panel import aggregate,ENDPOINTS,load,rows
from report import table

METRICS=("precision","recall","f1")
LABELS={"archive":"historical","R002":"control","R135":"recovery"}


def keyed(data,*columns):
    out={}
    for row in data:
        key=tuple(row[j] for j in columns)
        if key in out:
            raise ValueError("Duplicate comparison")
        out[key]=row
    return out


def values(row):
    x=tuple(float(row[k]) for k in METRICS)
    if any(not 0<=v<=1 for v in x) or not isclose(2*x[0]*x[1]/(x[0]+x[1]),x[2],abs_tol=1.e-11,rel_tol=0):
        raise ValueError("Bad benchmark score")
    return x


def reconcile(old,new):
    for metric in ("tp","fp"):
        retained=int(new["retained_"+metric])
        lost="lost_tp" if metric=="tp" else "removed_fp"
        if int(old[metric])!=retained+int(new[lost]) or int(new[metric])!=retained+int(new["added_"+metric]):
            raise ValueError("Inconsistent set differences")
    total=lambda r:int(r["tp"])+int(r["fn"])
    if total(old)!=total(new) or old["negatives"]!=new["negatives"]:
        raise ValueError("Inconsistent denominators")
    return total(new)


def contrast(mode,e,compiled,intervals):
    a,b=[compiled[label,mode,e] for label in ("control","recovery")]
    n=reconcile(a,b)
    record=dict(mode=mode,endpoint=e,product=b["unit"],positive_n=n)
    for k in ("retained_tp","retained_fp","added_tp","added_fp","lost_tp","removed_fp","marginal_precision"):
        record[k]=b[k]
    for k in METRICS:
        delta=float(b[k])-float(a[k])
        if delta!=float(b["delta_"+k]):
            raise ValueError("Different change")
        entry=intervals.pop((mode,e,k),None)
        if (entry is None)!=(e in ("TreeFam-A","VGNC")) or entry and float(entry["change"])!=delta:
            raise ValueError("Missing or changed bootstrap")
        record.update({k+"_original":a[k],k+"_recovery":b[k],k+"_delta":delta,
                       k+"_low":None if not entry else entry["low"],k+"_high":None if not entry else entry["high"]})
    return record


def panels(audit):
    prior=load()
    results=keyed(rows(HERE/"R273b_points.tsv"),"panel","method","endpoint")
    totals=keyed(rows(HERE/"R273b_summary.tsv"),"panel","method")
    variants=keyed(rows(HERE/"R273b_weighted.tsv"),"panel","method","scheme")
    for k,label in LABELS.items():
        panel={m:arm.copy() for m,arm in prior.items()}
        if k!="archive":
            for mode in ("phy","seq"):
                panel["OrthoHMM2-"+mode.title()]={e:values(audit[label,mode,e]) for e in ENDPOINTS}
        stats=aggregate(panel)
        for m in sorted(panel,key=lambda key:(-stats[key]["mean_F1"],key)):
            row=totals.pop((k,m))
            for field,expect in stats[m].items():
                if str(expect)!=row[field]:
                    raise ValueError(f"Different aggregate {m} {field}")
            for e in ENDPOINTS:
                z=results.pop((k,m,e))
                if (values(z)!=panel[m][e] or float(z["rank"])!=stats[m][e+"_rank"] or
                        z["frontier"]!=str(stats[m][e+"_PR_frontier"])):
                    raise ValueError("Different scores")
            s=stats[m]
            alternatives={"all":s["mean_F1"],"primary":s["primary_mean_F1"],
                          "dataset":s["dataset_balanced_F1"]}
            for exclude in ENDPOINTS:
                alternatives["omit_"+exclude]=mean(v[2] for key,v in panel[m].items() if key!=exclude)
            for scheme,expected in alternatives.items():
                if abs(float(variants.pop((k,m,scheme))["f1"])-expected)>1e-14:
                    raise ValueError("Different weighting")
            yield dict(panel=label,configuration=m,**s,
                       frontier_count=sum(s[e+"_PR_frontier"] for e in ENDPOINTS),
                       higher_than_OF_Phy=sum(panel[m][e][2]>panel["OrthoFinder-Phy"][e][2] for e in ENDPOINTS))
    if results or totals or variants:
        raise ValueError("Unexpected additional comparison")


def run():
    receipts={job["dataset"]:job["sha256"] for job in rows(HERE/"R492_jobs.tsv")}
    paired=[]
    for dataset in ("ob","three","qfo"):
        folder=REC/("results/R492-"+dataset)
        path=folder/"verified.json"
        proof=read(path)
        if (digest(path)!=receipts.pop(dataset) or digest(HERE/"endpoint_audit.py")!=proof["source"]
            or digest(folder/"audit.tsv")!=proof["files"]["audit.tsv"]
            or any(digest(HERE/f)!=v for f,v in proof["inputs"].items())):
            raise ValueError("Source mismatch")
        paired.extend(dict(dataset=dataset,**v) for v in rows(folder/"audit.tsv"))
    audits=keyed(paired,"arm","mode","endpoint")
    stored=keyed(rows(HERE/"R492_audit.tsv"),"arm","mode","endpoint")
    if len(stored)!=20 or receipts or any(stored[k].get(field)!=v for k,r in audits.items() for field,v in r.items()):
        raise ValueError("Incorrect compact archive")
    intervals=keyed(rows(HERE/"R135_intervals.tsv"),"mode","endpoint","quantity")
    contrasts=[contrast(mode,e,audits,intervals) for mode in ("seq","phy") for e in ENDPOINTS]
    methods=list(panels(audits))
    if intervals or len(methods)!=30 or len(audits)!=20:
        raise ValueError("Unexpected counts")
    table(HERE/"R493_deltas.tsv",contrasts)
    table(HERE/"R493_methods.tsv",methods)


if __name__=="__main__":
    run()
