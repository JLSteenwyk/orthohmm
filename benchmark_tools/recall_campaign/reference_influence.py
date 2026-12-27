"""R733. Re-evaluate all RefOGs using one declared analysis for both panels."""
from fractions import Fraction

import numpy as np

from aggregate_stability import frame
from common import HERE
from matched_frontiers import OURS, events, score
from report import table
from validation_register import records, check


OH = "OrthoHMM2-Phy"
OF = "OrthoFinder-Phy"
OB = "OrthoBench"


def family_f1(row):
    tp,fp,fn = (int(v) for v in row)
    if min(tp,fp,fn)<0 or tp+fn<=0 or (tp,fp,fn)!=tuple(row):
        raise ValueError("Invalid family counts")
    return Fraction(2*tp,2*tp+fp+fn)


def analysis(names, counts, weights, labels):
    n = len(labels)
    if (len(set(labels))!=n or n<2 or set(OURS)-set(names)
            or counts.shape!=(n,len(names)+2,3) or len(set(names))!=len(names)):
        raise ValueError("Wrong method or label roster")
    keep = np.ones((n+1,n))
    keep[1:] -= np.eye(n)
    scores = score(OB,counts,weights,keep)
    competitor = names.index(OF)
    for panel in ("control","recovery"):
        use = [len(names)+OURS.index(k) if panel=="control" and k in OURS else i
               for i,k in enumerate(names)]
        idx = use[names.index(OH)]
        projected = scores[:,use]
        _,ranks,best = events(projected)
        focal = names.index(OH)
        for i,label in enumerate(labels):
            a,b = [family_f1(counts[i,j]) for j in (idx,competitor)]
            diff = scores[:,idx,2]-scores[:,competitor,2]
            yield dict(panel=panel,label=label,index=i,weight=weights[i],family_f1=float(a),
                       of_family_f1=float(b),winner="tie" if a==b else ("oh" if a>b else "of"),
                       full=scores[0,idx,2],of_full=scores[0,competitor,2],full_delta=diff[0],
                       omit=scores[i+1,idx,2],of_omit=scores[i+1,competitor,2],
                       omit_delta=diff[i+1],shift=diff[i+1]-diff[0],
                       rank_omit=ranks[i+1,focal],rank_of_omit=ranks[i+1,competitor],
                       top_omit=",".join(k for k,t in zip(names,best[i+1],strict=True) if t))


def run():
    units = records("R668_units",endpoint=OB)
    names = sorted({v["configuration"] for v in units})
    counts,w = frame(OB,units,records("R694b_units",endpoint=OB),names)
    roster = sorted(records("R732_roster"),key=lambda r:int(r["index"]))
    if len(names)!=10 or len(roster)!=70 or len(w)!=70:
        raise ValueError("Missing history")
    for i,r in enumerate(roster):
        n = int(r["n"])
        check(i,r["index"],"index")
        check(n*(n-1)//2,counts[i,0,0]+counts[i,0,2],"pairs")
        check(1/(n-1),w[i],"weight")
    entries = list(analysis(names,counts,w,[r["label"] for r in roster]))
    for panel,previous in (("control","R002"),("recovery","R135")):
        data = [q for q in entries if q["panel"]==panel]
        for method,key in ((OH,"full"),(OF,"of_full")):
            row, = records("R273b_points",panel=previous,method=method,endpoint=OB)
            check(data[0][key],row["f1"],key)
        if panel=="recovery":
            prior, = records("R695_deletions",configuration=OH,other=OF,metric="mean_F1",omitted_from=OB)
            # One of five scores changes per deletion.
            estimate = np.array([float(prior["delta"])+q["shift"]/5 for q in data])
            check(estimate.min(),prior["low"],"min deletion")
            check(estimate.max(),prior["high"],"max deletion")
        print(panel,{k:sum(r["winner"]==k for r in data) for k in ("oh","of","tie")},
              "minimum",min((r["omit_delta"],r["label"]) for r in data),
              "non-wins",sum(r["omit_delta"]<=0 for r in data),
              "rank",max(r["rank_omit"] for r in data))
    table(HERE/"R733_omissions.tsv",entries)


if __name__=="__main__":
    run()
