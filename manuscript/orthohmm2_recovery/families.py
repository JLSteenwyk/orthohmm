"""Family influence (S3) and matching the reported products (S4)."""
from pathlib import Path
import sys

import numpy as np
from plates import LABELS,OFP,OFS,PHY,SEQ,Panel,equal,index,one,rows,save
import build_iris_supplement as reviewed


def robustness(out):
    source = index(rows("R669_deltas",endpoint="OrthoBench",configuration=PHY,other=OFP),"metric")
    contrasts = []
    for k in ("f1","precision","recall"):
        r = source[k,]
        contrasts.append(dict(metric=k.capitalize(),delta=100*float(r["delta"]),
                              lower=100*float(r["low"]),upper=100*float(r["high"])))
    fam = []
    for r in rows("R733_omissions",panel="recovery"):
        equal(float(r["full_delta"])*100,contrasts[0]["delta"])
        d = float(r["family_f1"])-float(r["of_family_f1"])
        if r["winner"]!={1:"oh",-1:"of",0:"tie"}[np.sign(d)]:
            raise ValueError("Incorrect precedence")
        equal(float(r["omit_delta"]),float(r["omit"])-float(r["of_omit"]))
        fam.append(dict(family=r["label"],delta=100*d,without=100*float(r["omit_delta"])))
    if (len(fam)!=70 or min(fam,key=lambda r:r["without"])["family"]!="RefOG025"
            or not all(0<r["without"]<3.4 and -53<r["delta"]<88 for r in fam)):
        raise ValueError("Omission check failed")
    fig = reviewed.robustness(dict(intervals=contrasts,families=fam))
    # The control version's narrow scale would hide several restored estimates.
    ax = fig.axes[-1]
    ax.set_ylim(-.35,3.5)
    ax.set_yticks([0,1,2,3])
    for annotation in ax.texts:
        if annotation.get_text().startswith("Without RefOG025"):
            annotation.set_position((17,9))
    for a in fig.axes:
        for obj in a.lines:
            obj.set_linewidth(min(obj.get_linewidth(),1))
    save(fig,out,"Figure_S3")


def modes(out,data):
    obs = one("R732_events",label="Family0022538")
    case,_ = reviewed.workflow.family()
    if (case["family"]!=obs["label"] or obs["evidence"]!="two_speciations"
            or (obs["sequence_cross"],obs["between"])!=("4","2")):
        raise ValueError("Different example")
    modes = []
    for seq,phy in [(SEQ,PHY),(OFS,OFP)]:
        for j,label in enumerate(LABELS):
            a,b = [data.f[data.names.index(k),j] for k in (seq,phy)]
            modes.append(dict(tool=seq.rsplit("-",1)[0],benchmark=label,
                              sequence=a/100,phylogeny=b/100,delta=b-a))
    fig = reviewed.modes(dict(modes=modes))
    for a in fig.axes:
        for obj in a.lines:
            obj.set_linewidth(min(obj.get_linewidth(),1))
        if len(a.get_yticks())==3 and any(t.get_text() for t in a.get_yticklabels()):
            a.set_yticks([0,.5,1],["0","50","100"])
    for obj in fig.texts:
        if obj.get_text()=="F1 by inference mode":
            obj.set_text("F1 by inference mode (%)")
    save(fig,out,"Figure_S4")


if __name__=="__main__":
    folder = Path(sys.argv[1])
    robustness(folder)
    modes(folder,Panel())
