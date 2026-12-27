"""S5. Original families, expanded candidates, emitted products and optional recovery."""
import argparse
from pathlib import Path

from plates import (COLORS,INK,LABELS,NEUTRAL,PAPER,PHY,RULE,SEQ,SUB,
                    dot,equal,index,line,one,panel,plate,rect,rows,save,text)


ENDPOINTS = (*LABELS,"YGOB")
ORDER = ("seq","expanded_closure","seq_recovery","original_phy","expanded_phy","phy_recovery")
CONTRASTS = ("expansion","recovery_phy","recovery_seq")
TERMS = ("root_filter","family","guide","satellite")


def inputs():
    cells = index(rows("R662_cells"),"cell","endpoint")
    effects = index(rows("R757_effects",metric="f1"),"endpoint")
    scores = index(rows("R756_scores"),"endpoint","cell","layer")
    ci = index(rows("R759_intervals",metric="f1"),"endpoint","contrast")
    points,parts,limits = {},{},{}
    for ep in ENDPOINTS:
        f = [100*float(cells[k,ep]["f1"]) for k in ORDER]
        points[ep] = f
        s,_,r,a,b,h = f
        changes = (b-a,h-b,r-s)
        values = effects[ep,]
        def raw(key,layer="root_only"):
            return 100*float(scores[ep,key,layer]["f1"])
        z,x,y,w = [raw(k) for k in ("original_phy","original_expanded_guide","expanded_original_guide","expanded_phy")]
        equal([raw(k,"delivered") for k in ("original_phy","expanded_phy")],[a,b])
        d = [z-a,(y-z+w-x)/2,(x-z+w-y)/2,b-w]
        equal([*d,sum(d)],[100*float(values[k]) for k in (*TERMS,"joint")])
        equal(sum(d),changes[0])
        parts[ep] = [*d,changes[0]]
        for k,v in zip(CONTRASTS,changes):
            if ep in ("VGNC","TreeFam-A"):
                if (ep,k) in ci:
                    raise ValueError("Unavailable family interval")
                lo,hi = None,None
            else:
                t = ci[ep,k]
                equal(v,100*float(t["delta"]))
                lo,hi = (100*float(t[key]) for key in ("low_adjusted","high_adjusted"))
                if not (-3<lo<=v<=hi<14) or t["draws"]!="100000" or t["contrasts"]!="48":
                    raise ValueError("Wrong interval")
            limits[ep,k] = v,lo,hi
    return points,parts,limits


def signed(v,digits):
    if round(v,digits)==0:
        return f"{0:.{digits}f}"
    return f"{v:+.{digits}f}".replace("-","\N{MINUS SIGN}")


def background(fig,top,initial):
    line(fig,4,top+initial-9,496,top+initial-9,NEUTRAL)
    for j,label in enumerate(ENDPOINTS):
        y = top+initial+16*j
        if j%2:
            rect(fig,2,y-8,496,16,PAPER)
        text(fig,4,y,label,8.7)
    line(fig,4,top+initial+89,496,top+initial+89,NEUTRAL)


def baseline(fig,top,letter,points):
    panel(fig,4,top+9,letter,"F1 (%) before and after reconciliation and recovery")
    for x,m in [(185,"Group membership"),(394,"Reconciliation")]:
        text(fig,x,top+29,m,9.5,True,"center")
        line(fig,x-99,top+39,x+99,top+39)
    for i,t in enumerate(("Original","Provisional","Recovered","Original","Expanded","Recovered")):
        x = 116+i*69
        text(fig,x,top+49,t,8.6,True,"center")
    background(fig,top,69)
    line(fig,288,top+39,288,top+158,RULE)
    for j,label in enumerate(ENDPOINTS):
        for i,v in enumerate(points[label]):
            text(fig,116+i*69,top+69+16*j,f"{v:.2f}",9,i in (2,5),"center")


def terms(fig,top,letter,parts):
    panel(fig,4,top+10,letter,"Contributions to the F1 change from family expansion (percentage points)")
    titles = ("Root filter","Family set","Species tree","Detachment","Net change")
    for i,s in enumerate(titles):
        text(fig,127+81*i,top+32,s,8.8,True,"center")
    background(fig,top,52)
    for j,label in enumerate(ENDPOINTS):
        for i,v in enumerate(parts[label]):
            text(fig,127+81*i,top+52+16*j,signed(v,3),8.9,i==4,"center")


def intervals(fig,top,letter,limits):
    panel(fig,4,top+9,letter,"Change in F1 with adjusted intervals (percentage points)")
    for i,h in enumerate(("Expansion, Phy","Recovery, Phy","Recovery, Seq")):
        x = 94+136*i
        text(fig,x+56,top+30,h,9.5,True,"center")
        def X(v):
            return x+5.35*(v+3)
        line(fig,x,top+54,X(14),top+54,NEUTRAL)
        for z in (-3,0,4,8,12):
            text(fig,X(z),top+44,signed(z,0).lstrip("+"),8.1,False,"center",SUB)
            line(fig,X(z),top+52,X(z),top+161,NEUTRAL if not z else RULE,.7 if not z else .45)
        for j,label in enumerate(ENDPOINTS):
            y = top+65+17*j
            if not i:
                text(fig,4,y,label,8.8)
                if j%2:
                    rect(fig,2,y-8.5,496,17,PAPER)
            v,lo,hi = limits[label,CONTRASTS[i]]
            if lo is not None:
                line(fig,X(lo),y,X(hi),y,INK,1)
            dot(fig,X(v),y,COLORS[SEQ if i==2 else PHY],5.3)
            text(fig,x+128,y,signed(v,2),8.6,False,"right")


def render(folder,order="abc",proof=False):
    fig = plate(512)
    points,parts,limits = inputs()
    top = 0
    for letter,key in zip("ABC",order):
        draw,data,height = {"a":(baseline,points,173),"b":(terms,parts,155),
                            "c":(intervals,limits,181)}[key]
        draw(fig,top,letter,data)
        top += height
    save(fig,folder,"Figure_S5"+("_"+order if proof else ""),proof)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder",type=Path)
    p.add_argument("--proofs",action="store_true")
    args = p.parse_args()
    if args.proofs:
        for trial in ("cab","acb","abc"):
            render(args.folder,trial,True)
    render(args.folder)
