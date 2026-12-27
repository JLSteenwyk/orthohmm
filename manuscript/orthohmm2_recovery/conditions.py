"""Conditional QfO measures (S1, S6) and the historical small comparison (S2)."""
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from plates import (COLORS,GRID,HMM,LABELS,NEUTRAL,OFP,PAPER,PHY,RULE,SEQ,STYLE,SUB,
                    Panel,dot,equal,index,line,one,panel,plate,rect,rows,save,text)

FUNCTION = ("GO","EC","FAS")


def verify(names):
    data = index(rows("R735_coverage"),"configuration")
    raw = index(rows("R734_scores"),"configuration","metric")
    by_species = index(rows("R734_species"),"configuration","proteome")
    species = sorted({s for m,s in by_species})
    if (len(raw),len(by_species),len(data),len(species))!=(30,780,10,78):
        raise ValueError("Wrong number of measurements")
    result = {}
    for m in names:
        r = data[m,]
        n,v = (np.array([int(by_species[m,s][col]) for s in species]) for col in ("proteins","covered"))
        equal([sum(n),sum(v),sum(v)/sum(n)],[984137,int(r["covered"]),float(r["coverage"])])
        q = np.percentile(v/n,[0,25,50,75,100])
        equal(q[::2],[float(r[key]) for key in ("low","median","high")])
        for k in FUNCTION:
            u = raw[m,k]
            equal([float(u["score"]),int(u["pairs"]),int(u["scored"])],
                  [float(r[k]),int(r["pairs"]),int(r[k+"_n"])])
            if (int(u["changed"]) or int(u["scored"])>int(u["population"]) or
                int(u["population"])!=(int(u["pairs"]) if k=="FAS" else int(u["scored"]))):
                raise ValueError("Changed score or wrong population")
        result[m] = dict(r,q=q)
    return result


def endpoints(out,data,cond):
    fig = plate(262)
    panel(fig,4,10,"A","Orthology F1 (%)")
    panel(fig,351,10,"B","Conditional means")
    line(fig,4,21,339,21,NEUTRAL)
    line(fig,350,21,496,21,NEUTRAL)
    text(fig,5,38,"Configuration",9.2,True)
    centers = (123,168,216,268,319,374,423,472)
    for j,(x,s) in enumerate(zip(centers,(*LABELS,*FUNCTION))):
        text(fig,x,38,s.replace(" ","\n"),8.6,True,"center",linespacing=.96)
    line(fig,345,25,345,256,NEUTRAL)
    line(fig,4,53,496,53,NEUTRAL)
    for i,m in enumerate(data.names):
        y = 64+20*i
        if m in (SEQ,PHY):
            rect(fig,2,y-9.8,496,19.6,PAPER)
        dot(fig,8,y,COLORS[m],5.4)
        text(fig,15,y,m,8.8,m in (SEQ,PHY))
        for j,x in enumerate(centers):
            if j<5:
                v = data.f[i,j]
                text(fig,x,y-1.5,f"{v:.2f}",8.7,v==np.max(data.f[:,j]),"center")
                line(fig,x-17,y+6,x+17,y+6,GRID,.7)
                line(fig,x-17,y+6,x-17+.34*v,y+6,COLORS[m],1)
            else:
                text(fig,x,y,f"{float(cond[m][FUNCTION[j-5]]):.4f}",8.6,False,"center")
    line(fig,4,255,496,255,NEUTRAL)
    save(fig,out,"Figure_S1")


def historical(out):
    import build_iris_supplement as old
    filename = STYLE/"generation_repeats.tsv"
    if sha256(filename.read_bytes()).hexdigest()!=old.source.INPUTS[filename]:
        raise ValueError("Changed bacterial data")
    fig = old.runtime({"repeats":old.source.repeats()})
    save(fig,out,"Figure_S2")


def ec(fig,top):
    panel(fig,4,top,"C","Mean EC similarity on shared and unshared pairs")
    rows_ = one("R735_overlap",configuration=OFP,metric="EC")
    x0,x1 = 122,350
    X = lambda v:x0+(v-.85)*(x1-x0)/.15
    for i in range(4):
        v = .85+.05*i
        line(fig,X(v),top+36,X(v),top+137)
        text(fig,X(v),top+26,f"{v:.2f}",8.5,False,"center")
    for name,pos in (("Mean",414),("Scored pairs",493)):
        text(fig,pos,top+26,name,8.7,True,"right")
    if rows_["changed"]!="0":
        raise ValueError("Different shared pair scores")
    equal(float(rows_["phy_common_mean"]),float(rows_["common_mean"]))
    for j,title in enumerate(("Shared","Not shared","All scored")):
        y = top+51+j*36
        text(fig,4,y,title,9.1,True)
        if j==1:
            rect(fig,2,y-18,496,36,PAPER)
        for i,m in enumerate((PHY,OFP)):
            off = y-6+12*i
            n0 = int(rows_["shared"])
            n1 = int(rows_[("phy_other" if m==PHY else "other")+"_n"])
            v0 = float(rows_["common_mean"])
            v1 = float(rows_[("phy_other" if m==PHY else "other")+"_mean"])
            v2 = (v0*n0+v1*n1)/(n0+n1)
            reference = one("R734_scores",configuration=m,metric="EC")
            equal([float(reference["raw_mean"]),int(reference["scored"])],[v2,n0+n1])
            v = (v0,v1,v2)[j]
            n = (n0,n1,n0+n1)[j]
            dot(fig,X(v),off,COLORS[m],5.3)
            text(fig,414,off,f"{v:.5f}",8.7,False,"right")
            text(fig,493,off,f"{n:,}",8.7,False,"right")
    for m,x in [(PHY,140),(OFP,258)]:
        dot(fig,x,top+152,COLORS[m],5.3)
        text(fig,x+7,top+152,m,8.8)


def coverage(out,cond):
    fig = plate(410)
    panel(fig,4,9,"A","Protein coverage (%)")
    panel(fig,244,9,"B","Cross-species pairs submitted and scored")
    text(fig,4,32,"Configuration",8.8,True)
    for x,label in zip((293,360,428,494),("Submitted","GO","EC","FAS")):
        text(fig,x,32,label,8.9,True,"right")
    X = lambda v:101+103*v
    for i in range(3):
        x = X(i/2)
        text(fig,x,32,str(i*50),8.4,False,"center")
        line(fig,x,43,x,215)
    line(fig,4,42,496,42,NEUTRAL)
    for j,m in enumerate(sorted(cond,key=lambda m:-float(cond[m]["coverage"]))):
        d = cond[m]
        y = 51+17.2*j
        if m in (PHY,SEQ):
            rect(fig,2,y-8.5,496,17,PAPER)
        text(fig,4,y,m,8.9,m in (PHY,SEQ))
        low,a,_,b,high = d["q"]
        v = float(d["coverage"])
        line(fig,X(low),y,X(high),y,SUB)
        rect(fig,X(a),y-1.5,X(b)-X(a),3,"#9b9b9b")
        dot(fig,X(v),y,COLORS[m],5.7)
        text(fig,233,y,f"{v*100:.2f}",8.6,False,"right")
        for x,key in zip((293,360,428,494),("pairs","GO_n","EC_n","FAS_n")):
            text(fig,x,y,f"{int(d[key]):,}",8.6,False,"right")
    line(fig,4,215,496,215,NEUTRAL)
    dot(fig,8,228,HMM,5.4)
    text(fig,15,228,"Overall coverage",8.7)
    line(fig,110,228,134,228,SUB)
    text(fig,139,228,"Proteome range",8.7)
    rect(fig,230,226.5,22,3,"#9b9b9b")
    text(fig,257,228,"Middle 50% of proteomes",8.7)
    ec(fig,248)
    save(fig,out,"Figure_S6")


if __name__=="__main__":
    out = Path(sys.argv[1])
    data = Panel()
    cond = verify(data.names)
    endpoints(out,data,cond)
    coverage(out,cond)
    historical(out)
