"""Aggregate and benchmark plates and alternative print proofs on the same data."""
import argparse
from pathlib import Path

import numpy as np
from plates import (Panel, COLORS, INK, NEUTRAL, PHY, SEQ, SUB, GRID, RULE, PAPER,
                    plate, panel, line, rect, dot, text, save)


def comparison(fig,top,data,letters="AB",compact=False):
    # Five points in each rank row are the endpoints, not independent replicates.
    a,b,c,d = (101,194,234,314) if compact else (103,264,310,466)
    positions = np.arange(10)*16.3+top+28
    bottom = positions[-1]+10
    x = lambda value:a+(value-58)*(b-a)/34
    u = lambda rank:c+(rank-1)*(d-c)/9
    panel(fig,a-3,top+6,letters[0],"Mean F1 (%)")
    panel(fig,c-5,top+6,letters[1],"Mean rank")
    if not compact:
        text(fig,b+30,top+6,"Higher is better",8,False,"right",SUB)
        text(fig,495,top+6,"Lower is better",8,False,"right",SUB)
    for i,m in enumerate(data.names):
        if m in (SEQ,PHY):
            rect(fig,3,positions[i]-7.6,494,15.2,PAPER)
    for axis,ticks in ((x,(60,70,80,90)),(u,((1,4,7,10) if compact else range(1,11)))):
        for tick in ticks:
            left = axis(tick)
            line(fig,left,top+17,left,bottom,GRID,.55)
            text(fig,left,bottom+9,str(tick),8,False,"center",SUB)
    for i,m in enumerate(data.names):
        y = positions[i]
        text(fig,5,y,m,9,m in (PHY,SEQ))
        lo,hi = data.ci[i]
        line(fig,x(lo),y,x(hi),y,SUB,1)
        dot(fig,x(data.means[i,0]),y,COLORS[m],6.1)
        text(fig,b+29,y,f"{data.means[i,0]:.2f}",9,True,"right")
        # Stack coincident ranks vertically, without horizontal jitter.
        for rank,n in zip(*np.unique(data.ranks[i],return_counts=True)):
            for dy in (np.arange(n)-(n-1)/2)*4.4:
                dot(fig,u(rank),y+dy,COLORS[m],4.05,INK,.45)
        mid = u(data.average[i])
        line(fig,mid,y-6.3,mid,y+6.3,INK,1)
        text(fig,d+26,y,f"{data.average[i]:.1f}",9,True,"right")
    if compact:
        panel(fig,358,top+6,letters[2],"Weighting: mean F1 (%)")
        for j,(col,label) in enumerate(((393,"Dataset"),(467,"Primary")),1):
            text(fig,col,bottom+9,label,8,False,"center",SUB)
            for y,v in zip(positions,data.means[:,j]):
                text(fig,col,y,f"{v:.2f}",9,v in sorted(data.means[:,j])[-3:],"center")
    y = bottom+25
    line(fig,6,y,24,y,SUB,1)
    dot(fig,15,y,INK,5)
    text(fig,30,y,"Mean with conditional 95% interval",8.4)
    for x0 in (244,250,256):
        dot(fig,x0,y,"white",3.7)
    text(fig,264,y,"Individual ranks",8.4)
    line(fig,365,y-5,365,y+5,INK,1)
    text(fig,372,y,"Mean of five ranks",8.4)


def sensitivity(fig,top,data,letter):
    panel(fig,5,top+6,letter,"Sensitivity to benchmark weighting")
    text(fig,495,top+6,"Three highest means (%)",8.5,False,"right",SUB)
    for k,weighting in enumerate(("Five benchmarks","Three datasets","Primary benchmarks")):
        y = top+30+16*k
        text(fig,5,y,weighting,9)
        for order,i in enumerate(np.argsort(-data.means[:,k])[:3]):
            left = 116+130*order
            if k==0:
                text(fig,left+55,top+19,("First","Second","Third")[order],8,False,"center",SUB)
            m = data.names[i]
            dot(fig,left,y,COLORS[m],4.4)
            text(fig,left+7,y,m,8.4,m==PHY)
            text(fig,left+118,y,f"{data.means[i,k]:.2f}",8.5,m==PHY,"right")


def changes(fig,top,data,letter,wide=False):
    panel(fig,5,top+6,letter,"Family recovery")
    text(fig,495,top+6,"Change in mean F1 (percentage points)",8.5,False,"right",SUB)
    y = top+24
    headers = ((135,"Control F1"),(204,"Recovery F1"),(300,"Change [95% interval]"),
               (444,"Mean rank"))
    for pos,label in headers:
        text(fig,pos,y,label,8.5,True,"center")
    line(fig,5,y+7,495,y+7)
    for j,m in enumerate((PHY,SEQ)):
        old = data.controls[m]
        lo,hi = old["limits"]
        i = data.names.index(m)
        yy = y+19+j*19
        dot(fig,8,yy,COLORS[m])
        text(fig,15,yy,m,9)
        text(fig,135,yy,f"{old['mean']:.2f}%",9,False,"center")
        text(fig,204,yy,f"{data.means[i,0]:.2f}%",9,True,"center")
        text(fig,300,yy,f"+{old['delta']:.2f} [{lo:.2f}, {hi:.2f}]",9,False,"center")
        text(fig,444,yy,f"{old['rank']:.1f} to {data.average[i]:.1f}",9,False,"center")
    if wide:
        for k,label in enumerate(("OrthoBench","VGNC","SwissTrees","TreeFam-A","Three Kingdoms")):
            p = 125+81*k
            text(fig,p,top+92,label,8.4,True,"center")
        for j,m in enumerate((PHY,SEQ)):
            i = data.names.index(m)
            y = top+110+18*j
            text(fig,5,y,m)
            for k,v in enumerate(data.f[i]-data.controls[m]["f"]):
                text(fig,125+81*k,y,f"{v:+.2f}",9,False,"center")


def figure2(folder,data,layout="aligned",proof=False):
    fig = plate(394)
    if layout=="aligned":
        comparison(fig,5,data)
        line(fig,5,225,495,225)
        sensitivity(fig,235,data,"C")
        line(fig,5,311,495,311)
        changes(fig,319,data,"D")
    elif layout=="matrix":
        comparison(fig,6,data,"ABC",True)
        line(fig,5,231,495,231)
        changes(fig,245,data,"D",True)
    elif layout=="effect":
        changes(fig,5,data,"A")
        line(fig,5,83,495,83)
        comparison(fig,90,data,"BC")
        line(fig,5,312,495,312)
        sensitivity(fig,320,data,"D")
    else:
        raise ValueError(layout)
    save(fig,folder,"Figure_2"+("_"+layout if proof else ""),proof)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out",type=Path)
    parser.add_argument("--proofs",action="store_true")
    args = parser.parse_args()
    data = Panel()
    if args.proofs:
        for choice in ("aligned","matrix","effect"):
            figure2(args.out/"drafts",data,choice,True)
    else:
        figure2(args.out,data)
