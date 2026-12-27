"""Figure 3. Full software key, endpoint scores, all observations and non-dominated sets."""
import argparse
from pathlib import Path

import numpy as np
from matplotlib.ticker import FormatStrFormatter

from plates import (Panel,COLORS,INK,NEUTRAL,PHY,SEQ,SUB,PAPER,LABELS,
                    plate,panel,line,rect,dot,text,save,axes)


# The points are always at the measured coordinates. Label offsets are in points.
VIEW = (
    (0,"OrthoBench",(12,89),(30,102),[20,40,60,80],[40,60,80,100]),
    (1,"VGNC",(89.5,100.5),(0,106),[90,93,96,99],[0,25,50,75,100]),
    (1,"VGNC detail",(90,99),(97.92,100.13),[91,93,95,97,99],[98,98.5,99,99.5,100]),
    (2,"SwissTrees",(54,91),(52,101),[60,70,80,90],[60,70,80,90,100]),
    (3,"TreeFam-A",(44,94),(58,101),[50,60,70,80,90],[60,70,80,90,100]),
    (4,"Three Kingdoms",(73,101.4),(98.87,100.23),[75,80,85,90,95,100],[99,99.25,99.5,99.75,100]),
)


def matrix(fig,top,letter,data,compact):
    panel(fig,5,top+6,letter,"F1 by benchmark (%)")
    text(fig,494,top+6,"Bold values and rings mark the precision-recall frontier",8.3,False,"right",SUB)
    for j,label in enumerate(LABELS):
        text(fig,154+j*75,top+26,label,8.9,True,"center")
    line(fig,5,top+34,495,top+34)
    dy = 12.85 if compact else 14.7
    for i,m in enumerate(data.names):
        y = top+43+dy*i
        if m in (SEQ,PHY):
            rect(fig,3,y-dy/2+.2,494,dy-.4,PAPER)
        text(fig,15,y,str(i+1),8.1,False,"right",SUB)
        dot(fig,23,y,COLORS[m],5.5)
        text(fig,31,y,m,8.9)
        for j in range(5):
            front = data.front[i,j]
            text(fig,154+j*75,y,f"{data.f[i,j]:.2f}",9,bool(front),"center",INK if front else SUB)


def staircase(data,j):
    front = np.column_stack((data.r[data.front[:,j],j],data.p[data.front[:,j],j]))
    return np.unique(front,axis=0)


def labels(ax,numbers,xy,prio,view,wide=False):
    # Find clear space close to each point without ever changing the data.
    xmin,xmax = ax.get_xlim()
    ymin,ymax = ax.get_ylim()
    w,h = ax.get_position().size*ax.figure.get_size_inches()*72
    locations = (xy-[xmin,ymin])*[w/(xmax-xmin),h/(ymax-ymin)]
    inside = (locations>=0).all(axis=1)&(locations<=[w,h]).all(axis=1)
    bounds = []
    path = locations[prio]
    path = path[path[:,0].argsort()]
    steps = []
    for x,y in path:
        if steps:
            steps.append((steps[-1][0],y))
        steps.append((x,y))
    def overlap(pos,margin=0.):
        a,b,c,d = pos
        if a<1 or b<1 or c>w-1 or d>h-1:
            return True
        for x,y in locations[inside]:
            if a-4.6<x<c+4.6 and b-4.6<y<d+4.6:
                return True
        for x,y,z,t in bounds:
            if a-1.5<z and c+1.5>x and b-1.4<t and d+1.4>y:
                return True
        for (x,y),(z,t) in zip(steps,steps[1:]):
            if a-margin<=max(x,z) and c+margin>=min(x,z) and b-margin<=max(y,t) and d+margin>=min(y,t):
                return True
        return False
    for i in numbers:
        if not inside[i]:
            raise ValueError("Invisible method")
        x,y = locations[i]
        # Direct small off-axis keys to the correct peak in each dense cluster.
        offsets = {} if wide else {
            0:{1:(-9,0),5:(0,-10),9:(0,-11)},
            3:{0:(9,0),1:(-6,-5.5),2:(0,10),3:(-1,9),4:(0,-10),6:(-9,0),8:(-8,-3)},
            4:{2:(1,9.5),7:(-2,-9),3:(0,10),1:(0,10),4:(-9,-3)},
            5:{1:(9,-1),3:(0,9),4:(-12,0),5:(-8,0),8:(0,9),9:(-12,0)},
        }.get(view,{})
        for radius in (9.5,11,13,16,19,22,26):
            found = False
            for theta in (0,180,90,270,45,135,225,315,30,150,210,330,60,120,240,300):
                sign = np.deg2rad(theta)
                dx,dy = radius*np.cos(sign),radius*np.sin(sign)
                a,b = x+dx,y+dy
                half = 4.7 if i==9 else 2.45
                box = (a-half,b-3.55,a+half,b+3.55)
                if not overlap(box,1.6):
                    bounds.append(box)
                    found = True
                    break
            if found:
                break
        if i in offsets:
            dx,dy = offsets[i]
            radius = 0
            found = True
        if not found:
            raise ValueError(("Label requires hand placement",i))
        leader = None
        if radius>11:
            leader = dict(arrowstyle="-",shrinkA=0,shrinkB=4.4,color=NEUTRAL,lw=.5)
        ax.annotate(str(i+1),xy[i],xytext=(dx,dy),textcoords="offset points",
                    fontsize=7.7,color=INK,ha="center",va="center",arrowprops=leader,zorder=8)


def graph(fig,x,y,w,h,letter,view,data):
    j,name,xlim,ylim,xticks,yticks = VIEW[view]
    panel(fig,x-2,y+5,letter,name)
    ax = axes(fig,x,y+22,w,h-51)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xticks(xticks)
    ax.set_yticks(yticks)
    if view==2:
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    elif view==5:
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_xlabel("Recall (%)",labelpad=2)
    ax.set_ylabel("Precision (%)",labelpad=1)
    ax.tick_params(labelsize=7.9,pad=2)
    line_ = staircase(data,j)
    ax.step(*line_.T,where="pre",lw=1,c=INK,zorder=1)
    xy = np.column_stack([data.r[:,j],data.p[:,j]])
    keep = np.flatnonzero((xy[:,1]>=ylim[0])&(xy[:,1]<=ylim[1]))
    if len(keep)!=(7 if view==2 else 10):
        raise ValueError("Incorrect visibility")
    points = data.front[:,j]
    for i in keep:
        a,b = xy[i]
        if points[i]:
            ax.plot(a,b,"o",ms=7.4,mew=.7,mec=INK,mfc="white",zorder=3)
        ax.plot(a,b,"o",ms=4.65,mew=.4,mec=INK,mfc=COLORS[data.names[i]],zorder=4)
    if view==1:
        # Seven high-precision points are redrawn and identified separately in D.
        drawn = np.flatnonzero(xy[:,1]<98)
        ax.text(.04,.74,"7 configurations at\n98-100% precision",va="center",ha="left",fontsize=8,
                color=SUB,transform=ax.transAxes)
    else:
        drawn = keep
    if view==5 and w<150:
        # Four observations fall into two unresolved pairs at this scale.
        groups = ((2,7),(0,6))
        for first,second in groups:
            if (xy[first,1]!=100 or xy[second,1]!=100 or
                    abs(xy[first,0]-xy[second,0])>.55):
                raise ValueError("Unexpected overlap: revise the detail")
            ax.annotate(f"{first+1}, {second+1}",xy[first],xytext=(0,9),
                        textcoords="offset points",ha="center",va="center",fontsize=7.7)
        drawn = [i for i in drawn if i not in (0,2,6,7)]
        text(fig,x+8,y+62,"Recall at P = 100%",7.9,True)
        line(fig,x+8,y+68,x+94,y+68)
        for row,i in enumerate((2,7,0,6)):
            dot(fig,x+12,y+76+11.4*row,COLORS[data.names[i]],4.5)
            text(fig,x+25,y+76+11.4*row,str(i+1),8,False,"right")
            text(fig,x+66,y+76+11.4*row,f"{xy[i,0]:.2f}%",8,False,"right")
    labels(ax,drawn,xy,points,view,w>=150)


def figure3(folder,data,layout="table",proof=False):
    fig = plate(544)
    if layout=="columns":
        matrix(fig,6,"A",data,True)
        for k in range(6):
            graph(fig,46+250*(k%2),176+(k//2)*122,195,121,"BCDEFG"[k],k,data)
    elif layout in ("table","plots"):
        first = layout=="table"
        matrix(fig,6 if first else 354,"A" if first else "G",data,False)
        for k,letter in enumerate("BCDEFG" if first else "ABCDEF"):
            graph(fig,(36,201,378)[k%3],(195 if first else 6)+(k//3)*173,
                  (119,119,115)[k%3],171,letter,k,data)
    else:
        raise ValueError(layout)
    save(fig,folder,"Figure_3"+("_"+layout if proof else ""),proof)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out",type=Path)
    parser.add_argument("--proofs",action="store_true")
    args = parser.parse_args()
    panel_data = Panel()
    if args.proofs:
        for choice in ("table","plots","columns"):
            figure3(args.out/"drafts",panel_data,choice,True)
    else:
        figure3(args.out,panel_data)
