"""Original 5:2 graphical abstract. Schematic networks do not depict gene trees."""
from itertools import combinations
from pathlib import Path
import sys

from matplotlib.patches import FancyArrowPatch

from plates import COLORS,HMM,NEUTRAL,PHY,SEQ,SUB,Panel,dot,line,plate,rect,save,text


def arrow(fig,x1,x2,y):
    fig.add_artist(FancyArrowPatch((x1/72,(216-y)/72),(x2/72,(216-y)/72),
                   transform=fig.dpi_scale_trans,arrowstyle="-|>",mutation_scale=12,
                   color=NEUTRAL,lw=1.0))


def groups(fig,x,joined):
    pts = [(x-48,73),(x-19,54),(x-19,92),(x+37,60),(x+37,86)]
    for a,b in combinations(range(5),2):
        if a<3<=b:
            if joined:
                line(fig,*pts[a],*pts[b],HMM,.9,linestyle=(0,(3,2)))
        else:
            line(fig,*pts[a],*pts[b],NEUTRAL,1)
    for u,v in pts:
        dot(fig,u,v,"white",10,HMM,1)
        dot(fig,u,v,HMM,5,HMM,.5)


def draw(out):
    d = Panel()
    fig = plate(216,540)
    text(fig,270,14,"OrthoHMM2: HMM-centered orthology inference",16,True,"center")
    for x,label in ((84,"Two incomplete groups"),(270,"Optional HMM search"),(456,"Six additional pairs")):
        text(fig,x,36,label,12.4,True,"center")
    groups(fig,86,False)
    arrow(fig,151,194,73)
    for j,(left,width) in enumerate([(217,109),(209,123),(226,97),(214,118)]):
        y = 55+12*j
        rect(fig,left,y-3.2,width,6.4,"#bbbfc1")
        for u in (238,281,296):
            rect(fig,u,y-3.2,9,6.4,HMM)
    arrow(fig,346,389,73)
    groups(fig,461,True)
    text(fig,84,110,"Different species",12,False,"center",SUB)
    text(fig,270,110,"Search missing taxa",12,False,"center",SUB)
    text(fig,456,110,"One group",12,False,"center",SUB)
    line(fig,7,127,533,127,NEUTRAL,.75)
    text(fig,10,144,"Mean F1, five benchmarks",12.6,True)
    text(fig,245,144,"Without recovery",12.2,True,"center")
    text(fig,445,144,"With recovery",12.2,True,"center")
    for j,m in enumerate((SEQ,PHY)):
        y = 168+j*27
        a,b = d.controls[m]["mean"],d.means[d.names.index(m),0]
        dot(fig,15,y,COLORS[m],8)
        text(fig,26,y,m,13,True)
        text(fig,245,y,f"{a:.2f}%",14,False,"center")
        arrow(fig,313,377,y)
        text(fig,445,y,f"{b:.2f}%",14,True,"center")
    save(fig,out,"graphical_abstract")


if __name__=="__main__":
    draw(Path(sys.argv[1]))
