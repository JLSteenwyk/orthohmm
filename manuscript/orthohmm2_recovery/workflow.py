"""Figure 1: preserve the reviewed examples, add the missing-taxon pass to panel B."""
from pathlib import Path
import sys
from matplotlib.patches import FancyArrowPatch

from plates import (HERE,HMM,SUB,RULE,NEUTRAL,axes,dot,line,
                    panel,plate,save,text)
sys.path.insert(0,str(HERE.parent/"orthohmm2_nar_20261220"))
import figure1 as reviewed


def arrow(fig,x,xend,y):
    fig.add_artist(FancyArrowPatch((x/72,fig.get_size_inches()[1]-y/72),
                   (xend/72,fig.get_size_inches()[1]-y/72),transform=fig.dpi_scale_trans,
                   arrowstyle="-|>",mutation_scale=9,lw=.85,color=NEUTRAL))


def example(fig,top):
    # This is the same taxon order as panel Aiii. The example is schematic.
    line(fig,5,top,495,top,RULE,.55)
    text(fig,5,top+13,"Optional family recovery in both modes",10,True)
    text(fig,495,top+13,"Example from Aiii",8.6,False,"right",SUB)
    text(fig,5,top+45,"Family 1",8.7)
    text(fig,5,top+62,"Family 2",8.7)
    for i,taxon in enumerate("XZYW"):
        x = 62+19*i
        text(fig,x,top+30,taxon,8.7,True,"center")
        for j in (0,1):
            present = i//2==j
            dot(fig,x,top+45+17*j,HMM if present else "white",6,
                HMM if present else NEUTRAL,.75)
    text(fig,64,top+81,"Open circles: missing taxa",8.4,False,"center",SUB)
    arrow(fig,134,157,top+53)
    text(fig,237,top+34,"Second HMM search",9.8,True,"center")
    text(fig,237,top+51,"Query missing taxa using up to",8.9,False,"center")
    text(fig,237,top+63,"three proteins per family",8.9,False,"center")
    arrow(fig,312,340,top+53)
    text(fig,421,top+34,"Supported family join",9.8,True,"center")
    for i,g in enumerate(("X1","Z1","Y1","W1")):
        dot(fig,364+33*i,top+53,HMM,6)
        text(fig,370+33*i,top+53,g,8.8)
    line(fig,355,top+64,483,top+64,HMM,.9)
    for x in (355,483):
        line(fig,x,top+60,x,top+64,HMM,.9)
    text(fig,419,top+81,"Four additional pairs",8.6,False,"center",SUB)


def draw(out):
    fig = plate(349)
    panel(fig,5,10,"A","Challenges in orthology inference")
    ax = axes(fig,0,0,500,150)
    ax.set(xlim=(0,500),ylim=(150,0))
    ax.set_axis_off()
    ax.text(417,10,"D: duplication     S: speciation",va="center",ha="right",fontsize=8.5,color=SUB)
    reviewed.challenges(ax)
    for stroke in ax.lines:
        stroke.set_linewidth(min(1,stroke.get_linewidth()))
    panel(fig,5,160,"B","Shared homology search and two inference paths")
    ax = axes(fig,0,150,500,100)
    ax.set(xlim=(0,500),ylim=(100,0))
    ax.set_axis_off()
    reviewed.workflow._search(ax)
    # Thick sequence strips are filled bands, not hairline paths in the master.
    for obj in list(ax.lines):
        if obj.get_linewidth()<=1:
            continue
        x,y = obj.get_data()
        ax.fill_between(x,y-2.3,y+2.3,fc=obj.get_color(),lw=0,zorder=obj.get_zorder())
        obj.remove()
    for label in ax.texts:
        if label.get_text()=="Report sequence-based groups":
            label.set_text("Infer groups from sequences")
    example(fig,253)
    save(fig,out,"Figure_1")


if __name__=="__main__":
    draw(Path(sys.argv[1]))
