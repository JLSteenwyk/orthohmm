"""Shared evidence, colors and print geometry. Coordinates are points from top left."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle
import numpy as np
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[1]/"benchmark_tools/recall_campaign"
STYLE = HERE.parent/"hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201"
sys.path.insert(0,str(STYLE))
from figure_style import (SOFTWARE_NAMES, SOFTWARE_COLORS, INK, NEUTRAL, GRID, HMM,
                          BLUE_LIGHT, GREEN, MAGENTA, ORANGE_DARK, configure)

configure()
mpl.rcParams.update({"axes.linewidth":.6,"axes.edgecolor":NEUTRAL,"font.size":9,
                     "xtick.labelsize":8,"ytick.labelsize":8,"axes.labelsize":9,
                     "lines.solid_capstyle":"butt","savefig.dpi":600,"svg.hashsalt":"OrthoHMM2"})
COLORS = {v:SOFTWARE_COLORS[k] for k,v in SOFTWARE_NAMES.items()}
LABELS = ("OrthoBench","VGNC","SwissTrees","TreeFam-A","Three Kingdoms")
PHY,SEQ = "OrthoHMM2-Phy","OrthoHMM2-Seq"
OFP,OFS = "OrthoFinder-Phy","OrthoFinder-Seq"
SUB = "#545454"
RULE = "#c5c6c8"
PAPER = "#f4f5f6"


def rows(name,**where):
    with (CAMP/(name+".tsv")).open() as f:
        return [r for r in csv.DictReader(f,delimiter="\t") if all(r[k]==str(v) for k,v in where.items())]


def index(data,*keys):
    result = {tuple(r[k] for k in keys):r for r in data}
    if len(result)!=len(data):
        raise ValueError("Repeated key: "+str(keys))
    return result


def one(name,**where):
    r, = rows(name,**where)
    return r


def equal(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=2e-12)


def frontier(x):
    return np.asarray([not np.any(np.all(x>=q,axis=1)&np.any(x>q,axis=1)) for q in x])


class Panel:
    def __init__(self):
        panel = index(rows("BENCHMARK_SUMMARY",experiment="R138"),"mode","benchmark")
        ref = index(rows("R493_methods",panel="recovery"),"configuration")
        intervals = index(rows("R695_estimates",panel="recovery",metric="mean_F1"),"configuration")
        if set(panel)!={(k,v) for k in COLORS for v in LABELS} or set(ref)!=set(intervals):
            raise ValueError("Expected 50 unique scores, ten means and conditional intervals")
        self.names = names = sorted(COLORS,key=lambda m:-sum(float(panel[m,b]["f1"]) for b in LABELS))
        def get(metric):
            return np.array([[float(panel[m,b][metric]) for b in LABELS] for m in names])
        f,r,p = (get(k) for k in ("f1","recall","precision"))
        # Older OrthoBench exports independently print P, R and F to 11 decimals.
        raw = index(rows("R827_scores",endpoint="OrthoBench"),"configuration","arm")
        for i,m in enumerate(names):
            row = raw[m,"recovery" if m in (PHY,SEQ) else "external"]
            np.testing.assert_allclose([p[i,0],r[i,0],f[i,0]],
                [float(row[k]) for k in ("precision","recall","f1")],atol=5.1e-12,rtol=0)
        equal(f[:,1:],(2*p*r/(p+r))[:,1:])
        ranks = rankdata(-f,method="average",axis=0)
        equal(ranks,get("rank"))
        self.ranks,self.average = ranks,ranks.mean(axis=1)
        self.means = 100*np.column_stack([f.mean(axis=1),
              (f[:,0]+f[:,1:4].mean(axis=1)+f[:,4])/3,f[:,:3].mean(axis=1)])
        self.front = np.column_stack([frontier(np.column_stack([r[:,i],p[:,i]])) for i in range(5)])
        self.joint = frontier(f[:,:3])
        self.f,self.r,self.p = 100*f,100*r,100*p
        self.ci = np.array([[100*float(intervals[m,][k]) for k in ("low","high")] for m in names])
        for i,m in enumerate(names):
            registered = ref[m,]
            equal(self.means[i], [100*float(registered[k]) for k in
                          ("mean_F1","dataset_balanced_F1","primary_mean_F1")])
            equal(self.average[i],float(registered["mean_rank"]))
            equal(self.means[i,0],100*float(intervals[m,]["observed"]))
            if (str(bool(self.joint[i]))!=registered["primary_joint_frontier"]
                    or any(str(bool(self.front[i,j]))!=panel[m,b]["frontier"] for j,b in enumerate(LABELS))):
                raise ValueError("Frontier mismatch")
        self.controls = {}
        for m in (PHY,SEQ):
            i = names.index(m)
            base = one("R493_methods",configuration=m,panel="control")
            old = index(rows("BENCHMARK_SUMMARY",experiment="R002",mode=m),"benchmark")
            old_f = np.array([float(old[b,]["f1"]) for b in LABELS])
            equal(float(base["mean_F1"]),old_f.mean())
            contrast = one("R695_changes",configuration=m,metric="mean_F1",other="control")
            equal(float(contrast["delta"]),f[i].mean()-old_f.mean())
            self.controls[m] = dict(f=100*old_f,mean=100*old_f.mean(),rank=float(base["mean_rank"]),
                   delta=100*float(contrast["delta"]),limits=[100*float(contrast[k]) for k in ("low","high")])


def plate(h,width=500):
    return plt.figure(figsize=(width/72,h/72))


def pos(fig,x,y):
    w,h = fig.get_size_inches()*72
    return x/w,1-y/h


def text(fig,x,y,value,size=9,bold=False,align="left",color=INK,**options):
    return fig.text(*pos(fig,x,y),value,fontsize=size,weight="bold" if bold else "normal",
                    ha=align,va="center",color=color,**options)


def panel(fig,x,y,letter,title):
    text(fig,x,y,letter,11,True)
    text(fig,x+14,y,title,10.5,True)


def line(fig,x,y,x1,y1,color=RULE,lw=.55,**kwargs):
    a,b = pos(fig,x,y)
    c,d = pos(fig,x1,y1)
    fig.add_artist(Line2D([a,c],[b,d],transform=fig.transFigure,color=color,lw=lw,**kwargs))


def rect(fig,x,y,width,height,color=PAPER):
    w,h = fig.get_size_inches()*72
    fig.add_artist(Rectangle(pos(fig,x,y+height),width/w,height/h,transform=fig.transFigure,
                             fc=color,ec="none",zorder=-3))


def dot(fig,x,y,color,diameter=5,edge=INK,lw=.45,**kw):
    fig.add_artist(Circle((x/72,fig.get_size_inches()[1]-y/72),diameter/144,
                          transform=fig.dpi_scale_trans,fc=color,ec=edge,lw=lw,zorder=3,**kw))


def axes(fig,x,y,w,h):
    width,height = fig.get_size_inches()*72
    return fig.add_axes([x/width,1-(y+h)/height,w/width,h/height])


def save(fig,folder,stem,proof=False):
    folder = Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    fig.canvas.draw()
    for obj in fig.findobj(mpl.text.Text):
        if not obj.get_visible() or not obj.get_text() or not obj.get_in_layout():
            continue
        box = obj.get_window_extent()
        if box.width and box.height and (box.x0<-.1 or box.y0<-.1 or
                       box.x1>fig.bbox.width+.1 or box.y1>fig.bbox.height+.1):
            raise ValueError(("Outside figure",obj.get_text(),box))
    fig.savefig(folder/(stem+".pdf"),metadata={"CreationDate":None,"ModDate":None})
    if not proof:
        fig.savefig(folder/(stem+".png"))
        with mpl.rc_context({"svg.fonttype":"path"}):
            fig.savefig(folder/(stem+".svg"),metadata={"Date":None})
        (folder/"editable").mkdir(exist_ok=True)
        fig.savefig(folder/"editable"/(stem+".svg"),metadata={"Date":None})
    plt.close(fig)
