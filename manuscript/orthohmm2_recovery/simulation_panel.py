"""S9. Original post-lock simulation comparison, excluding all later perturbations."""
from pathlib import Path
from statistics import mean
import sys

from plates import (COLORS,INK,NEUTRAL,OFP,OFS,PAPER,PHY,RULE,SEQ,SUB,
                    dot,equal,index,line,panel,plate,rect,rows,save,text)
from expansion import signed


NAMES = {
    "baseline":"Baseline","turnover":"High turnover","divergent":"High divergence",
    "divergent_turnover":"Both high","missing20":"20% missing",
    "uneven_taxa":"Uneven sampling","taxon_count_control":"Taxon count control",
    "all":"Mean"
}
PANELS = [("final","Zombi_70",list(NAMES),10),("additional_large","Zombi_10",
           ["baseline","turnover","all"],5)]


def compare():
    verified = rows("R716b_counts")
    delta = index(rows("R654_contrasts",arm="recovery",metric="f1"),"panel","mode","condition")
    paired = index(rows("R719_contrasts",tier="post_lock"),"study","mode","setting")
    data = {}
    if len(index(verified,"phase","seed","condition","mode","arm"))!=480:
        raise ValueError("Wrong experiment count")
    for mode in ("seq","phy"):
        for phase,label,keys,n in PANELS:
            for cond in keys:
                r = delta[phase,mode,cond]
                p = paired[label,mode,cond]
                values = [v for v in verified if v["phase"]==phase and v["mode"]==mode and
                          (cond=="all" or v["condition"]==cond)]
                if len(values)!=3*n*(len(keys)-1 if cond=="all" else 1):
                    raise ValueError("Not all arms present")
                base,new,other = [mean(100*float(v["f1"]) for v in values if v["arm"]==arm)
                                  for arm in ("original","recovery","orthofinder")]
                equal([base,new,new-base],
                      [100*float(p["f1_"+k]) for k in ("control","recovery","delta")])
                equal([new,other,new-other],[100*float(r[k]) for k in ("OrthoHMM2","OrthoFinder3","delta")])
                first = (new-base,100*float(p["f1_low"]),100*float(p["f1_high"]))
                second = (new-other,100*float(r["low"]),100*float(r["high"]))
                data[mode,phase,cond] = [base,new,other],first,second
    return data


def draw(fig,top,mode,data):
    phy = mode=="phy"
    name,peer = (PHY,OFP) if phy else (SEQ,OFS)
    panel(fig,4,top+10,"A" if phy else "B",name+" and "+peer+": recovery differences in percentage points")
    text(fig,154,top+28,"Mean pair F1 (%)",9,True,"center")
    line(fig,94,top+36,221,top+36)
    for x,k in [(105,"Control"),(150,"Recovery"),(199,"OrthoFinder")]:
        text(fig,x,top+46,k,8.2,True,"center")
    for i,(lo,hi,ticks,description) in enumerate([(-2,14,(0,4,8,12),"Recovery vs. control"),
                                                (-11,5,(-10,-5,0,5),"Recovery vs. OrthoFinder")]):
        left = 236+i*135
        text(fig,left+59,top+28,description,8.8,True,"center")
        def X(v):
            if v<lo or v>hi:
                raise ValueError("Clipped interval")
            return left+88*(v-lo)/(hi-lo)
        for t in ticks:
            text(fig,X(t),top+46,str(t).replace("-","\N{MINUS SIGN}"),8.4,False,"center",SUB)
            line(fig,X(t),top+54,X(t),top+255,NEUTRAL if t==0 else RULE,.7 if t==0 else .45)
        for j,(phase,_,conditions,_) in enumerate(PANELS):
            y = top+(65 if not j else 201)
            if not i:
                text(fig,4,y,"Main series" if not j else "16 species",9,True)
            for z,condition in enumerate(conditions):
                center = y+14.4*(z+1)
                levels,d1,d2 = data[mode,phase,condition]
                summary = condition=="all"
                if not i:
                    if summary:
                        rect(fig,2,center-7,496,14,PAPER)
                    text(fig,4,center,NAMES[condition],8.6,summary)
                    for x,v in zip((105,150,199),levels):
                        text(fig,x,center,f"{v:.2f}",8.6,summary,"center")
                v,l,h = d2 if i else d1
                line(fig,X(l),center,X(h),center,INK,.9)
                dot(fig,X(v),center,COLORS[name],5.4)
                text(fig,left+124,center,signed(v,2),8.5,summary,"right")
    for pos in (54,189,255):
        line(fig,4,top+pos,496,top+pos,NEUTRAL)


if __name__=="__main__":
    values = compare()
    figure = plate(530)
    draw(figure,0,"phy",values)
    draw(figure,266,"seq",values)
    save(figure,Path(sys.argv[1]),"Figure_S9")
