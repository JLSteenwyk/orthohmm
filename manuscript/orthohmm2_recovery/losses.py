"""S8. Evidence is not a sequence of nested predictions. Counts are not official recall."""
import argparse
from pathlib import Path

from plates import (COLORS,INK,LABELS,NEUTRAL,OFP,PAPER,PHY,RULE,SUB,Panel,
                    dot,equal,index,line,panel,plate,rect,rows,save,text)
from expansion import signed


STAGES = (
    ("search","present","Input"),
    ("search","significant","Direct HMM hit"),
    ("edge","connected","Connected by a path"),
    ("control","initial","First clustering"),
    ("control","pre_refine","Before refinement"),
    ("control","seq","Sequence group"),
    ("control","candidate","Expanded candidate"),
    ("control","final","Phy control"),
    ("recovery","phy_recovery","Phy with recovery"),
)
ORIGIN = {
    "candidate":("Same candidate",("membership","root_split","duplication")),
    "earlier_partition":("Earlier group only",("copy_or_refinement","transient_cluster")),
    "connected":("Graph path only",("different_leiden",)),
    "significant":("Hit without path",("discarded_edge",)),
    "unscored_passing":("Unscored, passes",("missed_candidate_passes_hmm",)),
    "weak":("Insufficient score",("insufficient_direct_score",)),
    "ineligible":("Ineligible",("not_in_input","within_species")),
}


def ledger():
    data = Panel()
    stages = index(rows("R649_stages"),"endpoint","block","stage")
    misses = index(rows("R644c_origins"),"endpoint","reason")
    gap = index(rows("R730_paths"),"endpoint","scope")
    counts,origins,mass = {},{},{}
    for j,b in enumerate(LABELS):
        counts[b] = [int(stages[b,t,k]["supported"]) for t,k,_ in STAGES]
        base,after = counts[b][-2:]
        gains = stages[b,"recovery","phy_recovery"]
        point = data.r[data.names.index(PHY),j]-data.r[data.names.index(OFP),j]
        sums = [0,0]
        for k,(_,keys) in ORIGIN.items():
            cases = [misses[b,t] for t in keys]
            m = sum(int(r["misses"]) for r in cases)
            g = sum(int(r["recovered"]) for r in cases)
            pieces = gap[b,k]
            called = int(pieces["both"])+int(pieces["oh_only"])
            equal([m,g],[called+int(pieces["of_only"])+int(pieces["neither"]),called])
            origins[b,k] = (g,m)
            sums[0]+=g
            sums[1]+=m
        gained,missed = sums
        lost = int(gains["lost"])
        equal([gained,missed,base+gained-lost],[int(gains["gained"]),counts[b][0]-base,after])
        origins[b,"total"] = (gained,missed)
        origins[b,"loss"] = lost
        for k in ("control_hit",*ORIGIN,"total"):
            v = gap[b,k]
            u = 100*(float(v["oh_only_mass"])-float(v["of_only_mass"]))
            equal(u,100*float(v["vs_of"]))
            mass[b,k] = u
        equal(mass[b,"ineligible"],0)
        equal(sum(mass[b,k] for k in ("control_hit",*ORIGIN)),mass[b,"total"])
        # QfO reports smoothed recall rounded to eight decimals.
        if abs(point-mass[b,"total"])>1.1e-6:
            raise ValueError("Recall scale mismatch")
    return counts,origins,mass


def header(fig,top,name,letter,n,dy):
    panel(fig,4,top+10,letter,name)
    for i,label in enumerate(LABELS):
        text(fig,136+80*i,top+29,label,8.7,True,"center")
    line(fig,4,top+39,496,top+39,NEUTRAL)
    bottom = top+39+n*dy
    line(fig,4,bottom,496,bottom,NEUTRAL)
    for j in range(1,n,2):
        rect(fig,2,top+39+j*dy,496,dy,PAPER)


def support(fig,top,counts,letter,design):
    header(fig,top,"Reference pairs with evidence at each stage",letter,len(STAGES),14)
    for j,(_,_,stage) in enumerate(STAGES):
        y = top+46+14*j
        text(fig,4,y,stage,8.6,j==8)
        for i,b in enumerate(LABELS):
            x = 102+80*i
            a = counts[b][j]
            z = x+32*a/counts[b][0]
            if design!="plain":
                line(fig,x,y,x+32,y,RULE)
                if design=="bars":
                    rect(fig,x,y-1,z-x,2,NEUTRAL)
                else:
                    dot(fig,z,y,COLORS[PHY] if j in (7,8) else NEUTRAL,3.8)
            right = x+68 if design!="plain" else x+48
            text(fig,right,y,f"{a:,}",8.5,j==8,"right")


def recover(fig,top,origins,letter):
    header(fig,top,"True positives restored / pairs missed by the Phy control",letter,9,14)
    for j,k in enumerate((*ORIGIN,"total","loss")):
        y = top+46+14*j
        title = {"total":"All misses","loss":"New losses"}.get(k)
        text(fig,4,y,title or ORIGIN[k][0],8.6,k=="total")
        for i,b in enumerate(LABELS):
            x = 136+80*i
            if k=="loss":
                text(fig,x,y,str(origins[b,k]),8.5,False,"center")
            else:
                g,m = origins[b,k]
                text(fig,x,y,f"{g:,} / {m:,}" if m else "None",8.6,k=="total","center")
    line(fig,4,top+137,496,top+137)


def remaining(fig,top,mass,letter,design):
    header(fig,top,"Recall difference: OrthoHMM2-Phy with recovery minus OrthoFinder-Phy (points)",
           letter,8,17)
    for j,k in enumerate(("control_hit",*list(ORIGIN)[:-1],"total")):
        y = top+47.5+17*j
        title = {"control_hit":"Called in control","total":"All pairs"}.get(k)
        text(fig,4,y,title or ORIGIN[k][0],8.5,k=="total")
        for i,b in enumerate(LABELS):
            zero = 125+80*i
            v = mass[b,k]
            if design!="plain":
                # One point horizontally for each percentage point of recall mass.
                line(fig,zero,y-8,zero,y+8,NEUTRAL,.55)
                if v:
                    rect(fig,zero+min(0,v),y-2,abs(v),4,COLORS[OFP if v<0 else PHY])
            xx = zero+45 if design!="plain" else zero+25
            text(fig,xx,y,signed(v,3),8.5,k=="total","right")
    line(fig,4,top+158,496,top+158)


def render(out,data,design="dots",proof=False):
    fig = plate(537)
    support(fig,0,data[0],"A",design)
    recover(fig,176,data[1],"B")
    remaining(fig,353,data[2],"C",design)
    save(fig,out,"Figure_S8"+("_"+design if proof else ""),proof)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--proofs",action="store_true")
    args = parser.parse_args()
    data = ledger()
    if args.proofs:
        for style in ("bars","plain","dots"):
            render(args.folder,data,style,True)
    render(args.folder,data)
