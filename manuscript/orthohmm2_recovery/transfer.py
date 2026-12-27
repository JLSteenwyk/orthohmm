"""Figure 4. A family-level example and matched contrasts, not a new ranking."""
import argparse
from math import comb
from pathlib import Path

from plates import (COLORS,HMM,INK,LABELS,NEUTRAL,OFP,PAPER,PHY,RULE,SEQ,SUB,
                    dot,equal,index,line,one,panel,plate,rect,rows,save,text)


STUDIES = (*LABELS,"YGOB","Zombi, 70 cases","Zombi, 10 cases","50 species")
METRICS = ("precision","recall","f1")
DOMAINS = ((-3,9,3),(-3,18,5),(-2,12,3))
POSITIONS = (0,26,52,78,104,148,174,200,244)


def example():
    items = index(rows("R732_examples",label="RefOG049"),"arm")
    before,after,peer = [items[k,] for k in ("control","recovery","peer")]
    event = one("R732_events",label="RefOG049")
    a,b = map(int,before["parts"].split(","))
    n = int(after["n"])
    if (a,b,n)!=(8,2,10) or event["evidence"]!="hmm_complement" or int(event["between"])!=a*b:
        raise ValueError("Not the illustrated event")
    for r,tp,fp in [(before,comb(a,2)+comb(b,2),0),(after,comb(n,2),0),(peer,comb(n,2),n)]:
        equal(list(map(int,(r["tp"],r["fp"],r["fn"]))),[tp,fp,comb(n,2)-tp])
    return a,b,[before,after,peer]


def contrast():
    table = {}
    for mode,name in (("seq",SEQ),("phy",PHY)):
        for j,label in enumerate(STUDIES):
            if j==8:
                for k in METRICS:
                    r = one("R707_effects",mode=mode,scope="shared48",taxa=50,
                            arm="recovery",contrast="vs_control",measure=k,n=8)
                    table[j,name,k] = tuple(100*float(r[t]) for t in ("mean","low","high"))
                continue
            if j<5:
                r = one("R902_contrasts",mode=mode,study="principal",setting=label)
            else:
                r = one("R902_contrasts",mode=mode,study=("YGOB","Zombi_70","Zombi_10")[j-5],setting="all")
            for k in METRICS:
                equal(float(r[k+"_delta"]),float(r[k+"_recovery"])-float(r[k+"_control"]))
                if j<5:
                    q = one("BENCHMARK_SUMMARY",mode=name,benchmark=label,experiment="R138")
                    equal(float(r[k+"_recovery"]),float(q[k]))
                table[j,name,k] = tuple(100*float(r[k+"_"+v]) if r[k+"_"+v]!="NA" else None
                                       for v in ("delta","low","high"))
    return table


def example_panel(fig,top,letter):
    a,b,data = example()
    panel(fig,4,top+9,letter,"A split OrthoBench family containing human FTCD (RefOG049)")
    # Lower triangle: each position is an unordered pair, not a protein or an HMM hit.
    for i,subtitle in enumerate(("Without recovery","With recovery")):
        left,first = 12+108*i,top+42
        text(fig,left+36,top+27,subtitle,9.2,True,"center")
        for v in range(1,a+b):
            for u in range(v):
                x,y = left+8*u,first+(v-1)*8
                cross = u<a<=v
                dot(fig,x,y,"white" if cross and not i else HMM,5.3,
                    NEUTRAL if cross and not i else HMM,.7)
        text(fig,left+56,top+57,data[i]["tp"]+" / 45",10,True,"center")
        line(fig,left-4,first+8*a-12,left+8*a-4,first+8*a-12,NEUTRAL,.55)
        line(fig,left+8*a-4,first+8*a-12,left+8*a-4,first+8*a+4,NEUTRAL,.55)
    text(fig,224,top+27,"Pairs with reference genes",9.2,True)
    for col,x in zip(("True","Missed","Extra"),(392,444,492)):
        text(fig,x,top+27,col,9.2,True,"right")
    line(fig,224,top+36,494,top+36,NEUTRAL)
    for i,(label,r) in enumerate(zip((PHY+" without recovery",PHY+" with recovery",OFP),data)):
        y = top+48+17*i
        if i==1:
            rect(fig,224,y-8,270,16,PAPER)
        text(fig,225,y,label,8.9,i==1)
        for col,x in zip(("tp","fn","fp"),(392,444,492)):
            text(fig,x,y,r[col],9.2,i==1,"right")
    line(fig,224,top+92,494,top+92,NEUTRAL)
    text(fig,224,top+105,"Joining groups of 8 and 2 proteins added 16 pairs.",9)
    line(fig,4,top+119,496,top+119,NEUTRAL)


def scale(fig,x,y,w,h,bounds):
    lo,hi,step = bounds
    X = lambda v:x+(v-lo)*w/(hi-lo)
    line(fig,x,y,x+w,y,NEUTRAL)
    for z in (lo,*range(0,hi+1,step)):
        tick = X(z)
        line(fig,tick,y-3,tick,y+h,NEUTRAL if z==0 else RULE,.8 if z==0 else .45)
        text(fig,tick,y-10,str(z).replace("-","\N{MINUS SIGN}"),8,False,"center",SUB)
    return X


def estimates(fig,x,y,X,values,color,number,emphasize):
    v,lo,hi = values
    if (lo is None)!=(hi is None):
        raise ValueError("Incomplete interval")
    if lo is not None:
        line(fig,X(lo),y,X(hi),y,INK,.95)
    dot(fig,X(v),y,color,5.5,INK,.45)
    if number:
        value = ("0.00" if v==0 else f"{v:+.2f}").replace("-","\N{MINUS SIGN}")
        text(fig,x,y,value,8.4,emphasize and v<0,"right")


def forest(fig,top,values,letter="BCD",common=False):
    text(fig,4,top+8,"Change with recovery (percentage points)",10,True)
    for m,x in [(SEQ,287),(PHY,400)]:
        dot(fig,x,top+8,COLORS[m],6)
        text(fig,x+7,top+8,m,9)
    y0 = top+78
    for n,section in zip((0,5,8),("Benchmarks","Transfer","Stress test")):
        y = y0+POSITIONS[n]-19
        if n:
            line(fig,4,y-7,495,y-7)
        text(fig,4,y,section,8.9,True)
    for j,label in enumerate(STUDIES):
        y = y0+POSITIONS[j]
        text(fig,4,y,label,8.9)
        if j in (1,3,6):
            rect(fig,2,y-13,494,26,PAPER)
    for i,(k,ltr) in enumerate(zip(METRICS,letter)):
        x = 92+136*i
        panel(fig,x,top+29,ltr,k.capitalize())
        bounds = DOMAINS[1] if common else DOMAINS[i]
        X = scale(fig,x,top+54,94,282,bounds)
        for j in range(len(STUDIES)):
            y = y0+POSITIONS[j]
            for s,m in enumerate((SEQ,PHY)):
                vals = values[j,m,k]
                if not all(bounds[0]<v<bounds[1] for v in vals if v is not None):
                    raise ValueError(("Clipped interval",m,k,j,vals))
                estimates(fig,x+131,y-5.6+11.2*s,X,vals,COLORS[m],True,True)


def profiles(fig,top,values):
    for i,m in enumerate((SEQ,PHY)):
        x = 5+250*i
        dot(fig,x+3,top+11,COLORS[m],6)
        text(fig,x+13,top+11,m,10.3,True)
        for z,k in enumerate(METRICS):
            xx = x+79+z*56
            text(fig,xx+24,top+30,k.capitalize(),8.8,True,"center")
            X = scale(fig,xx,top+55,46,283,(-6,18,6))
            for j,dy in enumerate(POSITIONS):
                y = top+77+dy
                if not z:
                    text(fig,x,y,STUDIES[j],8.4)
                estimates(fig,0,y,X,values[j,m,k],COLORS[m],False,False)


def render(dest,style,proof=False):
    values = contrast()
    fig = plate(477)
    if style=="first":
        forest(fig,0,values,"ABC",True)
        example_panel(fig,350,"D")
    else:
        example_panel(fig,0,"A")
        if style=="side":
            profiles(fig,126,values)
        else:
            forest(fig,126,values)
    save(fig,dest,"Figure_4"+("_"+style if proof else ""),proof)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--proofs",action="store_true")
    args = parser.parse_args()
    if args.proofs:
        for variant in ("first","side","paired"):
            render(args.folder,variant,True)
    render(args.folder,"paired")
