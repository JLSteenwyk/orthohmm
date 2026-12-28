"""S13. One four-proteome study, with intact balanced comparison blocks."""
from math import ceil, isfinite, log2
from pathlib import Path
from statistics import median
import sys

from plates import (COLORS, INK, NEUTRAL, OFP, OFS, PAPER, PHY, RULE, SEQ, SUB, dot,
                    equal, index, line, panel, plate, rect, rows, save, text)


ORDER = ((SEQ, OFS, PHY, OFP), (OFS, OFP, SEQ, PHY),
         (OFP, PHY, OFS, SEQ), (PHY, SEQ, OFP, OFS))
PAIRS = ((OFS, SEQ), (OFP, PHY), (OFP, SEQ))
METRICS = ("wall_s", "cpu_s", "task_memory_peak_bytes")


def study():
    runs = rows("R1009_records")
    if len(runs)!=16 or len(set(r["job"] for r in runs))!=16:
        raise ValueError("Expected all 16 new timings")
    for j,r in enumerate(runs):
        i,k = divmod(j,4)
        if (r["block"],r["position"],r["configuration"],r["proteomes"],r["genes"],
                r["cores"],r["memory_gib"]) != ("ABCD"[i],str(k+1),ORDER[i][k],"4","73266","32","128"):
            raise ValueError("Unexpected input, setting or run order")
        if any(not (0 < float(r[key]) and isfinite(float(r[key]))) for key in METRICS):
            raise ValueError("Invalid measurement")
        if not 0<=float(r["other_busy_cores"])<=192:
            raise ValueError("Unplottable competing activity")
    data = index(runs,"block","configuration")
    reported = index(rows("R1011_ratios"),"numerator","denominator","metric")
    result = {}
    for a,b in PAIRS:
        for key in METRICS:
            ratios = [float(data[block,a][key])/float(data[block,b][key]) for block in "ABCD"]
            known = reported[a,b,key]
            equal(ratios+[min(ratios),median(ratios),max(ratios)],
                  [float(known[k]) for k in (*"ABCD","minimum","median","maximum")])
            result[a,b,key] = ratios
    return runs,result


def chronology(fig,runs):
    panel(fig,4,10,"A","Four OrthoBench proteomes in four successive blocks")
    text(fig,5,39,"Run",8.3,True)
    text(fig,31,39,"Configuration",8.3,True)
    step = max(1,ceil(max(float(r["wall_s"]) for r in runs)/60/4))
    for x0,x1,col,label,unit,tick,field,form in (
            (129,286,326,"Elapsed time (min)",60,step,"wall_s",".2f"),
            (352,452,495,"Other busy CPUs",1,48,"other_busy_cores",".1f")):
        text(fig,(x0+x1)/2,25,label,8.8,True,"center")
        for j in range(5):
            x = x0+j*(x1-x0)/4
            text(fig,x,39,str(j*tick),8,False,"center",SUB)
            line(fig,x,46,x,263,RULE)
        for j,r in enumerate(runs):
            y = 53+j*13.5
            value = float(r[field])/unit
            x = x0+value*(x1-x0)/(4*tick)
            dot(fig,x,y,COLORS[r["configuration"]],5)
            text(fig,col,y,format(value,form),8.35,False,"right")
    for i,r in enumerate(runs):
        y = 53+i*13.5
        if i in (4,12):
            rect(fig,2,y-7,496,54,PAPER)
        text(fig,6,y,r["block"]+r["position"],8.4,True)
        text(fig,31,y,r["configuration"],8.7)
    for y in (46,263):
        line(fig,3,y,497,y,NEUTRAL)


def contrasts(fig,data):
    panel(fig,4,282,"B","OrthoFinder divided by OrthoHMM2 within each block")
    text(fig,495,282,"Above one: OrthoHMM2 used less",8.6,False,"right",SUB)
    for x,label in zip((5,104),("Comparison","Resource")):
        text(fig,x,309,label,8.4,True)
    for x,label in zip((413,454,495),("Median","Min.","Max.")):
        text(fig,x,309,label,8.4,True,"right")
    text(fig,274,296,"Ratio (log scale)",8.5,True,"center")
    low = min(-2,-ceil(-log2(min(min(v) for v in data.values()))))
    high = max(4,ceil(log2(max(max(v) for v in data.values()))))
    def X(v):
        return 180+186*(log2(v)-low)/(high-low)
    for k in range(low,high+1):
        x = X(2**k)
        text(fig,x,309,f"{2**k:g}",8,k==0,"center",SUB)
        line(fig,x,316,x,496,INK if k==0 else RULE,.85 if k==0 else .55)
    rect(fig,2,376,496,60,PAPER)
    for i,(a,b) in enumerate(PAIRS):
        top = 316+i*60
        text(fig,5,top+21,a,8.45)
        line(fig,5,top+30,82,top+30,NEUTRAL)
        text(fig,5,top+39,b,8.45)
        for j,(metric,label) in enumerate(zip(METRICS,("Elapsed time","CPU time","Peak memory"))):
            y = top+10+20*j
            text(fig,104,y,label,8.4)
            ratios = data[a,b,metric]
            for x,fn in zip((413,454,495),(median,min,max)):
                text(fig,x,y,f"{fn(ratios):.2f}",8.5,fn==median,"right")
            for k,v in enumerate(ratios):
                dot(fig,X(v),y+(k-1.5)*4.4,COLORS[b],3.8)
    for y in (316,496):
        line(fig,3,y,497,y,NEUTRAL)
    text(fig,4,508,"Circles from top to bottom: blocks A to D",8.35,False,"left",SUB)
    text(fig,496,508,"The last comparison spans different inference tasks.",8.35,False,"right",SUB)


def render(out):
    runs,data = study()
    fig = plate(518)
    chronology(fig,runs)
    contrasts(fig,data)
    save(fig,out,"Figure_S13")


if __name__=="__main__":
    render(Path(sys.argv[1]))
