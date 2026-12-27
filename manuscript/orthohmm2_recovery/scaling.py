"""S7. Two separate blocked timing studies. Never form a ratio across studies."""
import argparse
from math import log
from pathlib import Path
from statistics import median

from plates import (COLORS,INK,NEUTRAL,OFP,OFS,PAPER,PHY,RULE,SEQ,SUB,dot,equal,
                    index,line,panel,plate,rect,rows,save,text)


SIZES = (4,8,12)
METRICS = {
    "wall_s":("Wall time (min)",60,(.5,1,3,10,30,100)),
    "cpu_s":("CPU time (h)",3600,(.1,.3,1,3,10,30)),
    "task_memory_peak_bytes":("Peak memory (GiB)",2**30,(1,2,4,8,16))
}
ARMS = (((SEQ,"Off"),(PHY,"Off"),(OFS,""),(OFP,"")),
        ((SEQ,"Off"),(SEQ,"On"),(PHY,"Off"),(PHY,"On")))
TITLE = ("OrthoHMM2 and OrthoFinder v3.1.5 before recovery",
         "OrthoHMM2 without and with family recovery")
BLOCKS = ("123","ABC")


def series():
    measurements = {}
    source = {
        ("new","seq"):(SEQ,"Off"),("new","phy"):(PHY,"Off"),
        ("of","seq"):(OFS,""),("of","phy"):(OFP,""),
    }
    earlier = rows("R178b_controls")
    later = rows("R179_records")
    checks = index(rows("R179_summary"),"source","size","mode","metric")
    for window,data in enumerate((earlier,later)):
        if len(data)!=36 or len({r["job"] for r in data})!=36:
            raise ValueError("Expected 36 distinct jobs")
        for r in data:
            if window:
                label = SEQ if r["mode"]=="seq" else PHY
                state = {"candidate":"On","control":"Off"}[r["arm"]]
            else:
                label,state = source[tuple(r["method"].split("-"))]
            size = int(r["size"])
            equal(int(r["genes"]),{4:73266,8:165168,12:251378}[size])
            k = (window,size,label,state,r["block"])
            if k in measurements:
                raise ValueError("Duplicate run")
            measurements[k] = r
    values = {}
    for window,groups in enumerate(ARMS):
        for size in SIZES:
            for method,state in groups:
                if window:
                    src = "recovery" if state=="On" else "contemporary_baseline"
                else:
                    src = "archive_baseline" if method in (SEQ,PHY) else "archive_orthofinder"
                for metric,(_,unit,_) in METRICS.items():
                    times = [float(measurements[window,size,method,state,j][metric]) for j in BLOCKS[window]]
                    d = checks[src,str(size),method[-3:].lower(),metric]
                    equal([min(times),median(times),max(times)],
                          [float(d[t]) for t in ("minimum","median","maximum")])
                    values[window,size,method,state,metric] = [t/unit for t in times]
    for q in rows("R179_ratios"):
        k = q["metric"]
        if k not in METRICS:
            continue
        m = SEQ if q["mode"]=="seq" else PHY
        with_,without = [values[1,int(q["size"]),m,state,k] for state in ("On","Off")]
        equal(median(a/b for a,b in zip(with_,without)),float(q["median"]))
    return values


def measurements(fig,top,n,values,layout):
    panel(fig,4,top+10,"AB"[n],TITLE[n])
    for x,name in zip((5,34,120),("Input","Configuration","Recovery")):
        text(fig,x,top+38,name,8.3,True)
    for i,size in enumerate(SIZES):
        y = top+63*i+53
        if i==1:
            rect(fig,2,y-8,496,63,PAPER)
        text(fig,13,y+23,str(size),9.2,True,"center")
        for j,(m,state) in enumerate(ARMS[n]):
            text(fig,34,y+15.6*j,m,8.8)
            text(fig,140,y+15.6*j,state,8.7,False,"center",SUB)
    for j,(metric,(label,_,ticks)) in enumerate(METRICS.items()):
        left = 171+110*j
        linear = layout=="linear"
        if linear:
            ticks = ((0,45,90),(0,10,20),(0,7,14))[j]
        transform = (lambda v:v) if linear else log
        a,b = map(transform,(ticks[0],ticks[-1]))
        def X(v):
            return left+73*(transform(v)-a)/(b-a)
        text(fig,left+46,top+25,label,8.7,True,"center")
        for t in ticks:
            if not linear and metric=="wall_s" and t==1:
                continue
            x = X(t)
            text(fig,x,top+39,f"{t:g}",7.9,False,"center",SUB)
            line(fig,x,top+45,x,top+234,RULE)
        for i,size in enumerate(SIZES):
            for z,(m,state) in enumerate(ARMS[n]):
                y = top+53+63*i+z*15.6
                points = values[n,size,m,state,metric]
                xx = [X(v) for v in points]
                if min(xx)<left or max(xx)>left+73:
                    raise ValueError("Clipped resource point")
                if layout=="ranges":
                    line(fig,min(xx),y,max(xx),y,INK,.85)
                    dot(fig,median(xx),y,COLORS[m],5.7)
                    for coord in (min(xx),max(xx)):
                        line(fig,coord,y-2,coord,y+2)
                else:
                    for q,x in enumerate(xx):
                        dot(fig,x,y+(q-1)*4.25,COLORS[m],3.85,INK,.45)
                text(fig,left+104,y,f"{median(points):.2f}",8.1,False,"right")
    for yy in (45,234):
        line(fig,4,top+yy,496,top+yy,NEUTRAL,.55)


def render(out,values,layout="blocks",proof=False):
    fig = plate(508)
    for n in range(2):
        measurements(fig,n*248,n,values,layout)
    text(fig,4,496,"Input: number of proteomes",8.5,False,"left",SUB)
    if layout=="ranges":
        desc = "Point: median    Line: range"
    else:
        desc = "Three blocks, top to bottom"
    text(fig,244,496,desc,8.5,False,"center",SUB)
    text(fig,496,496,"Numbers: medians",8.5,False,"right",SUB)
    save(fig,out,"Figure_S7"+("_"+layout if proof else ""),proof)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--proofs",action="store_true")
    args = parser.parse_args()
    values = series()
    if args.proofs:
        for variant in ("linear","ranges","blocks"):
            render(args.folder,values,variant,True)
    render(args.folder,values)
