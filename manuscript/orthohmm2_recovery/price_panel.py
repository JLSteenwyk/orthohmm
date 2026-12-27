"""S12. Development upper envelopes. No line interpolating between candidate methods."""
import argparse
from pathlib import Path
from statistics import mean

from plates import (COLORS, INK, NEUTRAL, PHY, RULE, SEQ, SUB,
                    dot, equal, line, panel, plate, rows, save, text)


OBJECTIVES = (("mean_R","recall"),("mean_F1","f1"))
MODES = (("seq",SEQ),("phy",PHY))


def data():
    records = {}
    for goal, metric in OBJECTIVES:
        for mode, method in MODES:
            key = dict(mode=mode, outcome=goal, reference="initial", keep_f1=1)
            steps = [(100*float(r["cost"]), 100*float(r["score"])) for r in rows("R907_frontiers", **key)]
            if not (steps[0][0] == 0 and steps[-1][0] < 5 and all(x < z and a < b
                    for (x,a),(z,b) in zip(steps,steps[1:]))):
                raise ValueError("Not a staircase")
            g = rows("BENCHMARK_SUMMARY", experiment="R138", mode=method)
            if len(g) != 5:
                raise ValueError("Frozen endpoints")
            measured = 100*mean(float(r[metric]) for r in g)
            for cap, query in (("zero",steps[0]),("open",steps[-1])):
                checked, = rows("R908_checks", cost_limit=cap, **key)
                equal(query, [100*float(checked[k]) for k in ("minimum_cost","optimum")])
            r, = rows("R907_summary", cost_limit="open", **key)
            if r["available_omissions"] != r["screens"]:
                raise ValueError("Missing screen omission")
            records[metric,mode] = measured, steps, 100*float(r["omit_low"])
    return records


def curve(fig, top, col, metric, item, layout):
    measured, steps, _ = item
    mode, method = MODES[col]
    color = COLORS[method]
    low = 81 if metric=="f1" and mode=="phy" else 74
    x = 28+250*col
    X = lambda a: x+41.2*a
    Y = lambda b: top+20+19*(low+5-b)
    if not low <= measured <= steps[0][1] <= steps[-1][1] <= low+5:
        raise ValueError("Plot limits")
    text(fig, x, top+4, method, 9, True)
    for v in range(6):
        y = Y(low+v)
        line(fig,x,y,X(5),y,RULE,.5)
        text(fig,x-6,y,str(low+v),8.5,False,"right",SUB)
        text(fig,X(v),top+126,str(v),8.5,v==0,"center",SUB)
    if layout == "boundary":
        line(fig,x,Y(low),x,Y(low+5),NEUTRAL,.65)
    line(fig,x,Y(measured),X(5),Y(measured),INK,.9,ls=(0,(3,2.5)))
    for j,(a,b) in enumerate(steps):
        if j:
            line(fig,X(a),Y(steps[j-1][1]),X(a),Y(b),color,1.5)
        end = steps[j+1][0] if j+1 < len(steps) else 5
        line(fig,X(a),Y(b),X(end),Y(b),color,1.5)
    if layout == "all":
        for a,b in steps:
            dot(fig,X(a),Y(b),color,3.3)
    elif layout == "ends":
        if len(steps)>1:
            a,b = steps[-1]
            dot(fig,X(a),Y(b),color,5.5)
        dot(fig,x,Y(steps[0][1]),color,5.5)


def maxima(fig, records):
    panel(fig, 4, 370, "C", "Observed maxima (%)")
    names = ("Recovery","No loss","Unrestricted","Omission min.","Loss (points)")
    xs = (195,255,332,411,492)
    for label,x in zip(names,xs,strict=True):
        text(fig,x,390,label,8.8,True,"right",SUB)
    line(fig,6,400,494,400,NEUTRAL)
    for j, (metric, label) in enumerate((("recall","Recall"), ("f1","F1"))):
        for i,(mode,method) in enumerate(MODES):
            measured, steps, omit = records[metric,mode]
            y = 411+j*38+i*16
            text(fig,8,y,label,9,True)
            text(fig,49,y,method,9)
            vals = (measured, steps[0][1], steps[-1][1], omit, steps[-1][0])
            for k,(v,x) in enumerate(zip(vals,xs,strict=True)):
                text(fig,x,y,f"{v:.2f}",9,k == 1,"right")
    line(fig,6,438,494,438)


def draw(data, layout):
    fig = plate(476)
    for j, (metric, title) in enumerate((("recall","Mean recall (%)"),("f1","Mean F1 (%)"))):
        top = 11+164*j
        panel(fig,4,top,"AB"[j],title)
        for i,(mode,_) in enumerate(MODES):
            curve(fig,top+16,i,metric,data[metric,mode],layout)
    line(fig,212,11,232,11,NEUTRAL,1.5)
    text(fig,237,11,"Best observed",8.9)
    line(fig,333,11,353,11,INK,.9,ls=(0,(3,2.5)))
    text(fig,358,11,"Frozen recovery",8.9)
    text(fig,250,338,"Largest permitted precision loss on any benchmark (percentage points)",
         9,True,"center")
    maxima(fig, data)
    return fig


if __name__=="__main__":
    args = argparse.ArgumentParser()
    args.add_argument("folder",type=Path)
    args.add_argument("--proofs",action="store_true")
    opt = args.parse_args()
    records = data()
    for style in (("all","boundary","ends") if opt.proofs else ("ends",)):
        draft = style!="ends"
        save(draw(records,style),opt.folder,"Figure_S12"+("-"+style if draft else ""),proof=draft)
