"""Verify final PDF geometry from R827. No import of plotting functions or calculated panel."""
from collections import Counter, defaultdict
from csv import DictReader
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean
import sys

import pymupdf as pdf


BASE = Path(__file__).resolve().parents[2]/"benchmark_tools/recall_campaign"
TESTS = ["OrthoBench","VGNC","SwissTrees","TreeFam-A","Three Kingdoms"]
MARKS = [
    # Recall and precision axes, left and top at native size. Lengths in points.
    (0,12,89,30,102,36,217,119),
    (1,89.5,100.5,0,106,201,217,119),
    (1,90,99,97.92,100.13,378,217,115),
    (2,54,91,52,101,36,390,119),
    (3,44,94,58,101,201,390,119),
    (4,73,101.4,98.87,100.23,378,390,115),
]


def reader(name):
    with (BASE/(name+".tsv")).open() as f:
        return list(DictReader(f,delimiter="\t"))


def inputs():
    data = defaultdict(dict)
    control = defaultdict(dict)
    for r in reader("R827_scores"):
        b,m = r["endpoint"],r["configuration"]
        if b not in TESTS:
            continue
        values = (float(r["recall"]),float(r["precision"]),float(r["f1"]))
        target = control if r["arm"]=="control" else data
        if b in target[m] or abs(values[-1]-2*values[0]*values[1]/sum(values[:2]))>1.e-10:
            raise ValueError("Repeated or inconsistent comparator")
        target[m][b] = values
    if (len(data)!=10 or len(control)!=2 or any(set(row)!=set(TESTS) for row in
               list(data.values())+list(control.values()))):
        raise ValueError("Missing observations")
    return data,control


def position(value,peers):
    return 1+sum(v>value for v in peers)+(sum(v==value for v in peers)-1)/2


def ball(paths,diam):
    for shape in paths:
        r = shape["rect"]
        if (shape["type"]=="fs" and abs(r.width-diam)<.02 and abs(r.height-diam)<.02):
            yield ((r.x0+r.x1)/2,(r.y0+r.y1)/2,shape["fill"])


def near(a,b,eps=.01):
    return abs(a-b)<eps


def color(c):
    return "#"+"".join(f"{round(t*255):02x}" for t in c)


def legend(page,names):
    # The color-to-method key must agree with both the label and the paths.
    values = sorted(ball(page.get_drawings(),5.5),key=lambda z:z[1])
    out = {}
    for (x,y,c),name in zip(values,names,strict=True):
        if not near(x,23) or name not in page.get_text(clip=pdf.Rect(17,y-6,123,y+6)):
            raise ValueError("Wrong method key: "+name)
        out[name] = color(c)
    if len(set(out.values()))!=10:
        raise ValueError("Nonunique key")
    return out


def at(items,needle):
    x,y,c = needle
    matches = [p for p in items if near(p[0],x) and near(p[1],y) and color(p[2])==c]
    if len(matches)!=1:
        raise ValueError(("Expected one observation",needle,len(matches)))
    items.remove(matches[0])


def text_region(page,rect,phrase):
    if phrase not in page.get_text(clip=pdf.Rect(*rect)):
        raise ValueError(("Label not at expected coordinate",phrase,rect))


def zoom(points,view):
    b,lo,hi,p0,p1,x,y,w = view
    def convert(r,p):
        return x+(r*100-lo)*w/(hi-lo), y+(p1-100*p)*120/(p1-p0)
    return {k:convert(r,p) for k,(r,p,_) in points.items() if p*100>=p0}


def check3(page,data,names,colors):
    paths = page.get_drawings()
    dots,rings = list(ball(paths,4.65)),list(ball(paths,7.4))
    checked = []
    lines = [k for k in paths if k["type"]=="s" and near(k["width"],1)
             and len(k["items"])>=2 and all(v[0]=="l" for v in k["items"])]
    if len(lines)!=6:
        raise ValueError("Expected six staircases")
    spans = [s for b in page.get_text("dict")["blocks"] for l in b.get("lines",[]) for s in l["spans"]]
    for j,view in enumerate(MARKS):
        b = view[0]
        vals = {k:row[TESTS[b]] for k,row in data.items()}
        good = [k for k,(r,p,_) in vals.items() if not any(
            r1>=r and p1>=p and (r1>r or p1>p) for r1,p1,_ in vals.values())]
        coords = zoom(vals,view)
        for k,(x,y) in coords.items():
            at(dots,(x,y,colors[k]))
            if k in good:
                at(rings,(x,y,"#ffffff"))
            checked.append([j,k,TESTS[b],*vals[k],x,y,k in good])
        expected = [coords[k] for k in sorted(good,key=lambda k:vals[k][0]) if k in coords]
        # The enlarged VGNC panel shows a clipped subset of the original staircase.
        actual = lines[j]["items"]
        starts = [actual[0][1]]+[v[2] for v in actual[1::2]]
        if not all(any(near(x,a) and near(y,c) for a,c in starts) for x,y in expected):
            raise ValueError(("Invalid frontier line",j,expected,starts))
        if j==2:
            continue
        for i,m in enumerate(names):
            x,y = 154+75*b,49+14.7*i
            spans_ = [s for s in spans if abs(s["origin"][0]-x)<17 and abs(s["origin"][1]-y)<6]
            cell, = spans_
            if (cell["text"]!=f"{100*vals[m][2]:.2f}" or ("Bold" in cell["font"])!=(m in good)):
                raise ValueError(("Invalid F1 or frontier",m,b,cell))
    if dots or rings or len(checked)!=57:
        raise ValueError("Missing or additional measurements")
    return checked


def check2(page,data,controls,names,colors):
    paths = page.get_drawings()
    means,ranks = list(ball(paths,6.1)),list(ball(paths,4.05))
    ticks = [k["rect"] for k in paths if k["type"]=="s" and near(k["rect"].height,12.6)]
    ci = {r["configuration"]:r for r in reader("R695_estimates")
          if r["panel"]=="recovery" and r["metric"]=="mean_F1"}
    checked = []
    for i,m in enumerate(names):
        y = 33+16.3*i
        text_region(page,(1,y-6,99,y+6),m)
        f = [data[m][k][2] for k in TESTS]
        x = lambda v:103+161*(v*100-58)/34
        u = lambda r:310+(r-1)*156/9
        at(means,(x(mean(f)),y,colors[m]))
        lo,hi = (x(float(ci[m][b])) for b in ("low","high"))
        if not any(near(k["rect"].y0,y) and near(k["rect"].x0,lo) and near(k["rect"].x1,hi) for k in paths):
            raise ValueError("Conditional interval")
        text_region(page,(264,y-6,299,y+6),f"{100*mean(f):.2f}")
        placement = [position(value,[row[b][2] for row in data.values()]) for b,value in zip(TESTS,f)]
        for rank,n in Counter(placement).items():
            for z in range(n):
                at(ranks,(u(rank),y+4.4*(z-(n-1)/2),colors[m]))
        mark, = [r for r in ticks if near(r.x0,u(mean(placement))) and near(r.y0,y-6.3)]
        ticks.remove(mark)
        text_region(page,(473,y-6,497,y+6),f"{mean(placement):.1f}")
        checked.append([m,100*mean(f),*placement,mean(placement)])
    if means or ranks or ticks:
        raise ValueError("Extra plotted data")
    for j,weights in enumerate(((1,1,1,1,1),(3,1,1,1,3),(1,1,1,0,0))):
        values = sorted([(sum(row[b][2]*w for b,w in zip(TESTS,weights))/sum(weights),m)
                         for m,row in data.items()],reverse=True)
        for i,(v,m) in enumerate(values[:3]):
            pos,y = 116+130*i,265+16*j
            for label in (m,f"{100*v:.2f}"):
                text_region(page,(pos,y-6,pos+124,y+6),label)
    for i,m in enumerate(sorted(controls)):
        y = 362+19*i
        a,b = [100*mean(row[k][2] for k in TESTS) for row in (controls[m],data[m])]
        for label in (m,f"{a:.2f}%",f"{b:.2f}%",f"+{b-a:.2f}"):
            text_region(page,(0,y-7,500,y+7),label)
    return checked


def metrics(rows,key):
    values = []
    for r in rows:
        tp,fp,fn = (int(r[k]) for k in ("tp","fp","fn"))
        values.append({"precision":tp/(tp+fp),"recall":tp/(tp+fn),"f1":2*tp/(2*tp+fp+fn)}[key])
    return mean(values)


def check4(page,colors):
    def select(data,**kwargs):
        return [r for r in data if all(r[k]==v for k,v in kwargs.items())]

    proof = reader("R827_scores")
    draws = reader("R493_deltas")
    sim = reader("R716b_counts")
    stress = select(reader("R706_scores"),scope="shared48",taxa="50")
    clusters = reader("R166_clusters")
    ygob = reader("R158_paired")
    broad = select(reader("R707_effects"),scope="shared48",taxa="50",arm="recovery",contrast="vs_control")
    paths = page.get_drawings()
    added,points = list(ball(paths,5.3)),list(ball(paths,5.5))
    for x in (12,120):
        for j in range(1,10):
            for i in range(j):
                at(added,(x+8*i,42+(j-1)*8,
                          "#ffffff" if x==12 and j>=8 and i<8 else colors["OrthoHMM2-Phy"]))
    panels = TESTS+["YGOB","final","additional_large","shared48"]
    checked = []
    for j,study in enumerate(panels):
        for i,k in enumerate(("precision","recall","f1")):
            lo,hi = [(-3,9),(-3,18),(-2,12)][i]
            left = 92+136*i
            def axis(v):
                return left+94*(100*v-lo)/(hi-lo)
            for t,mode in enumerate(("seq","phy")):
                name = "OrthoHMM2-"+mode.capitalize()
                if study in TESTS or j==5:
                    a,b = [float(next(r[k] for r in proof if r["configuration"]==name and
                               r["arm"]==arm and r["endpoint"]==study)) for arm in ("control","recovery")]
                    if j<5:
                        limits, = select(draws,mode=mode,endpoint=study)
                        endpoints = [limits[k+"_"+m] for m in ("low","high")]
                    else:
                        limits, = select(ygob,mode=mode)
                        endpoints = [limits[m+"_"+k] for m in ("lower","upper")]
                else:
                    values = select(sim,phase=study,mode=mode) if j<8 else select(stress,mode=mode)
                    arms = ("original" if j<8 else "control","recovery")
                    if any(len(select(values,arm=z))!=[70,10,8][j-6] for z in arms):
                        raise ValueError("Incomplete simulation design")
                    a,b = (metrics(select(values,arm=z),k) for z in arms)
                    if j<8:
                        limits, = select(clusters,panel=study,mode=mode,metric=k)
                    else:
                        limits, = select(broad,mode=mode,measure=k)
                    endpoints = [limits[m] for m in ("low","high")]
                v = b-a
                y = 204+j*26+18*(j>=5)+18*(j==8)-5.6+t*11.2
                at(points,(axis(v),y,colors[name]))
                label = ("0.00" if v==0 else f"{100*v:+.2f}").replace("-","\N{MINUS SIGN}")
                text_region(page,(left+95,y-6,left+134,y+6),label)
                if j not in (1,3):
                    x0,x1 = [axis(float(z)) for z in endpoints]
                    if not near(x0,x1) and not any(
                            near(z["rect"].x0,x0) and near(z["rect"].x1,x1)
                            and near(z["rect"].y0,y) for z in paths):
                        raise ValueError(("Interval does not match source",study,mode,k))
                checked.append([study,k,mode,a,b,v,*endpoints])
    if points or added:
        raise ValueError("Unidentified pairs or contrasts")
    return checked


def sources(num):
    codes = {2:["R827_scores","R695_estimates"],3:["R827_scores"],
             4:["R827_scores","R493_deltas","R158_paired","R716b_counts","R166_clusters",
                "R706_scores","R707_effects","R732_examples","R732_events"]}
    return [BASE/(k+".tsv") for k in codes[num]]


def run(out):
    data,control = inputs()
    names = sorted(data,key=lambda m:-mean(data[m][b][2] for b in TESTS))
    two,three = [pdf.open(out/f"Figure_{v}.pdf")[0] for v in (2,3)]
    colors = legend(three,names)
    details = {2:check2(two,data,control,names,colors),3:check3(three,data,names,colors),
               4:check4(pdf.open(out/"Figure_4.pdf")[0],colors)}
    dest = out/"evidence"
    dest.mkdir(exist_ok=True)
    for num,observations in details.items():
        key = f"Figure_{num}"
        records = dict(pdf=sha256((out/(key+".pdf")).read_bytes()).hexdigest(),
                       inputs={f.stem:sha256(f.read_bytes()).hexdigest() for f in sources(num)},rows=observations)
        (dest/(key+".readback.json")).write_text(json.dumps(records,indent=2)+"\n")
        print(key,len(observations),"verified")


if __name__=="__main__":
    run(Path(sys.argv[1]))
