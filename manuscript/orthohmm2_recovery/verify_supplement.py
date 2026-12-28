"""PDF readback independent of the plotting modules, including all three timing studies."""
import json
import math
from collections import Counter
from csv import DictReader
from hashlib import sha256
from pathlib import Path
from statistics import mean, median
import sys
import pymupdf
import numpy as np

from evidence import TESTS,at,ball,inputs,legend,near,reader,text_region
from legend import FIGURES,title


def inspect_figure(out,key):
    stem = "Figure_"+key if key!="GA" else "graphical_abstract"
    pdf = out/(stem+".pdf")
    report = json.loads((out/"iris"/key/"report.json").read_text())
    fingerprint = sha256(pdf.read_bytes()).hexdigest()
    if (fingerprint!=report["sha256"] or report["fixes"] or not all("Arial" in s for s in report["fonts"])
            or report["min_stroke_pt"]<.44 or report["raster_ppi"]):
        raise ValueError(("Missing or failed vector proof",stem))
    if key=="GA" and (min(report["body_pt"])<12 or max(report["body_pt"])>16):
        raise ValueError("Graphical abstract typography")
    for ext in (".png",".svg"):
        if not (out/(stem+ext)).is_file():
            raise FileNotFoundError((stem,ext))
    page = pymupdf.open(pdf)[0]
    if not near(page.rect.width,540 if key=="GA" else 500) or page.rect.height>570:
        raise ValueError("Print size")
    expected = (title(key)+". "+FIGURES[key][1],FIGURES[key][2])
    for k,v in zip(["caption","alt"],expected):
        if (out/"evidence"/f"Figure_{key}.{k}.txt").read_text().strip()!=v:
            raise ValueError("Stale proof text")
    return page,dict(key=key,file=pdf.name,sha256=fingerprint,screened=report["mark_visibility"]["screened"])


def scaling(page,colors):
    geometry = list(ball(page.get_drawings(),3.85))
    raw = (reader("R178b_controls"),reader("R179_records"))
    counts = Counter()
    for w,rows in enumerate(raw):
        for n in (4,8,12):
            for j in range(4):
                if not w:
                    code = ["new-seq","new-phy","of-seq","of-phy"][j]
                    name = ("OrthoHMM2" if code.startswith("new") else "OrthoFinder")+"-"+code[-3:].capitalize()
                    obs = [r for r in rows if int(r["size"])==n and r["method"]==code]
                else:
                    mode = ("seq","phy")[j//2]
                    name = "OrthoHMM2-"+mode.capitalize()
                    obs = [r for r in rows if int(r["size"])==n and r["mode"]==mode and
                           (r["recovery"]=="True")==bool(j%2)]
                if sorted(r["block"] for r in obs)!=list("ABC" if w else "123"):
                    raise ValueError("Incomplete timing block")
                obs.sort(key=lambda r:r["block"])
                y = w*248+53+(n//4-1)*63+j*15.6
                text_region(page,(32,y-7,119,y+7),name)
                for x,k,d,a,b in [(171,"wall_s",60,.5,100),(281,"cpu_s",3600,.1,30),
                                  (391,"task_memory_peak_bytes",2**30,1,16)]:
                    values = [float(r[k])/d for r in obs]
                    for idx,v in enumerate(values):
                        expected = x+73*math.log(v/a,b/a)
                        at(geometry,(expected,y+(idx-1)*4.25,colors[name]))
                        counts[k]+=1
                    text_region(page,(x+74,y-6,x+105,y+6),f"{median(values):.2f}")
    if geometry or set(counts.values())!={72}:
        raise ValueError("Number of printed timings")
    return dict(counts)


def paired(page,colors):
    marks = page.get_drawings()
    points = list(ball(marks,5))
    ratios = list(ball(marks,3.8))
    plan = reader("R1009_plan")
    actual = reader("R1009_records")
    if len(plan)!=16 or len(actual)!=16 or len(points)!=32 or len(ratios)!=36:
        raise ValueError("Incomplete paired comparison")
    values = {(r["block"],r["configuration"]):r for r in actual}
    if len(values)!=16:
        raise ValueError("Missing paired data")
    width = max(4,math.ceil(max(float(r["wall_s"]) for r in actual)/240)*4)
    for i,p in enumerate(plan):
        y = 53+13.5*i
        m,b = p["configuration"],p["block"]
        r = values[b,m]
        text_region(page,(2,y-6,27,y+6),b+p["position"])
        text_region(page,(29,y-6,118,y+6),m)
        mins = float(r["wall_s"])/60
        host = float(r["other_busy_cores"])
        text_region(page,(291,y-6,328,y+6),f"{mins:.2f}")
        text_region(page,(457,y-6,497,y+6),f"{host:.1f}")
        at(points,(129+157*mins/width,y,colors[m]))
        at(points,(352+100*host/192,y,colors[m]))
    endpoints = ("Elapsed time","CPU time","Peak memory")
    groups = []
    for i,(num,den) in enumerate((("Seq","Seq"),("Phy","Phy"),("Phy","Seq"))):
        a,b = "OrthoFinder-"+num,"OrthoHMM2-"+den
        start = 316+60*i
        text_region(page,(2,start+14,99,start+28),a)
        text_region(page,(2,start+32,99,start+46),b)
        for j,k in enumerate(("wall_s","cpu_s","task_memory_peak_bytes")):
            y = start+10+20*j
            v = [float(values[z,a][k])/float(values[z,b][k]) for z in "ABCD"]
            groups.append((y,b,v))
            text_region(page,(100,y-7,176,y+7),endpoints[j])
            for x,n in zip((413,454,495),(median(v),min(v),max(v))):
                text_region(page,(x-34,y-7,x+2,y+7),f"{n:.2f}")
    raw = [q for _,_,sample in groups for q in sample]
    left = min(-2, math.floor(math.log2(min(raw))))
    right = max(4, math.ceil(math.log2(max(raw))))
    for y,b,v in groups:
        for delta,r in zip((-6.6,-2.2,2.2,6.6),v):
            at(ratios,(180+186*(math.log2(r)-left)/(right-left),y+delta,colors[b]))
    for n in range(left,right+1):
        x = 180+186*(n-left)/(right-left)
        text_region(page,(x-12,303,x+12,315),f"{2**n:g}")
    return {"runs":16,"raw_values":32,"paired_ratios":36,"summaries":27}


def coverage(pages,data,names):
    raw = reader("R734_scores")
    species = reader("R734_species")
    cov = {m:100*sum(int(r["covered"]) for r in species if r["configuration"]==m)/984137
           for m in names}
    order = sorted(names,key=lambda m:-cov[m])
    for i,m in enumerate(names):
        y = 64+20*i
        text_region(pages["S1"],(11,y-8,103,y+8),m)
        for x,ep in zip((123,168,216,268,319),TESTS):
            text_region(pages["S1"],(x-18,y-8,x+18,y+7),f"{data[m][ep][-1]*100:.2f}")
        y1 = 51+17.2*order.index(m)
        text_region(pages["S6"],(2,y1-7,98,y1+7),m)
        text_region(pages["S6"],(207,y1-7,235,y1+7),f"{cov[m]:.2f}")
        for label,x,q in (("GO",374,360),("EC",423,428),("FAS",472,494)):
            r, = (r for r in raw if r["configuration"]==m and r["metric"]==label)
            text_region(pages["S1"],(x-20,y-8,x+20,y+7),f"{float(r['score']):.4f}")
            text_region(pages["S6"],(234,y1-7,295,y1+7),f"{int(r['pairs']):,}")
            text_region(pages["S6"],(q-54,y1-7,q+2,y1+7),f"{int(r['scored']):,}")
    return dict(f1=50,conditional=30,proteomes=len(species))


def historical(page):
    root = Path(__file__).resolve().parent.parent
    file = root/"hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201/generation_repeats.tsv"
    with file.open() as f:
        rows = list(DictReader(f,delimiter="\t"))
    for j,key in enumerate(("elapsed_s","search_s")):
        for i,name in enumerate(("original","sensitive","phylogeny")):
            y = j*192+66+32*i
            selected = sorted((int(r["repeat"]),float(r[key])) for r in rows if r["method"]==name)
            for b,v in selected:
                x = 306+40*(b-1)
                text_region(page,(x-19,y-7,x+19,y+7),f"{v:.2f}")
            text_region(page,(417,y-7,457,y+7),f"{median(v for _,v in selected):.2f}")
    return len(rows)*2


def simulate(page):
    raw = reader("R716b_counts")
    n = 0
    for i,mode in enumerate(("phy","seq")):
        for phase,conditions,top in (
            ("final","baseline turnover divergent divergent_turnover missing20 uneven_taxa taxon_count_control all",65),
            ("additional_large","baseline turnover all",201)):
            for j,c in enumerate(conditions.split()):
                y = top+266*i+14.4*(j+1)
                for x,k in zip((105,150,199),("original","recovery","orthofinder")):
                    part = [r for r in raw if r["phase"]==phase and r["mode"]==mode and r["arm"]==k
                            and c in (r["condition"],"all")]
                    f = mean(100*float(r["f1"]) for r in part)
                    text_region(page,(x-20,y-7,x+20,y+7),f"{f:.2f}")
                    n += 1
    return n


def taxon_panel(page, colors):
    shapes = page.get_drawings()
    trajectories = list(ball(shapes, 5.6))
    estimates = list(ball(shapes, 5.4))
    intervals = [p["rect"] for p in shapes if p["type"]=="s" and near(p["width"], .92)]
    original = reader("R752_counts")
    controls = reader("R793_scores")
    statistics = [reader("R707_effects"), reader("R794_effects")]

    def rates(data, mode, n, arm, policy=None):
        calls = {}
        for r in data:
            if (r["scope"]!="shared48" or r["mode"]!=mode or int(r["taxa"])!=n
                    or r["arm"]!=arm or r.get("policy")!=policy):
                continue
            seed = int(r["seed"])
            tp,fp,fn = (int(r[k]) for k in ("tp","fp","fn"))
            if seed in calls or tp+fp != int(r["calls"]) or r["status"]!="complete":
                raise ValueError("Invalid simulation counts")
            calls[seed] = (tp/(tp+fp), tp/(tp+fn), 2*tp/(2*tp+fp+fn))
        if sorted(calls)!=list(range(73265301,73265309)):
            raise ValueError("Expected eight input histories")
        return [100*mean(field) for field in zip(*calls.values(), strict=True)]

    for j,mode in enumerate(("phy","seq")):
        name = "OrthoHMM2-"+mode.title()
        peer = "OrthoFinder-"+mode.title()
        for n in range(48,52):
            values = {}
            for arm, color in (("control","#ffffff"), ("recovery",colors[name]), ("of",colors[peer])):
                values[arm] = rates(original, mode, n, arm)
                y = 25 + (98-20*j-values[arm][2])*6.8
                at(trajectories,(26+249*j+39*(n-48),y,color))
            ref = values["recovery"]
            cases = [(ref,values["control"],229+17*(n-48+4*j)+4*j,"vs_control")]
            if n>=50:
                if rates(controls,mode,n,"recovery","observed") != ref:
                    raise ValueError("Ablation input drift")
                cases.append((rates(controls,mode,n,"recovery","no_large"),ref,
                              428+17*(n-50+2*j)+4*j,"no_large_minus_observed"))
            for k,(new,old,y,contrast) in enumerate(cases):
                for c,(key,lo,width) in enumerate((("precision",-10,15),("recall",0,16),("f1",-3,15))):
                    x = 108+c*131
                    v = new[c]-old[c]
                    at(estimates,(x+81*(v-lo)/width,y,colors[name]))
                    label = f"{v:+.2f}".replace("-","\N{MINUS SIGN}")
                    text_region(page,(x+88,y-7,x+125,y+7),label)
                    row, = (r for r in statistics[k] if r["arm"]=="recovery" and r["mode"]==mode
                           and int(r["taxa"])==n and r["scope"]=="shared48" and r["contrast"]==contrast
                           and r["measure"]==key)
                    a,b = [x+81*(100*float(row[q])-lo)/width for q in ("low","high")]
                    seg, = [s for s in intervals if near(s.y0,y) and near(s.y1,y)
                            and near(s.x0,a) and near(s.x1,b)]
                    intervals.remove(seg)
    if trajectories or estimates or intervals:
        raise ValueError("Unused marks on S10")
    return dict(levels=24, paired_estimates=36, paired_intervals=36)


def searches(page):
    groups = "baseline turnover divergent divergent_turnover missing20 uneven_taxa taxon_count_control".split()
    arms = ("hmm", "diamond")
    seeds = range(20261106, 20261111)
    scores = {}
    for row in reader("R904_counts"):
        t, p, n = (int(row[k]) for k in ("tp", "fp", "fn"))
        scores[row["condition"], int(row["seed"]), row["arm"]] = (
            float(row["homology_recall"]), t/(t+p), t/(t+n), 2*t/(2*t+p+n))
    if len(scores) != 70:
        raise ValueError("Search inputs")
    arr = 100*np.array([[[scores[c, i, a] for a in arms] for i in seeds] for c in groups])
    points = arr.mean(axis=(0,1)).T
    shapes = page.get_drawings()
    intervals = [p["rect"] for p in shapes if p["type"] == "s" and near(p["width"], .95)]
    one, two = (list(ball(shapes, w)) for w in (5, 5.5))

    def signed(x):
        return (f"{x:+.2f}" if round(x, 2) else "0.00").replace("-", "\N{MINUS SIGN}")

    def field(x, y, value):
        text_region(page, (x-49, y-8, x+1, y+8), value)

    def observation(y, pair, marks, location):
        a, b = pair
        for x, item in zip((171, 236, 493), (f"{a:.2f}", f"{b:.2f}", signed(a-b))):
            field(x, y, item)
        p, = [(x, y0, col) for x, y0, col in marks if near(y, y0) and near(x, location(a-b))]
        marks.remove(p)

    for i, pair in enumerate(points):
        observation(49+17*i, pair, one, lambda x: 305+33*x)
    weights = np.random.default_rng(20260927).multinomial(5, [.2]*5, 20000)
    for i, f in enumerate([*arr[:, :, :, 3], arr.mean(axis=0)[:, :, 3]]):
        y = 184+17*i
        loc = lambda x: 276+9.25*x
        observation(y, f.mean(axis=0), two, loc)
        d = (weights @ (f[:, 0]-f[:, 1]))/5.
        lo, hi = np.quantile(d, [.025/8, 1-.025/8])
        item, = [z for z in intervals if near(y, z.y0) and near(y, z.y1)
                 and near(z.x0, loc(lo)) and near(z.x1, loc(hi))]
        intervals.remove(item)
    if one or two or intervals:
        raise ValueError("Unmatched marks in S11")
    pairs = reader("R904_paths")
    totals = reader("R904_counts")
    for i, name in enumerate(("same_edges", "shared_hits", "arm_hits", "other_edge", "unconnected", "all")):
        active = [r for r in pairs if name == "all" or r["path"] == name]
        for x, (a, key) in zip((206, 259, 326, 379), [(a, k) for a in arms for k in ("tp", "fp")]):
            field(x, 403+17*i, f"{sum(int(r[key]) for r in active if r['arm']==a):,}")
        effects = []
        for c in groups:
            for seed in seeds:
                part = [r for r in active if r["condition"] == c and int(r["seed"]) == seed]
                total = [r for r in totals if r["condition"] == c and int(r["seed"]) == seed]
                sign = {"hmm":1, "diamond":-1}
                delta = lambda key: sum(sign[r["arm"]]*int(r[key]) for r in part)
                t = delta("tp")
                size = mean(2*int(r["tp"])+int(r["fp"])+int(r["fn"]) for r in total)
                f = mean(scores[c, seed, a][3] for a in arms)
                effects.append(100*(2*t-(t+delta("fp"))*f)/size)
        field(493, 403+17*i, signed(mean(effects)))
        if name == "all" and not near(mean(effects), points[3][0]-points[3][1], 1e-10):
            raise ValueError("Wrong total")
    return dict(cases=35, paired_estimates=12, intervals=8, path_cells=30)


def development(page):
    # Recover every step including small ones that do not have their own printed marker.
    shapes = page.get_drawings()
    segments = [s["items"][0] for s in shapes if near(s["width"] or 0.,1.5)
                and s["rect"].y0 > 15 and s["type"]=="s"]
    references = [s["items"][0] for s in shapes if s["type"]=="s" and near(s["width"],.90)
                  and s["rect"].y0 > 15]
    markers = list(ball(shapes,5.5))

    def take(items, x, y, z, w):
        def found(seg):
            mark, a, b = seg
            return (mark == "l" and near(a.x,x) and near(a.y,y) and near(b.x,z) and near(b.y,w))
        i = next((i for i,v in enumerate(items) if found(v)), None)
        if i is None:
            raise ValueError(("S12 step",x,y,z,w))
        items.pop(i)

    total = 0
    for j, m in enumerate(("recall","f1")):
        for i, mode in enumerate(("seq","phy")):
            metric = "mean_R" if not j else "mean_F1"

            def selected(r):
                return r["mode"]==mode and r["outcome"]==metric and r["keep_f1"]=="1" and r["reference"]=="initial"

            def X(v):
                return 28+250*i+4120*v

            def Y(v):
                return 27+164*j+20+19*((86 if i and j else 79)-100*v)

            entries = [r for r in reader("R907_leaders") if selected(r)]
            trace = sorted({(float(r["cost"]),float(r[metric])) for r in entries})
            total += len(trace)
            last = trace[0][1]
            for k,(a,b) in enumerate(trace):
                if k:
                    take(segments,X(a),Y(last),X(a),Y(b))
                end = trace[k+1][0] if k+1<len(trace) else .05
                take(segments,X(a),Y(b),X(end),Y(b))
                last = b
            for cost,score in {trace[0], trace[-1]}:
                point, = [z for z in markers if near(z[0],X(cost)) and near(z[1],Y(score))]
                markers.remove(point)
            rates = [float(r[m]) for r in reader("R827_scores")
                     if r["configuration"]=="OrthoHMM2-"+mode.title() and r["endpoint"] in TESTS
                     and r["arm"]!="control"]
            if len(rates)!=5:
                raise ValueError("Development comparator")
            recovery = mean(rates)
            take(references,X(0),Y(recovery),X(.05),Y(recovery))
            lowest = min(float(r["best_without"]) for r in reader("R907_omissions")
                         if selected(r) and r["cost_limit"]=="open")
            numbers = (recovery,trace[0][1],trace[-1][1],lowest,trace[-1][0])
            y = 411+j*38+i*16
            for x,v in zip([195,255,332,411,492],numbers,strict=True):
                text_region(page,(x-39,y-8,x+1,y+8),f"{100*v:.2f}")
    if markers or segments or references:
        raise ValueError("Unused S12 evidence")
    return dict(positions=total, circles=7, frozen=4, numbers=20)


def run(out):
    pages,checks = {},[]
    for key in sorted(FIGURES):
        page,receipt = inspect_figure(out,key)
        pages[key] = page
        checks.append(receipt)
    data,controls = inputs()
    mean_f = lambda r:100*mean(v[2] for v in r.values())
    names = sorted(data,key=lambda m:-mean_f(data[m]))
    colors = legend(pages["3"],names)
    for y,k in zip((168,195),("OrthoHMM2-Seq","OrthoHMM2-Phy")):
        for x,values in [(245,controls),(445,data)]:
            text_region(pages["GA"],(x-38,y-10,x+38,y+10),f"{mean_f(values[k]):.2f}%")
    summary = {"graphics":len(pages),"timing":scaling(pages["S7"],colors),
               "coverage":coverage(pages,data,names),"small":historical(pages["S2"]),
               "simulation_levels":simulate(pages["S9"]), "sampling":taxon_panel(pages["S10"],colors),
               "searches":searches(pages["S11"]), "development":development(pages["S12"]),
               "paired":paired(pages["S13"],colors)}
    print(summary)
    (out/"evidence"/"verification.json").write_text(json.dumps(dict(summary=summary,files=checks),indent=2)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]))
