"""Render and verify the numeric tables embedded in the recall research report."""
import argparse
from statistics import mean

from common import HERE
from endpoint_tables import keyed
from panel import ENDPOINTS
from validation_register import check, records


def pct(x, digits=2):
    return f"{100 * float(x):.{digits}f}"


def pp(x, digits=2):
    return f"{100 * float(x):+.{digits}f}" if float(x) != 0 else pct(0, digits)


def change(r, metric):
    point = pp(r[metric + "_delta"], 3)
    low, high = (r[metric + "_" + suffix] for suffix in ("low", "high"))
    return point if low == "NA" else f"{point} [{pp(low, 3)}, {pp(high, 3)}]"


def md(headers, data):
    def row(fields):
        if len(fields) != len(headers) or any("|" in str(v) or "\n" in str(v) for v in fields):
            raise ValueError("Unsafe Markdown cell")
        return "| " + " | ".join(map(str, fields)) + " |"
    return "\n".join([row(headers), row(["---"] * len(headers)), *map(row, data)])


def funnel():
    stages = ("present", "significant", "connected", "initial", "pre_refine",
              "seq", "candidate", "final", "phy_recovery")
    result = []
    for ep in ENDPOINTS:
        items = records("R649_stages", endpoint=ep)
        counts = []
        for stage in stages:
            value, = {int(r["supported"]) for r in items if r["stage"] == stage}
            counts.append(f"{value:,}")
        result.append([ep, *counts])
    return md(["Endpoint","Input","Hit","Connected","Leiden","Pre-refinement",
               "Seq","Candidate","Phy","Phy + recovery"],result)


def secondary():
    fields = ("fn","within_species","primary","supplement_only","neither","available","unavailable","weak")
    data = []
    for ep in ENDPOINTS:
        row, = records("R834b_room",mode="phy",endpoint=ep)
        n = [int(row[k]) for k in fields]
        if sum(n[1:5])!=n[0] or sum(n[5:])!=n[4] or min(n)<0:
            raise ValueError("Overlapping secondary evidence")
        data.append([ep,*[f"{x:,}" for x in n]])
    return md(["Endpoint","Phy misses","Within species","Primary hit","Second only","Neither",
               "Passing direction available","Passing only outside requests","Neither direction passes"],data)


def principal():
    scores = records("R902_contrasts", study="principal")
    out = []
    for r in scores:
        metrics = [f"{pct(r[m+'_control'])} to {pct(r[m+'_recovery'])}" for m in ("precision","recall","f1")]
        out.append([r["mode"].title(), r["setting"], *metrics, pp(r["precision_delta"], 4),
                    pp(r["recall_delta"]), r["added_tp"], r["added_fp"],
                    r["lost_tp"], r["removed_fp"], pct(r["addition_ppv"])])
    return md(["Mode", "Endpoint", "P (%)", "R (%)", "F1 (%)", "dP (pp)", "dR (pp)",
               "+TP", "+FP", "-TP", "-FP", "Added PPV (%)"], out)


def methods():
    items = records("R493_methods", panel="recovery")
    if len({r["configuration"] for r in items}) != 10:
        raise ValueError("Wrong panel")
    out = []
    for r in sorted(items, key=lambda r: -float(r["mean_F1"])):
        check(mean(float(r[e + "_F1"]) for e in ENDPOINTS), r["mean_F1"], "five")
        check(mean(float(r[e + "_rank"]) for e in ENDPOINTS), r["mean_rank"], "rank")
        out.append([r["configuration"], *[pct(r[e + "_F1"]) for e in ENDPOINTS],
                    *[pct(r[k]) for k in ("mean_F1","primary_mean_F1","dataset_balanced_F1")],
                    r["mean_rank"],r["frontier_count"]])
    return md(["Method", *ENDPOINTS, "Mean", "Primary", "Balanced", "Mean rank", "P-R fronts"],out)


def limitations():
    misses = keyed(records("R649_misses"), "endpoint")
    closure = keyed(records("R679_envelope",layer="closure",assumption="retain_f"), "endpoint")
    out = []
    for ep in ENDPOINTS:
        m, c = misses[ep,], closure[ep,]
        check(int(m["original_misses"])-int(m["recovered"])+int(m["new_misses"]),
              m["final_misses"], ep)
        out.append([ep,*[f"{int(m[k]):,}" for k in ("original_misses","recovered","new_misses","final_misses")],
                    f"{int(c['tp_added']):,}",pct(c["f1"])])
    return md(["Endpoint","Control FN","Rescued","New FN","Remaining FN",
               "Reachable FN","Optimistic F1 (%)"],out)


def transfer():
    labels = {"Zombi_70":"Zombi, 70 cases", "Zombi_10":"Zombi, 10 cases",
              "AtAlpha":"AtAlpha", "TGD":"TGD", "YGOB":"YGOB",
              "founder_24":"Doubled founders, 24", "founder_44":"Doubled founders, 44",
              "order_full24":"Segment order, 24"}
    out = []
    for r in records("R902_contrasts"):
        s, condition = r["study"], r["setting"]
        if s not in labels or condition not in ("high","all","accelerated","plain","moved"):
            continue
        name = labels[s]
        if condition not in ("high","all"):
            name += ", " + condition
        out.append([name, r["mode"].title(), r["n"], change(r,"precision"),
                    change(r,"recall"),change(r,"f1")])
    if len(out) != 16:
        raise ValueError("Incomplete selected transfer rows")
    return md(["Panel","Mode","Units","dP (pp)","dR (pp)","dF1 (pp)"],out)


def functions():
    out = []
    for r in records("R721_functional"):
        out.append([r["mode"].title(),r["metric"], f"{float(r['control']):.5f}",f"{float(r['recovery']):.5f}",
                    *[f"{int(r[k]):,}" for k in ("control_n","recovery_n","common_n","changed_shared")]])
    return md(["Mode","Measure","Control","Recovery","Scored before","Scored after","Shared","Changed"],out)


def coverage():
    out = []
    for r in sorted(records("R735_coverage"), key=lambda r: -int(r["covered"])):
        entries = [r["configuration"],f"{int(r['pairs']):,}",pct(r["coverage"])]
        for m in ("GO","EC","FAS"):
            entries.extend([f"{float(r[m]):.5f}", f"{int(r[m + '_n']):,}"])
        out.append(entries)
    return md(["Configuration","Submitted","Proteins (%)","GO","GO n","EC","EC n","FAS","FAS n"],out)


def lengths():
    cells = keyed(records("R738_contrasts",stratum="length_ratio_lt0.5"),"endpoint","unit")
    limits = keyed(records("R740_limits",axis="unequal",rule="all_missed"),"endpoint")
    data = []
    for e in ENDPOINTS:
        a = cells[e,"raw"]
        b = cells.get((e,"label"))
        c = cells[e,"species"]
        z = limits[e,]
        check(a["a_n"],z["n"],"positive count")
        data.append([e,f"{int(z['n']):,}",*[pct(a[k]) for k in ("a_control","a_recovery","a_peer",
                     "b_recovery")],pp(b["recovery_gap"]) if b else "NA",pp(c["recovery_gap"]),
                     f"{int(z['added']):,}",pp(z["delta_f1"])])
    return md(["Endpoint","Unequal n","Control","Recovery","OF-Phy","Recovery similar","Label gap (pp)",
               "Taxon gap (pp)","All missing","F1 limit gain (pp)"],data)


def gaps():
    data = keyed(records("R730_paths"), "endpoint","scope")
    result = []
    for ep in ENDPOINTS:
        row, = records("R330_scores",endpoint=ep,mode="phy")
        fields = [pp(row["delta_"+m]) for m in ("precision","recall","f1")]
        parts = [data[ep, key] for key in ("control_hit","candidate","earlier_partition",
                "connected","significant","unscored_passing","weak")]
        check(data[ep,"ineligible"]["vs_of"],0,"ineligible")
        check(sum(float(r["vs_of"]) for r in parts),data[ep,"total"]["vs_of"],ep)
        if abs(float(row["delta_recall"])-float(data[ep,"total"]["vs_of"]))>1e-8:
            raise ValueError("Recall discrepancy: " + ep)
        terms = [pp(r["vs_of"]) if abs(float(r["vs_of"]))>=.00005 else
                 ("0.00" if not float(r["vs_of"]) else pp(r["vs_of"],3)) for r in parts]
        result.append([ep,*fields,*terms])
    return md(["Endpoint","dP","dR","dF1","Called","Candidate","Earlier group",
               "Connected","Significant","Unscored","Weak"],result)


def cost():
    ratios = keyed(records("R179_ratios"), "size","mode","metric")
    summary = keyed(records("R179_summary"), "source","size","mode","metric")
    historic = keyed(records("R613_archive_summary"), "size","mode","comparator_mode","metric")
    out = []
    for mode in ("seq","phy"):
        for n in ("4","8","12"):
            wall = ratios[n,mode,"wall_s"]
            def median(source, metric):
                return float(summary[source,n,mode,metric]["median"])
            pair = [f"{median(source,'wall_s'):.1f}" for source in ("contemporary_baseline","recovery")]
            times = [float(wall[k]) for k in ("median","minimum","maximum")]
            other = historic[n,mode,"phy","wall_s"]
            out.append([n,mode.title(),*pair,"{:.3f} [{:.3f}, {:.3f}]".format(*times),
                        f"{float(ratios[n,mode,'cpu_s']['median']):.3f}",
                        f"{median('recovery','task_memory_peak_bytes') / (2**30):.2f}",
                        f"{float(ratios[n,mode,'task_memory_peak_bytes']['median']):.3f}",
                        f"{float(other['median']):.3f}"])
    return md(["Proteomes","Mode","Control s","Recovery s","Wall ratio [range]",
               "CPU ratio","Recovery GiB","Peak ratio","Earlier OF-Phy / control"],out)


def ablation():
    stages = keyed(records("R662_cells"),"endpoint","cell")
    policy = keyed(records("R757_effects",metric="f1"),"endpoint")
    data = []
    for ep in (*ENDPOINTS,"YGOB"):
        s = policy[ep,]
        values = [float(stages[ep,k]["f1"]) for k in ("original_phy","expanded_phy","phy_recovery")]
        terms = [float(s[k]) for k in ("root_filter","family","guide","satellite")]
        check(sum(terms),values[1]-values[0],"expansion")
        data.append([ep,*map(pct,values),pp(s["joint"],3),*(pp(x,3) for x in terms)])
    return md(["Endpoint","Original","Expanded","Recovery","Net","Root filter","Family","Guide","Detach"],data)


def guide_counts():
    tips = keyed(records("R761_support"),"dataset","arm")
    splits = keyed(records("R761_splits",unit="split"),"dataset","minimum")
    data = []
    for ds,name in (("ob","OrthoBench"),("qfo","QfO"),("three","Three Kingdoms"),("ygob","YGOB")):
        a,b = (tips[ds,k] for k in ("original","expanded"))
        cells = []
        for t in ("1","2","4"):
            r = splits[ds,t]
            cells.append("{shared}/{per_tree} ({retained})".format(**r))
        data.append([name,a["markers"],b["markers"],b["shared_exact_markers"],
                     a["only_one"]+" / "+b["only_one"],*cells])
    return md(["Study","Original","Expanded","Unchanged","One marker","All tips","At least 2","At least 4"],data)


def family_limits():
    values = keyed(records("R759_intervals",metric="f1"),"endpoint","contrast")
    data = []
    for ep in ("OrthoBench","SwissTrees","Three Kingdoms","YGOB"):
        cells = []
        for k in ("expansion","recovery_seq","recovery_phy","phy_vs_orthofinder"):
            r = values[ep,k]
            if r["contrasts"]!="48" or r["draws"]!="100000":
                raise ValueError("Different interval family")
            cells.append("{} [{}, {}]".format(*(pp(r[m]) for m in ("delta","low_adjusted","high_adjusted"))))
        data.append([ep,r["families"],*cells])
    return md(["Endpoint","Units","Expansion","Seq recovery","Phy recovery","Phy vs OrthoFinder-Phy"],data)


def broad():
    rows = keyed(records("R707_effects",scope="shared48"),"mode","taxa","arm","contrast","measure")
    data = []
    for m in ("seq","phy"):
        for n in ("48","49","50","51"):
            levels = [pct(rows[m,n,k,"level","f1"]["mean"]) for k in ("control","recovery","of")]
            delta = []
            for axis in ("precision","recall"):
                r = rows[m,n,"recovery","vs_control",axis]
                delta.append("{} [{}, {}]".format(*(pp(r[k]) for k in ("mean","low","high"))))
            data.append([m.capitalize(),n,*levels,*delta])
    return md(["Mode","Input taxa","Control F1","Recovery F1","OrthoFinder F1","dP","dR"],data)


def disjoint():
    exposure = keyed(records("R869_limits"),"endpoint")
    examples = keyed(records("R875_examples",protect="1",rule="clean"),"endpoint")
    controls = keyed(records("R827_scores",configuration="OrthoHMM2-Seq",arm="recovery",study="qfo"),"endpoint")
    data = []
    for e in ("VGNC","SwissTrees","TreeFam-A"):
        w,x,s = exposure[e,],examples[e,],controls[e,]
        data.append([e,*(f"{int(w[k]):,}" for k in ("cross","forced_negative","min_cross_errors")),
                     pct(s["f1"]),pct(x["f1"]),pct(w["f1_upper"])])
    return md(["Endpoint","Eligible TP","Forced FP at all TP","Error floor","Seq F1",
               "Label example F1","Upper limit"],data)


def products():
    scores = keyed(records("R883_scores"),"endpoint","arm","product")
    moves = keyed(records("R883_contrasts",before="groups",after="native"),"endpoint","arm")
    losses = keyed(records("R885_losses"),"endpoint","called","missed","other_group")
    data = []
    for e in ("VGNC","SwissTrees","TreeFam-A"):
        for arm,other,name in (("recovery","external","OrthoHMM2"),("external","recovery","OrthoFinder")):
            delta = moves[e,arm]
            if int(delta["tp_added"]) or int(delta["fp_added"]):
                raise ValueError("Calls outside reported groups")
            data.append([e,name,*(pct(scores[e,arm,k]["f1"]) for k in ("seq","groups","native")),
                         *(f"{int(delta[k]):,}" for k in ("tp_lost","fp_lost")),
                         *(f"{int(losses[e,arm,other,z]['tp']):,}" for z in ("outside","inside"))])
    return md(["Endpoint","Tool","Seq","Group","Native","TP omitted","FP omitted",
               "Unique TP outside","Unique TP inside"],data)


def representation():
    obs = keyed(records("R784_overview"),"panel","mode","arm","kind")
    effects = keyed(records("R784_effects",condition="all",contrast="recovery"),"panel","mode","kind")
    data = []
    for phase,n in (("final",70),("additional_large",10)):
        for mode in ("seq","phy"):
            for kind,title in (("one","One CPU"),("reverse","Reverse"),("genes","Rename genes"),
                               ("taxa","Rename files")):
                initial = obs[phase,mode,"control",kind]
                selected = obs[phase,mode,"recovery",kind]
                effect = effects[phase,mode,kind]
                ref = effects[phase,mode,"matched"]
                for r in (initial,selected):
                    if any(int(r[k])!=n for k in ("complete","attempts","paired")) or int(r["hits"]):
                        raise ValueError("Incomplete comparison or changed directed hits")
                    if kind=="one" and (int(r["changed_bytes"]) or int(r["calls"])):
                        raise ValueError("Repeat changed with CPU count")
                if kind=="one":
                    for metric in ("dP","dR","dF"):
                        check(float(effect[metric]),float(ref[metric]),metric)
                data.append([n,mode.capitalize(),title,initial["calls"],selected["calls"],
                             selected["F_constant_calls_changed"],
                             *(pp(effect[k],3) for k in ("dP","dR","dF"))])
    return md(["Cases","Mode","Change","Control sets","Recovery sets","Same F1","dP","dR","dF1"],data)


def overlap_yeast():
    effects = keyed(records("R1016_effects",reference="control"),"scope","mode","metric")
    changes = keyed(records("R1015_changes"),"scope","mode")
    counts = keyed(records("R1015_scores"),"scope","mode","arm")
    names = {"full":"All","drop_gene":"Omit exact genes","drop_pillar":"Omit entire pillars",
             "screen_positive":"Screen positive","screen_negative":"Screen negative"}
    data = []
    for mode in ("seq","phy"):
        for s,name in names.items():
            r = counts[s,mode,"recovery"]
            c = changes[s,mode]
            different = []
            for k in ("precision","recall","f1"):
                d = effects[s,mode,k]["delta"]
                check(float(r[k])-float(counts[s,mode,"control"][k]), float(d), k)
                different.append(pp(d,3))
            tp,fp = (float(c["added_"+k]) for k in ("tp","fp"))
            added = pct(c["marginal_precision"]) if tp+fp else "NA"
            data.append([mode.capitalize(),name,f'{int(r["pillars"]):,}',f'{int(r["positive_pairs"]):,}',
                         f"{tp:,g} / {fp:,g}",added,*different])
    return md(["Mode","Mask","Pillars","Reference pairs","New TP / FP",
               "New P (%)","dP (pp)","dR (pp)","dF1 (pp)"],data)


def composition():
    effects = keyed(records("R1028_precision"),"scope","mode")
    types = keyed(records("R1028_burden",move="added"),"scope","mode")
    classes = keyed(records("R1028_strata",screen="negative"),"scope","mode")
    data = []
    for mode in ("seq","phy"):
        for mask,label in (("full","All"),("drop_pillar","Omit matching pillars")):
            q,r,x = (source[mask,mode] for source in (effects,types,classes))
            check(float(q["within"])+float(q["composition"]),q["delta"],"precision partition")
            data.append([mode.capitalize(),label,r["fp"],r["touching_negative"],r["touching_singleton"],
                         pct(x["control_share"]),pct(x["recovery_share"]),
                         *(pp(q[k],4) for k in ("within","composition","delta"))])
    return md(["Mode","Mask","New FP","Negative","Singleton",
               "Neg. share before (%)","After (%)","Within (pp)","Shares (pp)","dP (pp)"],data)


def deployed():
    runs = keyed(records("R977_products"), "dataset", "mode")
    rows = []
    for name, label in (("ob","OrthoBench"), ("qfo","QfO"), ("three","Three Kingdoms"), ("ygob","YGOB")):
        seq, phy = (runs.pop((name, mode)) for mode in ("seq","phy"))
        if seq["proteins"] != phy["proteins"] or any(
                r["job"] == r["prior_job"] or r["cpus"] != "32" or r["match"] != "True"
                for r in (seq, phy)):
            raise ValueError("Inconsistent verification")
        rows.append([label, f'{int(seq["proteins"]):,}', seq["prior_cpus"], phy["prior_cpus"],
                     *[f'{int(r["files"]):,}' for r in (seq, phy)], f'{int(phy["trees"]):,}'])
    if runs:
        raise ValueError("Extra verification")
    return md(["Input","Proteins","Prior Seq CPUs","Prior Phy CPUs","Seq files","Phy files","Gene trees"],rows)


def startup():
    blocks = keyed(records("R978_blocks"), "block", "version")
    ratios = keyed(records("R978_ratios"), "version", "reference", "metric")
    rows = []
    if len(blocks) != 9 or len({r["job"] for r in blocks.values()}) != 9:
        raise ValueError("Unmatched startup runs")
    for metric, key, label, unit in (("wall_s","wall_s","Wall (s)",1),
                                     ("cpu_s","cpu_s","CPU (s)",1),
                                     ("task_memory_peak_bytes","task_peak_bytes","Peak (GiB)",2**30)):
        for version, ref in (("frozen","original"), ("release","original"), ("release","frozen")):
            r = ratios[version, ref, metric]
            x, y = [], []
            for b in "ABC":
                x.append(float(blocks[b,version][key])/unit)
                y.append(float(blocks[b,ref][key])/unit)
                check(x[-1]/y[-1], r[b], "startup ratio")
            low,mid,high = sorted(float(r[b]) for b in "ABC")
            mad = min(mid-low,high-mid)
            for k,v in zip(("minimum","median","maximum","mad"), (low,mid,high,mad), strict=True):
                check(v,r[k],"startup "+k)
            rows.append([label,version,ref,f"{sorted(x)[1]:.2f}", f"{sorted(y)[1]:.2f}",
                         f"{mid:.3f} [{low:.3f}, {high:.3f}]",f"{mad:.3f}"])
    return md(["Resource","Build","Reference","Build median","Reference median","Paired ratio [range]",
               "Ratio MAD"],rows)


def gene_units():
    counts = records("R1034_scores")
    index = keyed(counts,"configuration","arm","singletons")
    rows = []
    for r in counts:
        if r["singletons"]!="retain":
            continue
        method,arm = r["configuration"],r["arm"]
        q = index[method,arm,"omit"]
        for k in ("pair_precision","pair_recall","pair_f1"):
            check(q[k],r[k],k)
        both = lambda k: pct(r[k])+" / "+pct(q[k])
        rows.append((method,arm,pct(r["pair_precision"]),pct(r["pair_recall"]),
                     both("precision"),both("recall"),both("missing_genes"),both("fission")))
    if len(rows)!=11 or len(counts)!=22:
        raise ValueError("Missing partition")
    return md(("Method","Run","Pair P","Pair R","Gene P","Gene R","Missing genes",
               "Split families"),rows)


def gene_precision():
    scopes = records("R1041_scope")
    totals = keyed(records("R1040_changes",singletons="retain"),"configuration")
    bands = keyed(records("R1041_intervals",singletons="retain"),"configuration","metric")
    samples = keyed(records("R1041_signs",singletons="retain"),"configuration","analysis")
    rows = []
    for row in scopes:
        mode = row["configuration"]
        total = totals.pop((mode,))
        intervals = []
        for metric in ("pair_precision","precision"):
            r = bands[mode,metric]
            check(r["change"],total[metric],metric)
            intervals.append(pp(r["change"],3)+" ["+pp(r["low"],3)+", "+pp(r["high"],3)+"]")
        for k in ("bootstrap","omit_one"):
            data = samples[mode,k]
            if data["total"]!=("20000" if k=="bootstrap" else "70"):
                raise ValueError("Incomplete precision samples")
        rows.append((mode,total["purity_gained"],total["purity_lost"],row["lost"],
                     *intervals,samples[mode,"bootstrap"]["pair_up_gene_down"],
                     samples[mode,"omit_one"]["pair_up_gene_down"]))
    if len(rows)!=2 or totals:
        raise ValueError("Precision summaries")
    return md(("Method","Gained","Lost","Affected families","Pair P","Gene P","Draws","Omissions"),rows)


def direct_cost():
    estimates = keyed(records("R1011_resources"),"configuration","metric")
    ratios = keyed(records("R1011_ratios"),"numerator","denominator","metric")
    rows = []
    for code,label,unit in (("wall_s","Wall (min)",60),("cpu_s","CPU (h)",3600),
                            ("task_memory_peak_bytes","Peak task (GiB)",2**30)):
        for of,oh in (("Seq","Seq"),("Phy","Phy"),("Phy","Seq")):
            a,b = "OrthoFinder-"+of,"OrthoHMM2-"+oh
            r = ratios[a,b,code]
            x,y = estimates[a,code],estimates[b,code]
            for block in "ABCD":
                check(float(x[block])/float(y[block]),float(r[block]),"paired ratio")
            rows.append([label,of+" / "+oh, f'{float(x["median"])/unit:.2f}', f'{float(y["median"])/unit:.2f}',
                         f'{float(r["median"]):.3f} [{float(r["minimum"]):.3f}, {float(r["maximum"]):.3f}]',
                         f'{float(r["mad"]):.3f}',r["above_one"]])
    return md(["Resource","Mode (OF / OH)","OrthoFinder","OrthoHMM2","Paired ratio [range]",
               "Ratio MAD","Ratio > 1"],rows)


def tie_choices():
    by = keyed(records("R898_effects"), "phase", "kind", "mode", "arm", "switch")
    rows = []
    for phase, n in (("final", 70), ("additional_large", 10)):
        for mode, arm, switches in (("seq", "recovery", ["R"]), ("phy", "control", ["T"]),
                                    ("phy", "recovery", ["R", "T", "RT"])):
            for key in switches:
                direct, inverse = (by[phase, k, mode, arm, key] for k in ("matched", "genes"))
                fields = ("base_changed", "resolved_all", "original", "resolved", "induced", "remaining")
                if (any(direct[k] != inverse[k] for k in fields)
                        or any(int(r["contrasts"]) != n for r in (direct, inverse))):
                    raise ValueError("Cannot report the directions in a single row")
                rows.append([n, mode.capitalize(), arm, key, *(direct[k] for k in fields)])
    return md(["Cases", "Mode", "Arm", "Switch", "Sets different", "Sets restored",
               "Pairs different", "Resolved", "Introduced", "Remaining"], rows)


def copy_recovery():
    score = keyed(records("R816_scores"),"policy","endpoint","stage")
    calls = keyed(records("R816_audit"),"policy","stage")
    overlap = keyed(records("R816_overlap"),"policy","endpoint","label")
    rows = []
    for policy in ("observed","no_medium","no_large","neither"):
        items = []
        for ep in ENDPOINTS[1:4]:
            row = score[policy,ep,"full"]
            diff = float(row["recall"])-float(score[policy,ep,"base"]["recall"])
            joins = overlap[policy,ep,"positive"]
            items.append([policy,ep,f'{int(calls[policy,"full"]["pairs"]):,}',
                          *(pct(row[k]) for k in ("precision","recall","f1")),pp(diff),
                          joins["original_in_base"]+"/"+joins["original_joins"]])
        rows.extend(items)
    return md(["Policy","Endpoint","Pairs","P (%)","R (%)","F1 (%)","Recovery dR (pp)",
               "Original joins in base"],rows)


def error_margins():
    by = keyed(records("R974_margins"),"mode","endpoint","axis","order")
    rows = []
    for mode in ("seq","phy"):
        for ep in ENDPOINTS:
            cells = [by[mode,ep,a,k] for a in ("precision","recall") for k in ("most","least")]
            total, = {r["added_tp"] for r in cells}
            rows.append([mode.title(),ep,total,*(r["first_loss_n"] for r in cells)])
    return md(["Mode","Endpoint","New TP","P earliest","P latest","R earliest","R latest"],rows)


def pair_origins():
    by = keyed(records("R1020_routes", dataset="qfo", arm="recovery"), "route", "endpoint")
    descriptions = {"speciation": "Speciation in a tree", "conflict": "Conflict in a tree",
                    "single_copy": "Single-copy candidate", "hmm_complement": "Complementary families",
                    "hmm_island": "Isolated copies"}
    panels = ("VGNC", "SwissTrees", "TreeFam-A")
    data = []
    for name, title in descriptions.items():
        comparisons = [by[name, ep] for ep in panels]
        count, = {int(r["predicted"]) for r in comparisons}
        data.append([title, f"{count:,}", *(f'{int(r["tp"]):,} / {int(r["fp"]):,}' for r in comparisons)])
    return md(["Source with recovery", "Calls", *(ep+" TP / FP" for ep in panels)], data)


def guide_swap():
    by = keyed(records("R825_effects",metric="f1"),"medium","endpoint","contrast")
    result = []
    for level,name in (("active","On"),("inactive","Off")):
        for ep in ("VGNC","SwissTrees","TreeFam-A"):
            parts = [float(by[level,ep,k]["delta"]) for k in ("family","guide","total")]
            check(parts[0]+parts[1],parts[2],"guide contrast")
            result.append([name,ep,*(pp(v,3) if v else "0" for v in parts)])
    return md(["Medium split","Endpoint","Families","Guide","Combined"],result)


CARDS = dict(direct_cost=direct_cost,
             gene_precision=gene_precision,
             gene_units=gene_units,
             startup=startup,
             deployed=deployed,
             composition=composition,
             funnel=funnel, secondary=secondary, principal=principal, methods=methods, limitations=limitations,
             guide_swap=guide_swap,tie_choices=tie_choices,error_margins=error_margins,
             copy_recovery=copy_recovery,pair_origins=pair_origins,
             disjoint=disjoint,products=products,representation=representation,
             ablation=ablation,guide_counts=guide_counts,family_limits=family_limits,
             transfer=transfer, overlap_yeast=overlap_yeast, broad=broad, functions=functions, coverage=coverage, lengths=lengths, cost=cost, gaps=gaps)


def render(name):
    return f"<!-- {name} -->\n{CARDS[name]()}\n<!-- /{name} -->"


def verify(doc):
    for name in CARDS:
        if (doc.count(render(name)) != 1 or doc.count(f"<!-- {name} -->") != 1
                or doc.count(f"<!-- /{name} -->") != 1):
            raise ValueError("Missing or changed report card: " + name)


def run():
    verify((HERE / "REPORT.md").read_text())
    print("Verified",len(CARDS),"report tables")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--show", choices=CARDS)
    args = parser.parse_args()
    if args.show:
        print(render(args.show))
    else:
        run()
