"""Independent seed clusters, not pairs or reused conditions, are the sampling units."""
from collections import Counter
import numpy as np
from common import HERE
from panel import rows
from report import table

MEASURES = ("precision", "recall", "f1", "coverage", "false_positive_rate", "false_negative_rate",
            "fragmented", "merged", "singletons", "groups", "predicted_pairs", "tp", "fp", "fn")
PAIRS = ("added_tp", "added_fp", "removed_tp", "removed_fp")


def bootstrap(control, selected, draws=20000):
    # shape: seed x paired condition x metric. Each condition has equal
    # weight and stays with every other condition under the same seed.
    if control.shape != selected.shape or len(control.shape) != 3 or len(control) < 2:
        raise ValueError("Need complete, balanced seed clusters")
    n = len(control)
    a, b = control.mean(axis=1), selected.mean(axis=1)
    d = b-a
    idx = np.random.default_rng(61125).integers(n, size=(draws, n))
    lo, hi = np.quantile(d[idx].mean(axis=1), [.025, .975], axis=0)
    omit = (d.sum(axis=0)-d)/(n-1)
    return dict(control=a.mean(axis=0), selected=b.mean(axis=0), delta=d.mean(axis=0),
                low=lo, high=hi, decrease_seeds=(d < 0).sum(axis=0),
                deletion_low=omit.min(axis=0), deletion_high=omit.max(axis=0))


def read_scores(name, mode):
    data = {}
    for r in rows(HERE/(name+"_scores.tsv")):
        if r["mode"] != mode:
            continue
        key = int(r["seed"]),r["condition"]
        if key in data or r["status"]!="complete":
            raise ValueError("Duplicate or incomplete confirmation")
        data[key] = r
    return data


def summarize(label, source, selected, mode, n, k):
    a = read_scores(source,mode)
    b = read_scores(selected,mode)
    paired = {(int(r["seed"]),r["condition"]):r for r in rows(HERE/(selected+"_paired.tsv"))
              if r["mode"] == mode}
    seeds = sorted({s for s,c in a})
    conditions = sorted({c for s,c in a})
    order = [(s,c) for s in seeds for c in conditions]
    if (len(seeds),len(conditions)) != (n,k) or set(order) != a.keys() or a.keys()!=b.keys() or a.keys()!=paired.keys():
        raise ValueError("Unbalanced seed by condition design")
    for key, diff in paired.items():
        if a[key]["truth_sha256"] != b[key]["truth_sha256"]:
            raise ValueError("Different truth")
        for v in ("precision","recall","f1","tp","fp","fn"):
            if float(b[key][v])-float(a[key][v])!=float(diff["d_"+v]):
                raise ValueError("Incorrect paired contrast")
    av, bv = [np.array([[float(t[i][key]) for key in MEASURES] for i in order]).reshape(n,k,-1)
              for t in (a,b)]
    stats = bootstrap(av,bv)
    data = [dict(panel=label,mode=mode,seeds=n,conditions=k,metric=metric,
                 **{key:value[j] for key,value in stats.items()}) for j,metric in enumerate(MEASURES)]
    out = []
    for case in ["all",*conditions]:
        keys = [key for key in order if case == "all" or key[1]==case]
        counts = {x:sum(int(paired[key][x]) for key in keys) for x in PAIRS}
        retained = {v:sum(int(a[key][v]) for key in keys)-counts["removed_"+v] for v in ("tp","fp")}
        for v in retained:
            if retained[v]+counts["added_"+v] != sum(int(b[key][v]) for key in keys):
                raise ValueError("Pair ledger")
        nadd = counts["added_tp"]+counts["added_fp"]
        out.append(dict(panel=label,mode=mode,condition=case,n=len(keys),retained_tp=retained["tp"],
               retained_fp=retained["fp"],**counts,marginal_precision=counts["added_tp"]/nadd if nadd else None,
               **{"d_"+metric:np.mean([float(paired[key]["d_"+metric]) for key in keys])
                  for metric in ("precision","recall","f1")}))
    return data,out


def concentration():
    details = [r for f in ("R156","R157") for r in rows(HERE/f"{f}_history.tsv")
               if r["stage"] in ("final","additional_large")]
    result = []
    for stage in ("final","additional_large"):
        for mode in ("seq","phy"):
            base = [r for r in details if r["mode"]==mode and r["stage"]==stage]
            for change in ("added","removed"):
                for correct in ("0","1"):
                    counts = Counter()
                    for r in base:
                        if r["category"]!=change or r["ortholog"]!=correct:
                            continue
                        counts[r["condition"],r["seed"],r["family"]] += int(r["relationships"])
                    total = sum(counts.values())
                    peak = max(counts.values(),default=0)
                    result.append(dict(panel=stage,mode=mode,category=change,ortholog=correct,
                         case_families=len(counts),relationships=total,peak=peak,
                         max_share=peak/total if total else None,
                         example_peak=":".join(min(i for i in counts if counts[i]==peak)) if total else None))
    return result


def main():
    data, out = [],[]
    for mode in ("seq","phy"):
        for panel,a,b,n,k in (("final","R149","R150",10,7),("additional_large","R151","R152",5,2)):
            d,p = summarize(panel,a,b,mode,n,k)
            data.extend(d)
            out.extend(p)
    shares = concentration()
    for row in shares:
        matching, = (o for o in out if o["panel"]==row["panel"] and o["mode"]==row["mode"] and o["condition"]=="all")
        if matching[row["category"]+("_tp" if row["ortholog"]=="1" else "_fp")] != row["relationships"]:
            raise ValueError("History and ledger differ")
    table(HERE/"R166_clusters.tsv",data)
    table(HERE/"R166_changes.tsv",out)
    table(HERE/"R166_concentration.tsv",shares)


if __name__ == "__main__":
    main()
