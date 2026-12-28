"""R1034. Gene-overlap sensitivity; never replace the OrthoBench pair score."""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import fsum, log

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records


METRICS = ("missing_groups","missing_genes","fusion","fission","recall","precision","entropy")
PAIR = ("pair_recall","pair_precision","pair_f1")
GAP = ("self_credit","assignment_credit")
ARTICLE = ("OF3_Align_ST","OF3_DB","OF3_Linear")


def calculate(counts, sizes, masked, all_species, singletons):
    # A field can be uncertain for one reference and certain for a different one.
    # Adjust the precision denominator only within the affected reference.
    cells = defaultdict(list)
    inventory = {}
    labels = defaultdict(set)
    assigned = defaultdict(int)
    occupied = defaultdict(int)
    uncertain = defaultdict(int)
    for r in counts:
        i,g,n,a,b,u,x = [int(r[k]) for k in ("unit","group","n","hit","size","masked","extra")]
        if (i not in sizes or sizes[i][0]!=n or g<1 or not 1<=a<=n or min(x,u)<0
                or a+x+u>b or u>sizes[i][1] or i in labels[g]
                or inventory.setdefault(g,(b,x))!=(b,x)):
            raise ValueError("Invalid membership cell")
        assigned[i] += a
        uncertain[i] += u
        occupied[g] += a
        if assigned[i]>n or uncertain[i]>sizes[i][1]:
            raise ValueError("Inconsistent partition")
        labels[g].add(i)
        if singletons or b!=1:
            cells[i].append((g,a,b-u*masked-x*(not all_species)))
    if not counts:
        raise ValueError("No intersecting groups")
    if any(occupied[g]>b-x for g,(b,x) in inventory.items()):
        raise ValueError("Overfull group")
    merged = {i for members in labels.values() if len(members)>1 for i in members}
    nref = len(sizes)
    total = sum(n for n,_ in sizes.values())
    missing = absent = split = 0
    gain_self = gain_missing = recall = precision = F(0)
    tp = fp = fn = F(0)
    diversity,detail = [],[]
    for i,(n,_) in sorted(sizes.items()):
        row = cells[i]
        m = sum(a for _,a,b in row)
        t = sum(a*a for _,a,b in row)
        if m>n or n<2:
            raise ValueError("Reference count")
        missing += m==0
        absent += n-m
        split += len(row)>1
        if m:
            recall += F(t,m)
            precision += F(n,m)*sum(F(a*a,b) for _,a,b in row)
            gain_missing += F((n-m)*t,n*m)
        gain_self += F(n*m-t,n*(n-1))
        probs = [a/n for _,a,_ in row]+[(n-m)/n]
        diversity.append(-n*fsum(q*log(q) for q in probs if q)/log(n))

        hits = (t-m)//2
        errors = sum(a*(b-a) for _,a,b in row)
        lost = n*(n-1)//2-hits
        weight = F(1,n-1)
        tp += weight*hits
        fp += weight*errors
        fn += weight*lost
        detail.append([float(hits),float(errors),float(lost),float(weight)])
    r = tp/(tp+fn)
    p = tp/(tp+fp) if tp+fp else F(0)
    f = 2*tp/(2*tp+fp+fn)
    if 2*(tp+fn)!=total or r*total + gain_self + gain_missing != recall:
        raise ValueError("Recall decomposition")
    return dict(missing_groups=missing/nref,missing_genes=absent/total,
                fusion=len(merged)/nref,fission=split/nref,recall=float(recall/total),
                precision=float(precision/total),entropy=fsum(diversity)/total,
                pair_recall=float(r),pair_precision=float(p),pair_f1=float(f),
                self_credit=float(gain_self/total),assignment_credit=float(gain_missing/total),
                counts_sha=sha256(json.dumps(detail).encode()).hexdigest())


def scope():
    refs = records("R1033_families")
    sizes = {int(r["unit"]):(int(r["n"]),int(r["mask"])) for r in refs}
    if (len(refs)!=70 or set(sizes)!=set(range(1,71)) or
            tuple(map(sum,zip(*sizes.values())))!=(1895,84)):
        raise ValueError("Reference inventory")
    panel = records("R1033_panels",source="local")+records("R1037_panels")
    known = keyed(records("R827_scores",study="ob"),"configuration","arm")
    printed = keyed(records("R1033_printed"),"configuration")
    if len(panel)!=15 or len(known)!=12 or set(printed)!={(m,) for m in ARTICLE}:
        raise ValueError("Input coverage")
    data = defaultdict(list)
    for row in records("R1033_cells")+records("R1037_cells"):
        data[row["source"],row["configuration"],row["arm"]].append(row)
    result = []
    for s in panel:
        source,name,arm = s["source"],s["configuration"],s["arm"]
        row = dict(source=source,configuration=name,arm=arm)
        ref = known.pop((name,arm)) if source=="local" else printed.pop((name,))
        if source=="local" and (s["species"]!="12" or s["outside"]!="0"
                or any(ref[k]!=s[k] for k in ("prediction","groups","assigned","overlap"))):
            raise ValueError("Changed membership input")
        cells = data.pop((source,name,arm),[])
        if s["reason"]!="eligible":
            if cells or source=="local" and not int(ref["overlap"]):
                raise ValueError("Invalid exclusion")
            continue
        if not cells or int(s["overlap"]) or any(int(r["group"])>int(s["groups"]) for r in cells):
            raise ValueError("Not a partition")
        result.append((row,sizes,cells,ref))
    if known or printed or data:
        raise ValueError("Unmatched evidence")
    return result


def assessments(items):
    scores,article = [],[]
    for key,sizes,cells,ref in items:
        if key["source"]=="local":
            for keep in (True,False):
                result = calculate(cells,sizes,True,True,keep)
                if result["counts_sha"]!=ref["counts_sha"]:
                    raise ValueError("R827 family mismatch")
                for k in PAIR:
                    check(result[k],ref[k[5:]],k)
                scores.append(dict(**key,singletons="retain" if keep else "omit",**result))
        elif key["source"]=="article":
            for full in (True,False):
                for mask in (True,False):
                    result = calculate(cells,sizes,mask,full,True)
                    for k in METRICS:
                        printed = float(ref[k])
                        observed = result[k]*(1 if k=="entropy" else 100)
                        article.append(dict(configuration=key["configuration"],species_in_size=15 if full else 12,
                                            apply_mask=int(mask),metric=k,observed=observed,
                                            printed=printed,difference=observed-printed,
                                            agreement=int(abs(observed-printed)<=.0005+1e-12)))
        else:
            raise ValueError("Source label")
    return scores,article


def differences(scores):
    index = {(r["configuration"],r["arm"],r["singletons"]):r for r in scores}
    def change(a,b,contrast):
        return dict(configuration=a["configuration"],arm=a["arm"],singletons=a["singletons"],
                    contrast=contrast,**{k:a[k]-b[k] for k in METRICS+PAIR+GAP})
    for row in scores:
        method,arm,status = row["configuration"],row["arm"],row["singletons"]
        if status=="omit":
            yield change(row,index[method,arm,"retain"],"omit_minus_retain")
        if arm=="recovery":
            yield change(row,index[method,"control",status],"recovery_minus_control")
            yield change(row,index["OrthoFinder-Phy","external",status],"recovery_minus_OF_Phy")


def run():
    scores,published = assessments(scope())
    table(HERE/"R1034_scores.tsv",scores)
    if published:
        table(HERE/"R1034_article.tsv",published)
    table(HERE/"R1034_deltas.tsv",list(differences(scores)))
