"""R1035. Independent per-gene and per-pair checks of the definition analysis."""
from collections import Counter, defaultdict
from math import comb, fsum, log2
import re

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records


MEASURES = ("missing_groups","missing_genes","fusion","fission","recall","precision","entropy")
RATES = ("pair_recall","pair_precision","pair_f1")
EFFECTS = MEASURES+RATES+("self_credit","assignment_credit")
SPLITS = dict(OF3_Align_ST=[10,12,14,16],OF3_DB=[28,107],OF3_Linear=[1])


def boundaries():
    initial = keyed(records("R1033_panels",source="article"),"configuration")
    second = keyed(records("R1037_panels"),"configuration")
    cells = keyed(records("R1037_joins"),"configuration","first")
    for name,ids in SPLITS.items():
        src = initial.pop((name,))
        dst = second.pop((name,))
        if (src["reason"]!="malformed;unknown" or src["prediction"]!=dst["prediction"] or
                dst["reason"]!="eligible" or dst["species"]!="15" or src["rows"]!=dst["physical"]
                or dst["groups"]!=dst["rows"] or dst["overlap"]!="0" or dst["unknown"]!="0"
                or dst["malformed"]!="0" or int(dst["joins"])!=len(ids)
                or int(dst["groups"])+len(ids)!=int(src["rows"])):
            raise ValueError("Continuation audit mismatch")
        for i in ids:
            r = cells.pop((name,str(i)))
            if (int(r["last"])!=i+1 or int(r["width"])!=32759 or not 0<int(r["continued"])<32759
                    or any(not re.fullmatch("[0-9a-f]{64}",r[k]) for k in ("left","right","joined"))):
                raise ValueError("Continued cell checksum or range")
    if initial or second or cells:
        raise ValueError("Unevaluated cell or sheet")


def rates(data,sizes,omit,exclude,mask):
    # Expand only labelled genes. Their siblings outside the label need counts, not IDs.
    groups = defaultdict(list)
    families = defaultdict(set)
    for r in data:
        i,k,w = int(r["unit"]),int(r["group"]),int(r["size"])
        if omit and w==1:
            continue
        if mask:
            w -= int(r["masked"])
        if exclude:
            w -= int(r["extra"])
        groups[i] += [(k,w)]*int(r["hit"])
        families[k].add(i)
    found,fused,split = 0,0,0
    missing,purity,recall,entropy,with_self = [],[],[],[],[]
    tp,wrong,den = [],[],[]
    for i,n in sizes.items():
        pairs = groups[i]
        count = Counter(k for k,w in pairs)
        n_found = len(pairs)
        found += bool(n_found)
        fused += any(families[k]!={i} for k in count)
        split += len(count)>1
        missing.append(n-n_found)
        p = fsum(count[k]/w for k,w in pairs)
        r = sum(count[k] for k,w in pairs)
        purity.append(n*p/n_found if pairs else 0.)
        recall.append(r/n_found if pairs else 0.)
        with_self.append(r/n)
        all_labels = [k for k,w in pairs]+[None]*(n-n_found)
        incidence = Counter(all_labels)
        entropy.append(fsum(log2(n/incidence[k]) for k in all_labels)/log2(n))

        tp.append(sum(comb(v,2) for v in count.values())/(n-1))
        wrong.append(sum(w-count[k] for k,w in pairs)/(n-1))
        den.append(comb(n,2)/(n-1))
    total,nref = sum(sizes.values()),len(sizes)
    t,predicted = fsum(tp),fsum(tp)+fsum(wrong)
    x,y = t/fsum(den),fsum(recall)/total
    p = t/predicted if predicted else 0.
    return dict(missing_groups=1-found/nref,missing_genes=sum(missing)/total,
                fusion=fused/nref,fission=split/nref,recall=y,precision=fsum(purity)/total,
                entropy=fsum(entropy)/total,pair_recall=x,pair_precision=p,
                pair_f1=2*t/(fsum(den)+predicted),self_credit=fsum(with_self)/total-x,
                assignment_credit=y-fsum(with_self)/total)


def verify(data):
    index = {}
    for row in data:
        key = tuple(row[k] for k in ("configuration","arm","singletons"))
        if key in index:
            raise ValueError("Repeated score")
        index[key] = row
    effects = keyed(records("R1034_deltas"),"configuration","arm","singletons","contrast")
    for (name,arm,setting),a in index.items():
        pairs = {}
        if setting=="omit":
            pairs["omit_minus_retain"] = index[name,arm,"retain"]
        if arm=="recovery":
            pairs["recovery_minus_control"] = index[name,"control",setting]
            pairs["recovery_minus_OF_Phy"] = index["OrthoFinder-Phy","external",setting]
        for contrast,b in pairs.items():
            change = effects.pop((name,arm,setting,contrast))
            for k in EFFECTS:
                check(float(a[k])-float(b[k]),change[k],contrast)
                if contrast=="omit_minus_retain" and k in RATES:
                    check(0,change[k],"singleton pair change")
    if effects or len(data)!=22:
        raise ValueError("Unverified contrast")


def run():
    boundaries()
    sizes = {int(r["unit"]):int(r["n"]) for r in records("R1033_families")}
    by_arm = defaultdict(list)
    for group in ("R1033","R1037"):
        for row in records(group+"_cells"):
            by_arm[row["configuration"],row["arm"]].append(row)
    current = records("R1034_scores")
    verify(current)
    known = keyed(records("R827_scores",endpoint="OrthoBench"),"configuration","arm")
    observations,review = [],[]
    for r in current:
        name,arm,mode = r["configuration"],r["arm"],r["singletons"]
        base = known[name,arm]
        calc = rates(by_arm[name,arm],sizes,mode=="omit",False,True)
        if (base["overlap"]!="0" or mode not in ("omit","retain")
                or base["counts_sha"]!=r["counts_sha"]):
            raise ValueError("Different partition or pair record")
        for k in RATES:
            check(calc[k],base[k[5:]],"original")
        for k in EFFECTS:
            check(calc[k],r[k],k)
        observations.append(dict(configuration=name,arm=arm,singletons=mode,
                                 units=len(sizes),genes=sum(sizes.values()),matches=len(EFFECTS)))
    for (name,arm),r in known.items():
        if bool(by_arm.get((name,arm)))!=bool(r["overlap"]=="0"):
            raise ValueError("Partition scope")
    printed = keyed(records("R1033_printed"),"configuration")
    observed = keyed(records("R1034_article"),"configuration","species_in_size","apply_mask","metric")
    for name in SPLITS:
        for n in ("15","12"):
            for mask in ("1","0"):
                calc = rates(by_arm[name,"published"],sizes,False,n=="12",mask=="1")
                failed = []
                for k in MEASURES:
                    item = observed.pop((name,n,mask,k))
                    x = calc[k]*(100 if k!="entropy" else 1)
                    reference = float(printed[name,][k])
                    check(item["printed"],reference,"reference")
                    check(item["observed"],x,"measurement")
                    check(item["difference"],x-reference,"difference")
                    mismatch = abs(x-reference)>.000500000001
                    check(item["agreement"],int(not mismatch),"agreement")
                    if mismatch:
                        failed.append(k)
                review.append(dict(configuration=name,species_in_size=n,apply_mask=mask,
                                   measures=len(MEASURES),agree=len(MEASURES)-len(failed),
                                   different=";".join(failed) or "none"))
    if observed:
        raise ValueError("Unexpected article results")
    table(HERE/"R1035_checks.tsv",observations)
    table(HERE/"R1035_references.tsv",review)
