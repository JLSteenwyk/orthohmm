"""R670: audit all raw calls on the labelled universe, not an ensemble method."""
from collections import Counter
from common import HERE
from panel import ENDPOINTS, rows
from report import table


OUR = ("OrthoHMM2-Seq","OrthoHMM2-Phy")
LABELS = ("positive","false_call")
CODES = {(0,0):"uncalled",(0,1):"gained",(1,0):"lost",(1,1):"retained"}


def unpack(items):
    dist = {}
    for r in items:
        a,b,i,n,k = (int(r[x]) for x in ("control","recovery","other_mask","supporting","count"))
        t = r["kind"]
        key = t,a,b,i
        if ((a,b) not in CODES or t not in LABELS or not 0<=i<256 or n!=i.bit_count() or k<1 or
                key in dist or (t=="false_call" and not (a or b or i))):
            raise ValueError("Invalid joint call inventory")
        dist[key] = k
    return dist


def totals(dist,bits):
    # Per-endpoint raw relationships: these are not the reported weighted
    # or macro measures. The false universe is just the union of false calls.
    result = []
    for bit,name in enumerate(bits):
        count = {t:sum(n for (label,a,b,m),n in dist.items() if label==t and m>>bit&1) for t in LABELS}
        total = sum(n for (label,a,b,m),n in dist.items() if label=="positive")
        result.append((name,(count["positive"],count["false_call"],total-count["positive"])))
    return result


def intersections(dist,bits):
    for bit,name in enumerate(bits):
        shared = Counter()
        for (t,a,b,m),n in dist.items():
            tag = "tp" if t=="positive" else "fp"
            peer = bool((m>>bit)&1)
            shared[("both" if b and peer else "recovery_only" if b else "other_only" if peer else "neither")+"_"+tag]+=n
            if not a and b and peer:
                shared["gain_also_other_"+tag]+=n
        yield dict(other=name,**{k+"_"+m:shared[k+"_"+m] for k in
            ("both","recovery_only","other_only","gain_also_other") for m in ("tp","fp")},
            both_missed=shared["neither_tp"])


def spectrum(dist):
    freq = Counter()
    for (t,a,b,m),n in dist.items():
        freq[t,CODES[a,b],m.bit_count()] += n
    for t in LABELS:
        for state in CODES.values():
            counts = [freq[t,state,k] for k in range(9)]
            yield dict(kind=t,transition=state,total=sum(counts),any_peer=sum(counts[1:]),
                       all_peers=counts[8],no_peers=counts[0],**{f"n{k}":v for k,v in enumerate(counts)})


def run():
    # The bit assignment follows R667 inventory order, independently
    # verified against scores for every method, endpoint, and mode.
    bits = tuple(r["configuration"] for r in rows(HERE/"R667_inventory.tsv") if r["study"]=="ob")
    if len(bits)!=8 or len(set(bits))!=8:
        raise ValueError("Unexpected reference roster")
    parsed = list(rows(HERE/"R668_agreement.tsv"))
    scores = {(r["endpoint"],r["configuration"],r["arm"]):tuple(int(r[k]) for k in ("tp","fp","fn"))
              for r in rows(HERE/"R668_scores.tsv")}
    original = {(r["endpoint"],r["mode"]):r for r in rows(HERE/"R493_deltas.tsv")}
    compare = {(r["endpoint"],r["mode"]):r for r in rows(HERE/"R330_scores.tsv")}
    if len(scores)!=60 or {r["endpoint"] for r in parsed}!=set(ENDPOINTS):
        raise ValueError("Missing observations")
    summary, pairs = [],[]
    for e in ENDPOINTS:
        truth = None
        for method in OUR:
            mode = method.split("-")[-1].lower()
            dist = unpack(r for r in parsed if (r["endpoint"],r["configuration"])==(e,method))
            margin = Counter()
            for (t,a,b,m),n in dist.items():
                if t=="positive" or m:
                    margin[t,m] += n
            if truth is not None and margin!=truth:
                raise ValueError("Comparator calls differ between analyses")
            truth = margin
            side = dict(endpoint=e,configuration=method)
            for key,calls in totals(dist,bits):
                if calls!=scores[e,key,"external"]:
                    raise ValueError("Bit assignment disagrees with direct scores")
            for row in spectrum(dist):
                t = "tp" if row["kind"]=="positive" else "fp"
                change = row["transition"]
                if change!="uncalled":
                    label = dict(retained="retained",gained="added",lost="lost" if t=="tp" else "removed")[change]
                    if int(original[e,mode][label+"_"+t])!=row["total"]:
                        raise ValueError("Wrong transition")
                summary.append(dict(**side,**row))
            for r in intersections(dist,bits):
                if r["other"]=="OrthoFinder-"+mode.capitalize():
                    check = compare[e,mode]
                    for ours,theirs in (("both_tp","retained_tp"),("both_fp","retained_fp"),
                                        ("recovery_only_tp","added_tp"),("recovery_only_fp","added_fp"),
                                        ("other_only_tp","lost_tp"),("other_only_fp","removed_fp"),
                                        ("both_missed","both_missed")):
                        if r[ours]!=int(check[theirs]):
                            raise ValueError("Disagreement with R330")
                tp,fp,fn = scores[e,method,"recovery"]
                if (r["both_tp"]+r["recovery_only_tp"]!=tp or
                        r["both_fp"]+r["recovery_only_fp"]!=fp or
                        r["other_only_tp"]+r["both_missed"]!=fn):
                    raise ValueError("Wrong comparator intersection")
                pairs.append(dict(**side,**r))
    table(HERE/"R670_spectrum.tsv",summary)
    table(HERE/"R670_overlaps.tsv",pairs)


if __name__=="__main__":
    run()
