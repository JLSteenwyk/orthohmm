"""R484. Attribute all founder-challenge changes, without selecting on them."""
from collections import Counter,defaultdict
from pathlib import Path
import os
import sys

from common import HERE,REC,PHY,digest,read,timed,write
from panel import rows
from report import table


def verified(folder,stamp):
    p = folder/"verified.json"
    meta = read(p)
    if digest(p)!=stamp or any(digest(folder/k)!=v for k,v in meta["files"].items()):
        raise ValueError("Input verification failed")
    return meta


def decode(rows_,known):
    result = {}
    for row in rows_:
        for gene in row["genes"].split(","):
            if gene not in known or gene in result:
                raise ValueError("Unmatched or duplicate gene")
            result[gene] = row["source_family"]
    if result.keys()!=known.keys():
        raise ValueError("Missing gene")
    return result


def trace(root,known):
    old = root/"control/out"/PHY
    new = root/"phy/out"/PHY
    path = "orthohmm_root_hogs.tsv"
    a,b = [decode(rows(f/path),known) for f in (old,new)]
    event = {}
    observed = set()
    ledger = new/"orthohmm_recovery.tsv"
    for row in rows(ledger):
        k = row["recovery_family"]
        label = row["evidence"]
        for gene in row["genes"].split(","):
            if (gene in observed or a[gene]!=row["source_family"] or b[gene]!=k or
                    event.setdefault(k,label)!=label):
                raise ValueError("Inconsistent intervention")
            observed.add(gene)
    if {k for k in a if a[k]!=b[k]}!=observed:
        raise ValueError("Unexplained change")
    return a,b,event,{key:digest(f) for key,f in (("prior",old/path),("final",new/path),("events",ledger))}


def read_pairs(root,tag,origins,stamp):
    folder = root/tag
    path = folder/"out"/PHY/"orthohmm_pairwise_orthologs.tsv"
    audit = folder/"audit.json"
    if digest(audit)!=stamp["audit"] or digest(path)!=read(audit)["outputs"][path.name]:
        raise ValueError("Native results changed")
    result = set()
    for row in rows(path):
        a,b = row["gene_a"],row["gene_b"]
        key = tuple(sorted((a,b)))
        if (origins[a][1]!=row["species_a"] or origins[b][1]!=row["species_b"] or
               origins[a][1]==origins[b][1] or key in result):
            raise ValueError("Invalid relationship")
        result.add(key)
    return result


def explain(calls,goal,source,final,event,origins,history):
    founders = defaultdict(set)
    for g,(index,taxon,locus,copy) in origins.items():
        founders[source[g]].add((index,locus))
    groups = defaultdict(Counter)
    for direction,pairs in (("added",calls[1]-calls[0]),("removed",calls[0]-calls[1])):
        for a,b in pairs:
            i,x,f,u = origins[a]
            j,y,g,v = origins[b]
            correct = (a,b) in goal
            if correct!=(i==j and f==g and (u is None or v is None or u==v)):
                raise ValueError("Different event labeling")
            if source[a]==source[b]:
                channel = "same_source"
            else:
                if final[a]!=final[b] or direction=="removed":
                    raise ValueError("Missing cross-source allocation")
                channel = event[final[a]]
            if i!=j:
                relation,stem = "unrelated","NA"
            else:
                h = history[i]
                relation = "same" if f==g else "different"
                stem = str(h.get("stem","NA"))
            mixed = int(len(founders[source[a]])>1)+int(len(founders[source[b]])>1)
            bin_ = (direction,channel,stem,relation,bool(mixed))
            groups[bin_]["tp" if correct else "fp"]+=1
    return groups


def study(meta,dest,inputs,targets):
    out,artifacts = [],[]
    for row in rows(HERE/"R465_jobs.tsv"):
        ds = row["dataset"]
        folder = REC/("results/R465-"+ds)
        if meta["inputs"][ds]!=row["sha256"]:
            raise ValueError("Changed panel")
        receipt = verified(folder,row["sha256"])
        pre = verified(REC/("results/R464-"+ds),receipt["source"])
        if len(pre["cases"])!=2:
            raise ValueError("Incomplete rates")
        for item in pre["cases"]:
            root = folder/item["parent"]
            tag = {k:item[k] for k in ("taxa","condition","seed")}
            name = item["parent"]
            match = targets.pop(name)
            path = Path(item["truth"]).parents[1]/"histories.json"
            if (digest(path)!=item["history"] or digest(item["truth"])!=item["truth_sha256"]):
                raise ValueError("Founder inputs changed")
            history = read(path)
            origins = {g:(h["index"],*value) for h in history for g,value in h["origins"].items()}
            goal = {tuple(p) for p in read(item["truth"])["ortholog_pairs"]}
            a,b,event,ledger = trace(root,origins)
            artifacts.append(dict(**tag,case=name,**ledger))
            calls = [read_pairs(root,v,origins,receipt["proofs"][name][v]) for v in ("control","phy")]
            counts = Counter()
            for (direction,channel,stem,relation,mixed),n in sorted(
                    explain(calls,goal,a,b,event,origins,history).items()):
                out.append(dict(**tag,case=name,direction=direction,channel=channel,
                                stem=stem,origin=relation,source_mixed=mixed,tp=n["tp"],fp=n["fp"]))
                counts[direction+"_fp"]+=n["fp"]
                counts[direction+"_tp"]+=n["tp"]
            for k,other in (("added_fp","added_fp"),("added_tp","added_tp"),
                            ("lost_tp","removed_tp"),("removed_fp","removed_fp")):
                if int(match[k])!=counts[other]:
                    raise ValueError("Different attribution")
        inputs[ds]=row["sha256"]
    if len(artifacts)!=24 or targets:
        raise ValueError("Missing cases")
    table(dest/"attribution.tsv",out)
    table(dest/"artifacts.tsv",artifacts)


def run(dest):
    dest.mkdir()
    job, = rows(HERE/"R466_jobs.tsv")
    base = REC/"results/R466-challenge"
    meta = verified(base,job["sha256"])
    targets = {r["case"]:r for r in rows(base/"strata.tsv")
       if r["block"]=="all" and r["endpoint"]=="native" and r["method"]=="recovery" and r["baseline"]=="control"}
    clock,inputs = {},{}
    with timed(clock,"audit"):
        study(meta,dest,inputs,targets)
    write(dest/"verified.json",dict(dataset="challenge",clock=clock,job=os.environ["SLURM_JOB_ID"],
            code=digest(__file__),reference=job["sha256"],inputs=inputs,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
