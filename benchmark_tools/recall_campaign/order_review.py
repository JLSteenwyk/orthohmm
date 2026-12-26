"""R487. Re-read every CLI result; contrast order and sampling on matched gene IDs."""
from collections import Counter,defaultdict
from itertools import combinations
import os
import sys
import numpy as np

import order_controls as trial
from common import HERE,REC,PHY,digest,read,timed,write
from panel import rows
from partial_review import source
from marker_contrast import interval
from report import table

MEASURES = ("precision","recall","f1","coverage")
SCOPES = ("full24","sparse12","shared12")
KINDS = ("plain","moved")
ARMS,MODES = trial.ARMS,trial.MODES


def pairs(root,mode,owners):
    """Read independently of the production score converters."""
    out = root/"out"
    result = set()
    if mode=="phy":
        for r in rows(out/PHY/"orthohmm_pairwise_orthologs.tsv"):
            a,b = (r["gene_"+k] for k in ("a","b"))
            pair = tuple(sorted((a,b)))
            if (pair in result or owners[a]==owners[b] or
                    owners[a]!=r["species_a"] or owners[b]!=r["species_b"]):
                raise ValueError("Malformed native call")
            result.add(pair)
    elif mode=="seq":
        seen = set()
        with (out/"orthohmm_orthogroups.txt").open() as stream:
            for line in stream:
                name,*genes = line.split()
                if not genes or not name.endswith(":") or len(set(genes)-seen)!=len(genes):
                    raise ValueError("Incomplete group or repeated gene")
                seen.update(genes)
                result.update((a,b) for a,b in combinations(sorted(genes),2) if owners[a]!=owners[b])
        if seen!=owners.keys():
            raise ValueError("Missing genes")
    else:
        raise ValueError("Invalid configuration")
    return result


def restrict(keys,genes):
    return {(a,b) for a,b in keys if a in genes and b in genes}


def counts(keys,truth,owners):
    sizes = Counter(owners.values())
    total = (len(owners)**2-sum(v*v for v in sizes.values()))//2
    tp,fp,fn = len(keys&truth),len(keys-truth),len(truth-keys)
    tn = total-tp-fp-fn
    if not keys or not truth or tn<0 or not tn+fp:
        raise ValueError("No comparable scoring universe")
    return dict(genes=len(owners),tp=tp,fp=fp,fn=fn,tn=tn,calls=len(keys),precision=tp/len(keys),
             recall=tp/len(truth),f1=2*tp/(len(keys)+len(truth)),fnr=fn/len(truth),fpr=fp/(tn+fp),
             coverage=len({g for pair in keys for g in pair})/len(owners))


def delta(a,b,truth):
    x,y = a&truth,b&truth
    return dict(retained_tp=len(x&b),retained_fp=len(a&b-truth),
                added_tp=len(y-a),added_fp=len(b-a-truth),
                lost_tp=len(x-b),removed_fp=len(a-b-truth))


def recheck(index):
    generation = trial.design
    seed = generation.SEEDS[index]
    name = f"x24p{index}"
    data = REC/("results/R486-"+name)
    row, = (r for r in rows(HERE/"R486_jobs.tsv") if r["dataset"]==name)
    receipt = source(data,row["sha256"])
    cases,stamp = trial.inputs(24,index)
    if (receipt["source"]!=stamp or receipt["driver"]!=digest(trial.__file__)
        or receipt["code"]!=digest(trial.cli.cli.__file__) or
        receipt["auditor"]!=digest(trial.cli.audit.__code__.co_filename) or len(set(receipt["cores"]))!=4):
        raise ValueError("Changed study")
    evidence,status,results,refs = {},[],{},{}
    indexed = list(rows(data/"attempts.tsv"))
    if len(indexed)!=16 or len(receipt["proofs"])!=4:
        raise ValueError("Partial comparisons")
    for j,item in enumerate(cases):
        prep = trial.cli.cli.case_inputs(item,"order")
        case,truth,_,owners,_ = prep
        scope = "full24" if item["taxa"]==24 else "sparse12"
        context = item["context"]
        reference = set(map(tuple,truth["ortholog_pairs"]))
        if refs.setdefault(scope,(reference,owners))!=(reference,owners):
            raise ValueError("Wrong reference contrast")
        check = None
        for k,(mode,arm) in enumerate(trial.sequence(index,j)):
            key = arm+"_"+mode
            root = data/case/key
            saved = read(root/"status.json")
            record = indexed[j*4+k]
            proof,calls = trial.cli.audit(root,mode,saved,prep)
            if (receipt["proofs"][case][key]!=proof or record["sha"]!=digest(root/"status.json") or
               record["arm"]!=arm or record["mode"]!=mode or record["case"]!=case or
               check is not None and check!=proof["hits"]):
                raise ValueError("Mismatched CLI arm or changed search")
            check = proof["hits"]
            status.append(dict(seed=seed,scope=scope,context=context,mode=mode,arm=arm,status=saved["status"]))
            if calls is None:
                continue
            independent = pairs(root,mode,owners)
            score = counts(independent,reference,owners)
            if (independent!=calls or any(score[m]!=saved[m] for m in (*MEASURES,"tp","fp","fn"))):
                raise ValueError("Production score not reproducible")
            evidence[scope,context,mode,arm] = independent
            results[scope,context,mode,arm] = score
    small,subset = refs["sparse12"]
    full,original = refs["full24"]
    if (small!=restrict(full,subset) or not subset.items()<=original.items() or
            len(subset)>=len(original)):
        raise ValueError("Not nested")
    refs["shared12"] = refs["sparse12"]
    for (scope,context,mode,arm),keys in list(evidence.items()):
        if scope=="full24":
            extra = ("shared12",context,mode,arm)
            evidence[extra]=restrict(keys,subset)
            results[extra]=counts(evidence[extra],small,subset)
    effects,changes = contrasts(evidence,results,refs,seed)
    return name,row["sha256"],status,effects,changes


def contrasts(evidence,results,refs,seed):
    effects,changes = [],[]
    for (scope,context,mode,arm),a in results.items():
        tag = dict(seed=seed,scope=scope,context=context,mode=mode,arm=arm)
        effects.append(dict(**tag,**a))
        target = refs[scope][0]
        left = evidence[scope,context,mode,arm]
        for method,key in (("recovery", (scope,context,mode,"recovery") if arm=="control" else None),
                     ("sampling", ("shared12",context,mode,arm) if scope=="sparse12" else None),
                     ("order", (scope,"moved",mode,arm) if context=="plain" else None)):
            if key not in results:
                continue
            if refs[key[0]]!=refs[scope]:
                raise ValueError("Different denominators")
            b = results[key]
            movement = delta(left,evidence[key],target)
            if (movement["added_tp"]-movement["lost_tp"]!=b["tp"]-a["tp"] or
                    movement["added_fp"]-movement["removed_fp"]!=b["fp"]-a["fp"]):
                raise ValueError("Nonconserving contrast")
            changes.append(dict(**tag,effect=method,**movement,
                           **{"d_"+m:b[m]-a[m] for m in MEASURES}))
    return effects,changes


def summary(changes):
    by = defaultdict(dict)
    for r in changes:
        group = tuple(r[k] for k in ("mode","effect","scope","context","arm"))
        if r["seed"] in by[group]:
            raise ValueError("Duplicate experimental unit")
        by[group][r["seed"]]=r
    rng = np.random.default_rng(61125)
    output = []
    for keys,part in sorted(by.items()):
        mode,effect,scope,context,arm = keys
        tag = dict(mode=mode,effect=effect,before_scope=scope,before_context=context,before_arm=arm)
        for k in MEASURES:
            v = [part[i]["d_"+k] for i in sorted(part)]
            output.append(dict(**tag,measure=k,n=len(v),**interval(v,rng)))
    return output


def run(dest):
    trial.cli.builds()
    dest.mkdir()
    clock,inputs,attempts,results,changes = {},{},[],[],[]
    with timed(clock,"verified"):
        for i in range(len(trial.design.SEEDS)):
            name,stamp,meta,data,change = recheck(i)
            inputs[name]=stamp
            attempts.extend(meta)
            results.extend(data)
            changes.extend(change)
            print(name,len(attempts),flush=True)
    if len(attempts)!=128 or len([x for x in attempts if x["mode"]=="seq" and x["status"]=="complete"])!=64:
        raise ValueError("Missing attempt")
    with timed(clock,"pool"):
        for key,values in (("attempts",attempts),("scores",results),("contrasts",changes),
                          ("intervals",summary(changes))):
            table(dest/(key+".tsv"),values)
    write(dest/"verified.json",dict(dataset="order",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),inputs=inputs,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
