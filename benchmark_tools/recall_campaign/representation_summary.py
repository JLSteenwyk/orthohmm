"""R784. Cumulative representation audit; each independent history has equal weight."""
from itertools import product

import numpy as np
from common import HERE
from endpoint_tables import keyed
from report import table
from representations import KINDS,identity
from standalone_check import MODES,ARMS
from validation_register import check,records,M


PARTS = ("hits","edges","candidates","guide","aligned","unrooted","rooted","events","partition","calls")
DIFFS = ("added_tp","lost_tp","added_fp","lost_fp")
KEY = ("case","kind","mode","arm")
DELTA = ("dP","dR","dF")
ARCHIVE = ("archive_counts","archive_calls","archive_output","archive_groups")


def one_score(row,denominator):
    tp,fp,fn = (int(row[k]) for k in ("tp","fp","fn"))
    if (min(tp,fp,fn)<0 or tp+fn!=denominator or tp+fp!=int(row["predicted_pairs"])
            or not tp+fp or not 0<=float(row["coverage"])<=1):
        raise ValueError("Wrong truth or prediction count")
    for field,value in zip(M,(tp/(tp+fp),tp/(tp+fn),2*tp/(2*tp+fp+fn))):
        check(row[field],value,field)


def pairing(old,new,row):
    if old["mode"]!=new["mode"] or old["case"]!=new["case"]:
        raise ValueError("Unpaired effects")
    for kind in ("tp","fp"):
        lost,added = int(row["lost_"+kind]),int(row["added_"+kind])
        retained = int(old[kind])-lost
        if min(added,lost,retained)<0 or retained+added!=int(new[kind]):
            raise ValueError("Changes do not balance")
    if (int(row["calls"])!=int(old["calls"]!=new["calls"]) or
            bool(int(row["calls"]))!=any(int(row[k]) for k in DIFFS)):
        raise ValueError("Pair digest contradicts changes")
    for field,d in zip(M,DELTA):
        check(float(new[field])-float(old[field]),row[d],field)
    for part in ("changed_bytes",*PARTS):
        if old["mode"]=="seq" and part in PARTS[2:-2]:
            if row[part]!="NA":
                raise ValueError("Tree test in Seq")
        elif row[part] not in ("0","1"):
            raise ValueError("Missing stage")


def population():
    cases = {identity(r):r for r in records("R725_cases")}
    inputs = {(identity(r),r["kind"]):r for r in records("R781_inputs")}
    attempts = keyed(records("R782_attempts"),*KEY)
    scores = keyed(records("R783_scores"),*KEY)
    changes = keyed(records("R783_contrasts"),*KEY,"contrast")
    if (len(cases)!=80 or set(inputs)!=set(product(cases,KINDS)) or
            set(attempts)!=set(product(cases,KINDS,MODES,ARMS))):
        raise ValueError("Incorrect attempt register")
    successful = {k for k,r in attempts.items() if r["status"]=="complete"}
    if set(scores)!=successful:
        raise ValueError("Unaccounted trial")
    prior = keyed(records("R716b_counts"),"phase","condition","seed","mode","arm")
    linked = set()
    for key,attempt in attempts.items():
        case,kind,mode,arm = key
        ref = cases[case]
        data = inputs[case,kind]
        if (any(data[k]!=ref[k] for k in ref if k!="dataset")
                or attempt["status"] not in ("complete","failed")
                or (int(attempt["code"])==0)!=(key in successful)
                or int(attempt["cpus"])!=(1 if kind=="one" else 4)):
            raise ValueError("Wrong program or inputs")
        if key not in successful:
            continue
        r = scores[key]
        if any(r[k]!=ref[k] or attempt[k]!=ref[k] for k in ("seed","phase","condition")):
            raise ValueError("Mismatched outcome")
        one_score(r,int(ref["positive_pairs"]))
        if kind=="matched":
            rec = prior[r["phase"],r["condition"],r["seed"],mode,
                        "original" if arm=="control" else arm]
            if (any(r[k] not in ("0","1") for k in ARCHIVE) or
                    int(r["archive_calls"])!=int(rec["calls"]==r["calls"]) or
                    int(r["archive_counts"])!=int(all(rec[f]==r[f] for f in
                       ("tp","fp","fn","predicted_pairs","groups","singletons","fragmented","merged")))):
                raise ValueError("Invalid archive link")
        elif any(r[k]!="NA" for k in ARCHIVE):
            raise ValueError("Perturbation presented as a reference")
        for contrast,base in (("packaging",(case,"matched",mode,arm)),
                              ("recovery",(case,kind,mode,"control"))):
            if key!=base and base in scores:
                move = changes[(*key,contrast)]
                if any(r[k]!=move[k] for k in ("seed","phase","condition")):
                    raise ValueError("Mismatched contrast")
                pairing(scores[base],r,move)
                linked.add((*key,contrast))
    if linked!=set(changes):
        raise ValueError("Orphan contrast")
    return cases,scores,changes


def summarize(items,draw):
    # Seed means after equally weighting all planned conditions in a history.
    present = np.all(np.isfinite(items),axis=(1,2))
    n = int(present.sum())
    if not n:
        return dict(histories=0)
    values = np.zeros((len(items),items.shape[-1]))
    values[present] = items[present].mean(axis=1)
    counts = present[draw].sum(axis=1)
    boot = values[draw].sum(axis=1)[counts>0]/counts[counts>0,None]
    low,high = np.quantile(boot,[.025,.975],axis=0)
    result = dict(histories=n)
    for col,d in enumerate(DELTA):
        result[d] = float(values[present,col].mean())
        result[d+"_low"] = float(low[col]) if n>1 else None
        result[d+"_high"] = float(high[col]) if n>1 else None
    return result


def for_panel(panel,keys,scores,rng):
    seeds = sorted({v["seed"] for v in keys.values()})
    conditions = sorted({v["condition"] for v in keys.values()})
    if set(keys)!={f"{c}_{s}" for s,c in product(seeds,conditions)}:
        raise ValueError("Incomplete seed by condition panel")
    draw = np.random.default_rng(rng).integers(len(seeds),size=(20_000,len(seeds)))
    for mode,kind in product(MODES,KINDS):
        effect = np.full((len(seeds),len(conditions),2,3),np.nan)
        original = np.full_like(effect,np.nan)
        for i,seed in enumerate(seeds):
            for j,condition in enumerate(conditions):
                case = f"{condition}_{seed}"
                for k,arm in enumerate(ARMS):
                    for rep,array in ((kind,effect),("matched",original)):
                        source = scores.get((case,rep,mode,arm))
                        if source:
                            array[i,j,k] = [float(source[field]) for field in M]
        shift = effect-original
        delta = effect[:,:,1]-effect[:,:,0]
        change = shift[:,:,1]-shift[:,:,0]
        for i,cond in enumerate([*conditions,"all"]):
            sl = slice(None) if cond=="all" else slice(i,i+1)
            for label,d in (("recovery",delta),("interaction",change)):
                if label=="interaction" and kind=="matched":
                    continue
                z = d[:,sl,:]
                valid = z[np.isfinite(z).all(axis=2)]
                row = dict(panel=panel,mode=mode,kind=kind,condition=cond,contrast=label,
                           planned=z.shape[0]*z.shape[1],complete=len(valid),
                           **summarize(z,draw))
                if len(valid):
                    row.update(P_decreases=int(np.sum(valid[:,0]<0)),
                               F_warnings=int(np.sum(valid[:,2]<-.005-1e-12)))
                    for k,metric in enumerate(DELTA):
                        row[metric+"_min"] = float(valid[:,k].min())
                        row[metric+"_max"] = float(valid[:,k].max())
                yield row


def overview(panel,keys,scores,changes):
    for mode,arm,kind in product(MODES,ARMS,KINDS):
        available = [scores[case,kind,mode,arm] for case in keys if (case,kind,mode,arm) in scores]
        row = dict(panel=panel,mode=mode,arm=arm,kind=kind,attempts=len(keys),complete=len(available))
        if kind=="matched":
            for key in ARCHIVE:
                row[key] = sum(int(r[key]) for r in available)
        else:
            current = [changes[case,kind,mode,arm,"packaging"] for case in keys
                       if (case,kind,mode,arm,"packaging") in changes]
            row["paired"] = len(current)
            for k in ("changed_bytes",*PARTS,*DIFFS):
                if any(r[k]!="NA" for r in current):
                    row[k] = sum(int(r[k]) for r in current)
            row["F_constant_calls_changed"] = sum(int(r["calls"]) for r in current if abs(float(r["dF"]))<1e-12)
            row["P_decreases"] = sum(float(r["dP"])<0 for r in current)
            row["F_warnings"] = sum(float(r["dF"])<-.005-1e-12 for r in current)
            for d in DELTA:
                row[d+"_absmax"] = max((abs(float(r[d])) for r in current),default=None)
        yield row


def run():
    cases,scores,changes = population()
    counts,summary = [],[]
    for phase,rng,n in (("final",61780,70),("additional_large",61781,10)):
        selected = {k:v for k,v in cases.items() if v["phase"]==phase}
        if len(selected)!=n:
            raise ValueError("Incorrect study")
        counts.extend(overview(phase,selected,scores,changes))
        summary.extend(for_panel(phase,selected,scores,rng))
    table(HERE/"R784_overview.tsv",counts)
    for label,table_name in (("recovery","effects"),("interaction","contrasts")):
        table(HERE/("R784_"+table_name+".tsv"),[r for r in summary if r["contrast"]==label])


if __name__=="__main__":
    run()
