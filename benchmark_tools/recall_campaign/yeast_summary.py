"""R1016. Replay paired yeast contrasts from compact, de-identified pillar counts."""
from math import comb, isclose
import os
import shutil
import sys

import numpy as np

from common import HERE, REC, digest, read, task_cpus, write
from endpoint_tables import keyed
from panel import rows
from report import table
from validation_register import records


MODES = ("seq","phy")
ARMS = ("control","recovery","orthofinder")
PAIRS = ("tp","fp","fn")
MEASURES = ("precision","recall","f1")
TRANSITIONS = ("retained_tp","retained_fp","added_tp","added_fp","lost_tp","removed_fp","neither")
SCOPES = ("full","drop_gene","drop_pillar","screen_positive","screen_negative")
EXTERNAL = {"seq":"orthofinder_sequence_only","phy":"orthofinder_full"}


def require(condition,detail):
    if not condition:
        raise ValueError(detail)


def equal(a,b):
    if b is None:
        require(a=="NA","not applicable")
    else:
        require(isclose(float(a),b,rel_tol=0,abs_tol=1e-12),(a,b))


def sources(exact,changes,checks,classes):
    inventory = keyed(exact,"panel")
    union = inventory.pop(("union",))
    require(sorted(int(r["targets"]) for r in inventory.values())==[251378,443217,984137],"targets")
    for k in ("targets","matching_targets"):
        require(sum(int(r[k]) for r in inventory.values())==int(union[k]),k)
    for k in ("queries","labeled","unlabeled","pillars","distinct"):
        vals = [int(r[k]) for r in inventory.values()]
        require(max(vals)<=int(union[k])<=sum(vals),("union",k))
    for r in exact:
        require(0<=int(r["pillars"])<=int(r["labeled"]) and
                int(r["queries"])==int(r["labeled"])+int(r["unlabeled"]) and
                0<=int(r["distinct"])<=min(int(r["matching_targets"]),int(r["queries"])),"exact")
    first,last = checks
    require((first["release"],last["release"])==("historical","corrected") and
            int(last["targets"])-int(first["targets"])==7633 and
            last["matched"]==union["queries"] and last["targets"]==union["targets"] and
            first["query_sha"]==last["query_sha"] and first["genes"]==last["genes"]=="83404","screen release")
    changed = keyed(changes,"unit")
    require(len(keyed(classes,"unit","exact","historical","corrected"))==len(classes)==16,"cross-classification")
    output = {}
    for k,key in (("gene","queries"),("pillar","positive")):
        subset = [r for r in classes if r["unit"]==k]
        def tally(field,**flags):
            return sum(int(r[field]) for r in subset if all(r[f]==v for f,v in flags.items()))
        def total(**flags):
            return (tally("pillars",**flags) if k=="pillar" else
                    tally("labeled",**flags)+tally("unlabeled",**flags))
        require(tally("labeled")==83391 and total()==(10250 if k=="pillar" else 83404),k)
        row = changed[k,]
        for a,b in (("historical",first),("corrected",last)):
            require(total(**{a:"1"})==int(b[key]),(a,key))
        expected = dict(total=total(),before=total(historical="1"),after=total(corrected="1"),
                        both=total(historical="1",corrected="1"),neither=total(historical="0",corrected="0"),
                        gained=total(historical="0",corrected="1"),lost=total(historical="1",corrected="0"))
        require(all(int(row[f])==n for f,n in expected.items()),("switches",k))
        require(total(exact="1")==int(union["pillars" if k=="pillar" else "queries"]),"exact allocation")
        if k=="gene":
            require(tally("labeled",exact="1")==int(union["labeled"]),"exposed labels")
            output["matched_genes"] = int(union["labeled"])
        else:
            for name,selector in [("full",{}),("drop_pillar",dict(exact="0")),
                                  ("screen_positive",dict(corrected="1")),("screen_negative",dict(corrected="0"))]:
                output[name] = (total(**selector),tally("labeled",**selector),tally("truth",**selector))
    return output


def unpack(profiles,units):
    require([int(r["profile"]) for r in profiles]==list(range(1,len(profiles)+1)),"profile order")
    used = set()
    panels = {k:[] for k in SCOPES}
    for unit in units:
        require(unit["positive"] in ("0","1"),"stratum")
        i,j,k = [int(unit[key]) for key in SCOPES[:3]]
        require(0<i<=len(profiles) and 0<=j<=len(profiles) and 0<=k<=len(profiles),"profile index")
        original = profiles[i-1]
        after = profiles[j-1] if j else None
        unchanged = bool(j and original["genes"]==after["genes"])
        require(bool(k)==unchanged,"wrong pillar exclusion")
        if after:
            require(int(after["genes"])<=int(original["genes"]),"larger after exclusion")
            if k:
                require(profiles[k-1]["genes"]==original["genes"],"wrong pillar size")
            # A retained pillar can lose FP when the other endpoint is removed.
            for field in original:
                if field.endswith(("_tp","_fp2")):
                    require(0<=int(after[field])<=int(original[field]),"exclusion added calls")
                    if unchanged:
                        require(0<=int(profiles[k-1][field])<=int(after[field]),"stricter exclusion added calls")
                        if field.endswith("_tp"):
                            require(original[field]==after[field]==profiles[k-1][field],"wrong within-pillar TP")
        for scope,v in zip(SCOPES,(i,j,k,i if unit["positive"]=="1" else 0,i if unit["positive"]=="0" else 0),
                           strict=True):
            if v:
                used.add(v)
                panels[scope].append(profiles[v-1])
    require(used==set(range(1,len(profiles)+1)),"unreachable profile")
    return panels


def matrix(rows):
    # Columns: positive pairs and all six TP / FP counts in a common pillar order.
    fields = [m+"_"+a for m in MODES for a in ARMS]
    values = []
    for r in rows:
        count = int(r["genes"])
        n = comb(count,2)
        pieces = [(int(r[k+"_tp"]),int(r[k+"_fp2"])/2) for k in fields]
        require(count>0 and all(0<=t<=n and fp>=0 for t,fp in pieces),"invalid profile")
        values.append([n]+[x for pair in pieces for x in pair])
    return np.array(values,dtype=float)


def axes(x):
    total = x[...,0,None]
    hits,wrong = x[...,1::2],x[...,2::2]
    called = hits+wrong
    require(np.all(total>0) and np.all(called>0),"undefined ratio")
    return np.stack([hits/called,hits/total,2*hits/(called+total)],axis=-1)


def draw(data,n=20000):
    rng = np.random.Generator(np.random.PCG64(61125))
    boot = np.empty((n,6,3))
    prob = np.full(len(data),1/len(data))
    for start in range(0,n,128):
        batch = boot[start:start+128]
        sample = rng.multinomial(len(data),prob,size=len(batch))
        batch[:] = axes(sample@data)
    return boot


def check_panel(rows,scope,predictions,deltas,expected):
    data = matrix(rows)
    counts = data.sum(axis=0)
    actual = (len(rows),sum(int(r["genes"]) for r in rows),int(counts[0]))
    if scope=="drop_gene":
        require(actual[1]==83391-expected["matched_genes"],scope)
    else:
        require(actual==expected[scope],(scope,actual))
    rates = axes(counts)
    for i,mode in enumerate(MODES):
        for j,arm in enumerate(ARMS):
            idx = 3*i+j
            t,f = counts[1+idx*2:3+idx*2]
            score = predictions[scope,mode,arm]
            wanted = dict(pillars=actual[0],genes=actual[1],positive_pairs=actual[2],
                          singletons=sum(int(r["genes"])==1 for r in rows),
                          tp=t,fp=f,fn=counts[0]-t,**dict(zip(MEASURES,rates[idx])))
            for field,value in wanted.items():
                equal(score[field],value)
            if scope=="full":
                if arm=="orthofinder":
                    base, = records("R158_context",arm=EXTERNAL[mode])
                else:
                    base, = records("R158_scores",mode=mode,arm=arm)
                for field in (*PAIRS,*MEASURES):
                    equal(base[field],wanted[field])
        # Verify transitions on the individual reference pillars, including two half-penalties.
        a,b,c,d = data[:,1+6*i:5+6*i].T
        x = np.array([int(r[mode+"_common_tp"]) for r in rows])
        y = np.array([int(r[mode+"_common_fp2"])/2 for r in rows])
        changes = np.array([x,y,c-x,d-y,a-x,b-y,data[:,0]-a-c+x])
        require(np.min(changes)>=0,"impossible transition")
        totals = changes.sum(axis=1)
        effects = deltas[scope,mode]
        for field,value in zip(TRANSITIONS,totals):
            equal(effects[field],value)
        more = totals[2]+totals[3]
        equal(effects["marginal_precision"],totals[2]/more if more else None)
        if scope=="full":
            reference, = records("R158_paired",mode=mode)
            for field in (*TRANSITIONS[:-1],"marginal_precision"):
                equal(reference[field],float(effects[field]))
    return data,rates


def contrasts(scope,data,rates,boot):
    for i,mode in enumerate(MODES):
        for j,other in ((0,"control"),(2,"orthofinder")):
            original,candidate = 3*i+j,3*i+1
            values = boot[:,candidate]-boot[:,original]
            # Use the historical percent convention for quantiles and convert back.
            interval = np.quantile(100*values,[.025,.975],axis=0)/100
            for m,metric in enumerate(MEASURES):
                low,high = interval[:,m]
                a,b = rates[original,m],rates[candidate,m]
                if scope=="full":
                    if j==0:
                        old, = records("R158_paired",mode=mode)
                        test = [old[p+"_"+metric] for p in ("d","lower","upper")]
                    else:
                        old, = records("R180_comparisons",candidate="recovery_"+mode,
                                       comparison=EXTERNAL[mode],metric=metric)
                        test = [old[k] for k in ("delta","low","high")]
                    for p,q in zip(test,(b-a,low,high)):
                        equal(p,q)
                yield dict(scope=scope,mode=mode,reference=other,metric=metric,pillars=len(data),
                           earlier=a,recovery=b,delta=b-a,low=low,high=high,replicates=len(boot))


def analysis():
    summary = sources(records("R1013_exact"),records("R1013_changes"),
                      records("R1014_checks"),records("R1014_classes"))
    panels = unpack(records("R1015_profiles"),records("R1015_units"))
    estimates = keyed(records("R1015_scores"),"scope","mode","arm")
    changes = keyed(records("R1015_changes"),"scope","mode")
    require(len(estimates)==30 and len(changes)==10,"assessment count")
    for table_,keys in [(estimates,PAIRS),(changes,TRANSITIONS)]:
        for (scope,*cols),entry in table_.items():
            if scope=="full":
                for k in keys:
                    equal(entry[k],sum(float(table_[(part,*cols)][k]) for part in SCOPES[3:]))
    output = []
    for scope in SCOPES:
        data,rates = check_panel(panels[scope],scope,estimates,changes,summary)
        output.extend(contrasts(scope,data,rates,draw(data)))
    return output


def run():
    table(HERE/"R1016_effects.tsv",[dict(dataset="ygob",**r) for r in analysis()])


def job(name):
    require(name=="R1016-ygob" and task_cpus()==1 and shutil.disk_usage(REC).free>200*2**30,"resources")
    dest = REC/"results"/name
    dest.mkdir()
    sources = {}
    for study,names in (("R1013","exact changes"),("R1014","checks classes"),
                        ("R1015","profiles units scores changes")):
        folder = REC/f"results/{study}-ygob"
        ticket = read(folder/"verified.json")
        for key in names.split():
            path = folder/(key+".tsv")
            require(digest(path)==ticket["files"][path.name],"receipt")
            raw = list(rows(path))
            require(records(study+"_"+key)==[dict(dataset="ygob",**r) for r in raw],"export")
        sources[study] = digest(folder/"verified.json")
    table(dest/"effects.tsv",analysis())
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          prior=sources,files={"effects.tsv":digest(dest/"effects.tsv")}))


if __name__=="__main__":
    job(sys.argv[1])
