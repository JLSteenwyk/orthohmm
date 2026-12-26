"""R338. Screen bounded challenger rules on the five development endpoints."""
import os
import sys
from time import monotonic,process_time

import numpy as np
import rival_search as method
from common import HERE,REC,WORKING,digest,task_cpus,timed,write
from family_space import compact
from lineage_bridge import projection,BASES
from panel import rows
from partial_review import source
from reference import Dataset,contains
from report import table
from scores import Outcome,group_stats,fragmentation
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls
from teacher_data import Input,Leaders

trial,probe = method.trial,method.probe


def approved():
    prior = REC/"results/R337-exposed"
    stamp = source(prior)
    from common import read
    if (stamp["code"]!=digest(trial.__file__) or
        read(prior/"binding.json")!=method.provenance()):
        raise ValueError("Unfrozen shortlist")
    passed = [r["experiment"] for r in rows(prior/"summary.tsv") if r["advance"]=="True"]
    if len(set(passed))!=162 or len(passed)!=324 or any(k.startswith("pool:") for k in passed):
        raise ValueError("Incomplete methods")
    return set(passed)


def collect(d,g,db,items,cpu,clock):
    with timed(clock,"rank"):
        pool,slots,more,cost = method.nominees(db,d.sp,items,cpu)
        all_pairs = np.unique(np.r_[pool,more[9],more[5]])
    with timed(clock,"search"):
        full = probe.rescore(db,d.sp,all_pairs,cpu)
    with timed(clock,"verify"):
        selected = method.subset(full,pool,d.n)
        prior = method.subset(cache(d,"R190","evidence"),pool,d.n)
        if any(not np.array_equal(prior[k],v) for k,v in selected.items()):
            raise ValueError("R190 mismatch")
        overlap = probe.verify_overlap(d.n,full,cache(d,"R185","hits"))
        if len(overlap)<max(len(info["a"]) for _,info,_ in items):
            raise ValueError("Missing primary anchor scores")
        stats = dict(genes=len(g),pool=len(pool),slots=slots,spaced=len(more[9]),
                     contiguous=len(more[5]),scored=len(full["keys"]),
                     significant=int((full["evalue"]<1e-4).sum()),overlap=len(overlap),
                     spaced_wall=cost[9][0],spaced_cpu=cost[9][1],
                     contiguous_wall=cost[5][0],contiguous_cpu=cost[5][1])
    return pool,more,full,stats


def score(d,old,current,g,native,info,allowed,extra,label):
    start = monotonic(),process_time()
    new,changed,count = projection(g,info,allowed)
    if (len(extra)>count or np.any(np.diff(extra)<=0) or np.any(contains(native,extra))
        or np.any(new[extra//d.n]!=new[extra%d.n])):
        raise ValueError("Illegal cross pairs")
    stats = group_stats(new,d.sp)
    if stats["cross_pairs"]-group_stats(g,d.sp)["cross_pairs"]!=count:
        raise ValueError("Unexpected membership")
    for r,original,selected in zip(d.refs,old,current,strict=True):
        endpoint = addition(r,selected,extra) if r.qfo else Outcome(r,groups=new)
        delta = endpoint.change(selected)
        if delta["lost_tp"] or delta["removed_fp"]:
            raise ValueError("Expected pure additions")
        yield dict(experiment=label,mode="phy",endpoint=r.name,**endpoint.summary,
            **endpoint.change(original),**{"vs_selected_"+k:v for k,v in delta.items()},
            **stats,**fragmentation(r,new),native=len(native)+len(extra),extra_pairs=len(extra),
            closure_gain=count,joins=int(allowed.sum()),wall_s=monotonic()-start[0],cpu_s=process_time()-start[1])


def screen(d,g,h,native,items,pool,more,full,passed,clock):
    old = controls(d)[-1]["phy"]
    previous = REC/f"results/R186-{d.name}"
    source(previous)
    expected = {(r["experiment"],r["endpoint"]):r for r in rows(previous/"scores.tsv")
                if r["mode"]=="phy" and r["experiment"] in BASES}
    current = [Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    proposals = {base:f for base,f,pairs in items}
    pending = passed.copy()
    count = 0
    for name,keys in method.channels(pool,more):
        if name=="pool:":
            continue
        with timed(clock,name[:-1]):
            evidence = method.subset(full,keys,len(g))
            for label,use,extra in trial.hypotheses(g,d.sp,native,h,items,evidence):
                base = label.split(":")[0]
                if label.endswith(":original"):
                    for z in score(d,old,current,g,native,proposals[base],use,extra,label):
                        wanted = expected[base,z["endpoint"]]
                        for k in ("tp","fp","fn","precision","recall","f1","groups","joins","extra_pairs","native"):
                            if str(z[k])!=wanted[k]:
                                raise ValueError("Counterfactual control drift: "+k)
                        count += 1
                    continue
                if trial.rivals.diagnosis.chosen(label):
                    continue
                pending.remove(name+label)
                yield from score(d,old,current,g,native,proposals[base],use,extra,name+label)
    if pending or count!=3*len(d.refs)*len(BASES):
        raise ValueError("Missing methods")


def run(name,dest):
    probe.validate()
    passed = approved()
    cpu = task_cpus()
    clock = {}
    dest.mkdir()
    with timed(clock,"inputs"):
        d = Input(name)
        cp,db,sp,_ = probe.prepare(name)
        if (digest(cp/"gene_names.txt")!=digest(d.out/WORKING/"high_sensitivity_checkpoint/gene_names.txt")
                or not np.array_equal(sp,d.sp)):
            raise ValueError("Gene ordering")
        selected = cache(d,"R135","phy")
        g,native = compact(selected["groups"]),selected["keys"]
        values = cache(d,"R201","prior")
        h = Leaders(*(values[k] for k in ("offset","target","score","runner")))
        items = list(probe.proposals(g,sp,cache(d,"R186","phy")))
        if len(items)!=len(BASES) or set(BASES)!={x for x,f,k in items}:
            raise ValueError("Wrong matchings")
    pool,more,full,stats = collect(d,g,db,items,cpu,clock)
    del db,values
    with timed(clock,"save"):
        np.savez_compressed(dest/"hits.npz",**full,pool=pool,spaced=more[9],contiguous=more[5])
        table(dest/"search.tsv",[stats])
    with timed(clock,"score"):
        panel = Dataset(name)
        if not np.array_equal(panel.sp,d.sp) or panel.ids!=d.ids:
            raise ValueError("Changed dataset")
        output = list(screen(panel,g,h,native,items,pool,more,full,passed,clock))
        if len(output)!=162*len(panel.refs):
            raise ValueError("Missing scores")
        table(dest/"scores.tsv",output)
    if passed!=approved():
        raise ValueError("Unmatched upstream")
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        driver=digest(__file__),method=method.provenance(),rules=digest(trial.__file__),
        nomination=digest(probe.__file__),cpu=cpu,files={p.name:digest(p) for p in dest.iterdir()}))


def protect(out,data,prior):
    for r in out:
        scores = data[r["experiment"]]
        r["min_dr"] = min(value[1]-prior[k][1] for k,value in scores.items())
        r["advance"] &= r["min_dr"]>=0


if __name__=="__main__":
    if sys.argv[1]=="report":
        from followup import report
        report("R338",["ob","three","qfo"],guard=protect)
    else:
        run(sys.argv[1],REC/"results"/sys.argv[2])
