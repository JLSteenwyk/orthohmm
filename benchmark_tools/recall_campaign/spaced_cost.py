"""R200. Measure additional search work, not matched production wall-time changes."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden

from common import REC, WORKING, read, write, digest, frozen, timed
from family_space import compact, admissible
from panel import rows
from report import table
from scope import composition
from screen_combine import cache
from sparse_search import representatives
from stages import checked
from stress_cli import validate


def questions(ok,genes,g,masks,first,sp):
    result={}
    for target in np.unique(sp):
        j=int(target)
        bit=np.uint64(1)<<np.uint64(j%64)
        previous=(first[:,j//64]&bit)==0
        relevant=ok[g[genes]]&((masks[g[genes],j//64]&bit)==0)
        result[j]=(int(previous.sum()),int((previous&relevant).sum()))
    return result


def run(dataset,dest):
    validate()
    clock={}
    dest.mkdir()
    d=SimpleNamespace(name=dataset)
    with timed(clock,"sources"):
        src=frozen(dataset,"seq")
        sp=np.load(src/"out"/WORKING/"high_sensitivity_checkpoint/gene_to_species.npy")
        metrics=read(src/"metrics.json")
        if metrics["status"]!="complete":
            raise ValueError("Incomplete reference CLI")
        data=[]
        for trial in ("R098","R185"):
            folder=REC/f"results/{trial}-{dataset}"
            record=read(folder/"verified.json")
            cpu=metrics["user_cpu_s"]+metrics["system_cpu_s"]
            t=record["clock"]["search"]
            data.append(dict(source=trial,search_wall_s=t["wall_s"],search_cpu_s=t["cpu_s"],
                   cpu_fraction=t["cpu_s"]/cpu,baseline_cpu_s=cpu,
                   pre_search_process_peak_gib=t["max_process_kib"]/2**20,
                   baseline_process_tree_peak_gib=metrics["peak_process_tree_rss_gib"],
                   metrics=digest(src/"metrics.json"),probe=digest(folder/"verified.json")))
        trace=REC/f"results/R001-{dataset}"
        seq=np.load(trace/"seq.npy")
        pre=np.load(trace/"pre_refine.npy")
        lengths=checked(REC/f"results/R003-{dataset}","trace.npz","trace")["lengths"]
        g=compact(cache(d,"R135","seq")["groups"])
        old=cache(d,"R186","seq")
        ranking=REC/f"results/R185-{dataset}/search.tsv"
        if digest(ranking)!=record["files"][ranking.name]:
            raise ValueError("Changed search")
    with timed(clock,"filter"):
        ok=admissible(g,pre,seq,seq)
        genes,_,first=representatives(seq,sp,lengths,3)
        size,_,_,masks=composition(g,sp)
        count=questions(ok,genes,g,masks,first,sp)
        # A query can also be the reverse-direction competitor of a potential
        # link. Both ends must be eligible and each must lack the other's taxon.
        for x,y in [(old["x"],old["y"]),(old["y"],old["x"])]:
            k=sp[y]
            prior=masks[g[x],k//64]&(np.uint64(1)<<(k%64).astype(np.uint64))
            if not ok[g[x]].all() or prior.any():
                raise ValueError("Would eliminate required evidence")
        raw=list(rows(ranking))
        if ({int(r["taxon"]):int(r["queries"]) for r in raw}!={t:a for t,(a,b) in count.items()} or
                len(raw)!=len(count)):
            raise ValueError("Nonidentical original mask")
        total=sum(a for a,b in count.values())
        active=sum(b for a,b in count.values())
        size_bound=size[g[genes]]>=200
        summary=dict(queries=total,keep=active,avoidable=total-active,
             avoidable_fraction=(total-active)/total,active_but_oversize=int((ok[g[genes]]&size_bound).sum()),
             representatives=len(genes),eligible=int(sum(ok[g[genes]])),
             combined_cpu_fraction=sum(v["cpu_fraction"] for v in data))
    table(dest/"search.tsv",data)
    table(dest/"summary.tsv",[summary])
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
           source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
