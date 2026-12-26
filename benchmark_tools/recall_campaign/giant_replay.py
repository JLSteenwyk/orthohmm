"""R557p, R558. Reconfirm trees and assignments before consulting reference labels."""
import os
import sys
import numpy as np

import context_evidence as evidence
import giant_trees as gt
from common import REC, digest, read, timed, write
from panel import rows
from reference import contains
from report import table
from screen_report import cost


def schedule(ctx,role):
    if role not in {"pilot","full"}:
        raise ValueError("Wrong audit scope")
    mask = ctx["regime"]==1
    parts = [("R557a","pilot")]
    if role=="pilot":
        mask &= ctx["pilot"]
    elif np.any(mask & ~ctx["pilot"]):
        parts.append(("R557b","rest"))
    return parts,mask[ctx["block"]]


def verify(parts,used,ctx,expected,role):
    selected = np.flatnonzero(expected)
    if (len(parts)!=len(np.unique(ctx["block"][selected]))
            or {r["block"] for r in parts}!=set(ctx["block"][selected].tolist())
            or not np.array_equal(used,expected) or
            sum(r["genes"] for r in parts)!=len(selected) or
            any(r["regime"]!=1 or r["genes"]!=ctx["size"][r["block"]] for r in parts)):
        raise ValueError("Incorrect or incomplete coverage")
    if role=="pilot" and sum(int(ctx["weights"][r["block"]]) for r in parts)!=int((ctx["regime"]==1).sum()):
        raise ValueError("Missing pilot bin")


def run(ds,dest,role):
    gt.ct.ft.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = gt.ct.scope.ContextInput(ds)
        ctx,old,stamp = gt.roster(d)
        tree,config,seq,sp,settings = gt.settings_for(d,stamp)
        del seq
        assignments,expected = schedule(ctx,role)
        used = np.zeros(d.n,bool)
        roots = np.arange(d.n,dtype=np.int32)
        sources = {}
        stats,parts,calls,bits = [],[],[],[]
    for label,mode in assignments:
        with timed(clock,mode):
            folder = REC/f"results/{label}-{ds}"
            workload = list(rows(folder/"work.tsv"))
            observed = sum(float(r["sum_wall_s"]) for r in workload)
            estimate = sum(float(r["weighted_wall_s"]) for r in workload)
            records,owners,seen,keys,tags = evidence.read_run(d,folder,tree,config,sp,settings,ctx,mode)
            if (np.any(used & seen) or sum(int(r["families"]) for r in workload)!=len(records)
                    or sum(int(r["genes"]) for r in workload)!=int(seen.sum())):
                raise ValueError("Overlapping or invalid stage")
            used |= seen
            roots[seen] = owners[seen]
            parts.extend(records)
            calls.append(keys)
            bits.append(tags)
            sources[label] = digest(folder/"verified.json")
            resource = cost(folder/"verified.json")
            size = sum(p.stat().st_size for p in folder.rglob("*") if p.is_file())
            stats.append(dict(source=label,trees=len(records),genes=int(seen.sum()),job=resource["job"],
                    job_cpu_s=resource["job_cpu_s"],job_wall_s=resource["job_wall_s"],
                    family_s=observed,weighted_s=estimate,bytes=size,
                    total_scheduled=int((ctx["regime"]==1).sum()),
                    scheduled_genes=int((ctx["regime"][ctx["block"]]==1).sum())))
    with timed(clock,"verify"):
        verify(parts,used,ctx,expected,role)
        keys,tags = evidence.merge(calls,bits)
        x,y = np.divmod(keys,d.n)
        if (not used[x].all() or not used[y].all() or np.any(roots[x]!=roots[y])
                or np.any(d.sp[x]==d.sp[y])):
            raise ValueError("Unverified native alignment")
        table(dest/"resources.tsv",stats)
        table(dest/"replay.tsv",parts)
        if role=="full":
            state = evidence.source_state(old["groups"],old["keys"],ctx,roots,keys,tags)
            if contains(old["keys"],state["keys"]).any():
                raise ValueError("Prior relation overlap")
            np.savez_compressed(dest/"state.npz",**state)
            np.savez_compressed(dest/"total.npz",keys=keys,tags=tags)
    gt.ct.ft.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          role=role,roster=stamp,sources=sources,code=digest(__file__),replay=digest(evidence.__file__),
          files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
