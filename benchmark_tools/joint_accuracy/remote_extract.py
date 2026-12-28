"""J012. Seal full nomination ablations. No labels or exhaustive matrices."""
import argparse
import numpy as np

import joint_runs as jr
from common import read,task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
from witness_extract import MODES,VIEWS,observed_inputs
import witness_graph as graph
import ancestry_cases as ancestry
import remote_screen as screen


def driver():
    return code(__file__,screen,ancestry,graph,screen.engine)


def one(folder,obs,labels,threads):
    h = obs.graph
    db = screen.database(folder/"input",obs.names)
    if not np.array_equal(db.lengths,obs.lengths):
        raise ValueError("Database mismatch")
    codes,sizes = screen.screen(db,h,labels,threads)
    n = len(obs.names)
    union = np.unique(np.concatenate(list(codes.values())))
    hits = screen.score(db,h.species,screen.both_directions(union,n),threads)
    original = read(folder/"metrics.json")["counts"]["search_candidates"]
    saved = dict(**vars(hits),**codes)
    data = []
    for tag,proposed in codes.items():
        kept = screen.nominate(hits,proposed,n)
        current,ok,overflow = screen.expand(labels,kept,h.species)
        saved[tag+"_kept"] = kept
        saved[tag+"_labels"] = current
        data.append(dict(recipe=tag,representatives=sizes[tag],directed=2*len(proposed),
             primary_candidates=original,ratio=2*len(proposed)/original,accepted=len(kept),
             before=len(set(labels)),after=len(ok),eligible=int(ok.sum()),overflow=overflow))
    return data,saved


def run(dest,key):
    if key not in ancestry.DEV or task_cpus()!=2:
        raise ValueError("Development only; two physical cores")
    cpus = jr.cli.sim.pin_cores(2)
    jr.identities()
    root = base()
    inputs = ancestry.paths(root,[key])
    source = sources(inputs)
    before = driver()
    seal = verify(inputs[-1])
    if seal["key"]!=key or seal["source"]!=sources(inputs[:2]):
        raise ValueError("Wrong observed data")
    clock,rows = {},[]
    dest.mkdir()
    for view in VIEWS:
        for mode in MODES:
            stem = f"{view}-{mode}"
            path = inputs[0]/f"{stem}-R138"
            if any(seal["observed"][stem][k]!=v for k,v in observed_inputs(path,mode).items()):
                raise ValueError("Different HMM evidence")
            with timed(clock,stem):
                obs = graph.load_observed(path,mode)
                d = ancestry.load_design(inputs[-1],key,view,mode)
                if not np.array_equal(obs.group,d.group) or not np.array_equal(obs.source,d.source):
                    raise ValueError("Different roots")
                report,arrays = one(path,obs,d.scopes.wide,2)
                np.savez_compressed(dest/f"{stem}.npz",**arrays)
                rows.extend(dict(key=key,mode=mode,view=view,**r) for r in report)
    if source!=sources(inputs) or driver()!=before:
        raise ValueError("Source drift")
    jr.identities()
    table(dest/"screen.tsv",rows)
    finish(dest,clock,source,before,cpus=cpus,key=key,primary=screen.name(screen.PRIMARY))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("key")
    arg = parser.parse_args()
    run(base()/arg.output,arg.key)
