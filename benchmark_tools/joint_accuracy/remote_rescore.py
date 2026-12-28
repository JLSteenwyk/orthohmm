"""J013. Collect expanded candidate evidence using only registered J012 scores."""
import argparse
import numpy as np

import joint_runs as jr
from common import read,task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
from witness_extract import MODES,VIEWS,observed_inputs
import witness_graph as graph
import ancestry_cases as ancestry
from ancestry_extract import tree_products
from ancestry_scopes import Scopes
import remote_dense as dense
import remote_extract as initial
import remote_screen as search


def driver():
    return code(__file__,dense,initial,search,ancestry,graph,search.engine,
                dense.scopes,dense.trees,dense.witness,dense.features)


def scope_for(path,d):
    recipe = search.name(search.PRIMARY)
    with np.load(path,allow_pickle=False) as data:
        accepted = data[recipe+"_kept"]
        labels,ok,overflow = search.expand(d.scopes.wide,accepted,d.sp)
        if not np.array_equal(labels,data[recipe+"_labels"]):
            raise ValueError("Different representative expansion")
    return Scopes(d.scopes.wide,labels,d.scopes.wide_ok,ok,len(accepted),overflow)


def run(dest,key):
    if key not in ancestry.DEV or task_cpus()!=2:
        raise ValueError("Two cores, development only")
    cpus = jr.cli.sim.pin_cores(2)
    jr.identities()
    root = base()
    inputs = ancestry.paths(root,[key])+[root/f"J012b-{key}"]
    source = sources(inputs)
    before = driver()
    seal = verify(inputs[-1])
    if (seal["key"]!=key or seal["source"]!=sources(inputs[:-1]) or
            seal["driver"]!=initial.driver() or seal["primary"]!=search.name(search.PRIMARY)):
        raise ValueError("Different nomination policy")
    original = verify(inputs[2])
    clock,rows = {},[]
    dest.mkdir()
    for view in VIEWS:
        for mode in MODES:
            stem = f"{view}-{mode}"
            path = inputs[0]/f"{stem}-R138"
            files = observed_inputs(path,mode)
            if mode=="phy":
                files.update(tree_products(path))
            if files!=original["observed"][stem]:
                raise ValueError("Incompatible source")
            with timed(clock,stem):
                obs = graph.load_observed(path,mode)
                d = ancestry.load_design(inputs[2],key,view,mode)
                wide = scope_for(inputs[-1]/f"{stem}.npz",d)
                arrays,report = dense.compute(path,mode,obs,wide,2)
                if not np.array_equal(arrays["group"],d.group):
                    raise ValueError("Changed proposal source")
                np.savez_compressed(dest/f"{stem}.npz",**arrays)
                prior = read(path/"metrics.json")["counts"]["search_candidates"]
                rows.append(dict(key=key,mode=mode,view=view,**report,prior_candidates=prior,
                                 ratio=report["additional"]/prior))
    if source!=sources(inputs) or driver()!=before:
        raise ValueError("Changed evidence")
    jr.identities()
    table(dest/"evidence.tsv",rows)
    finish(dest,clock,source,before,cpus=cpus,key=key,columns=dense.FIELDS,primary=seal["primary"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("key")
    arg = parser.parse_args()
    run(base()/arg.output,arg.key)
