"""J032. Forecast a reviewed D+U policy from observed inputs only. No reference access."""
import argparse
import gc
from itertools import product
from pathlib import Path
import re
import shutil

import numpy as np

import empirical_registry as registry
from common import digest,read,task_cpus,timed,write
from joint_evidence import base,code,finish,sources,verify
from report import table
import standalone_check as cli

replay = registry.technical
products = replay.products
stream = replay.audit.stream
jr = registry.panels.jr
SUFFIX = r"(-attempt([2-9]|[1-9][0-9]+))?"


def driver():
    return {**replay.driver(),**registry.review.driver(),**code(__file__,registry,cli)}


def checked_input(ds,mode):
    src,record = registry.original(ds,mode)
    inputs,scientific = cli.reference(ds,mode,"recovery")
    if (cli.inputs(src/"input",inputs)!=record["inputs"]
            or cli.validate(src/"out",scientific)["scientific_files"]!=record["scientific_files"]):
        raise ValueError("Baseline drift")
    return src,stream.logic.inputs(src,mode)


def predict(src,dest,settings,threads,clock):
    mode = settings[0]["mode"]
    with timed(clock,"prepare"):
        state = stream.prepare(src,mode,threads)
    with timed(clock,"assign"):
        data,cost = stream.predict(state,settings)
        data.update(scope=state.part.wide,eligible=state.part.wide_ok)
    del state
    gc.collect()
    with timed(clock,"evidence"):
        np.savez_compressed(dest/"trace.npz",**data)
    del data
    with timed(clock,"readback"):
        before = products.load(src,mode)
        with np.load(dest/"trace.npz",allow_pickle=False) as f:
            groups,pairs,counts = products.verify.result(before.source,dict(f))
        if cost["edits"]!=counts["replaced"] or cost["interactions"]!=counts["interactions"]:
            raise ValueError("Inconsistent post-inference counts")
        products.save(dest,before,groups,pairs)
        products.double_check(dest,before,groups,pairs)
    table(dest/"counts.tsv",[dict(**counts,**{k:v for k,v in cost.items() if k not in counts})])
    return counts


def name(ds,mode):
    return f"J032-{ds}-{mode}"


def run(ds,mode,suffix):
    modes,models,prior,consent = registry.authorize()
    if (mode not in modes or ds not in registry.ORDER or not re.fullmatch(SUFFIX,suffix)
            or shutil.disk_usage(base()).free<200*1024**3):
        raise ValueError("Unapproved trial or insufficient space")
    threads = task_cpus()
    if not 1<=threads<=32:
        raise ValueError("Check resources")
    cpus = jr.cli.sim.pin_cores(threads)
    initial = driver()
    jr.identities()
    dest = base()/(name(ds,mode)+suffix)
    dest.mkdir()
    clock = {}
    with timed(clock,"archive"):
        src,original = checked_input(ds,mode)
        write(dest/"observed.json",original)
    counts = predict(src,dest,models[mode],threads,clock)
    with timed(clock,"inputs"):
        if (stream.logic.inputs(src,mode)!=original or initial!=driver()
                or registry.authorize()[2:]!=(prior,consent)):
            raise ValueError("Evidence or permission changed")
    finish(dest,clock,prior,initial,dataset=ds,mode=mode,cpus=cpus,permission=consent,
           choice=models[mode][0],counts=counts)


def expected(modes,attempts):
    if not modes or len(set(modes))!=len(modes):
        raise ValueError("Incomplete mode set")
    keys = {name(ds,m) for ds,m in product(registry.ORDER,modes)}
    if keys!=set(attempts):
        raise ValueError("Need every approved forecast before any reference scoring")
    for k in keys:
        if not re.fullmatch(re.escape(k)+SUFFIX,attempts[k]):
            raise ValueError("Invalid forecast name")


def ledger(attempts):
    modes,settings,prior,consent = registry.authorize()
    expected(modes,attempts)
    paths,entries = [],[]
    for ds,m in product(registry.ORDER,modes):
        source = base()/attempts[name(ds,m)]
        proof = verify(source)
        if (proof["dataset"]!=ds or proof["mode"]!=m or proof["driver"]!=driver()
                or proof["choice"]!=settings[m][0] or proof["source"]!=prior or proof["permission"]!=consent):
            raise ValueError("Different policy or source")
        src,_ = registry.original(ds,m)
        if stream.logic.inputs(src,m)!=read(source/"observed.json"):
            raise ValueError("Observed records changed")
        paths.append(source)
        entries.append(dict(dataset=ds,mode=m,trial=source.name,job=proof["job"],
                receipt=digest(source/"verified.json"),**proof["counts"]))
    return paths,entries,consent


def seal(label):
    path = Path(__file__).with_name("J032_attempts.json")
    attempts = read(path)
    entry = digest(path)
    initial,clock = driver(),{}
    with timed(clock,"verify"):
        paths,rows,consent = ledger(attempts)
    if path.name!=label+".json" or entry!=digest(path) or initial!=driver():
        raise ValueError("Changed approved panel")
    dest = base()/label
    dest.mkdir()
    table(dest/"panel.tsv",rows)
    finish(dest,clock,sources(paths),initial,permission=consent,attempts=attempts,index=entry)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ds",choices=(*registry.ORDER,"seal"))
    p.add_argument("mode",choices=("seq","phy"),nargs="?")
    p.add_argument("--suffix",default="")
    args = p.parse_args()
    if args.ds=="seal":
        seal("J032_attempts")
    else:
        run(args.ds,args.mode,args.suffix)
