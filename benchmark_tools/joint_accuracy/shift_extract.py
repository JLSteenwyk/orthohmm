"""J020. Regenerate U designs and verify the original D-only transfer, without labels."""
import argparse
import shutil
import numpy as np

import transfer_predict as transfer
import stress_readback as study
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table


def driver():
    return {**transfer.driver(),**code(__file__,study)}


def paths(root,key):
    return [root/f"J016-{key}",root/"J017-stress"]+[root/f"J017-predict-{m}-{key}"
            for m in study.MODES]+[root/f"J017-lock-{m}" for m in study.MODES]


def same(actual,saved):
    if (actual.keys()!=saved.keys() or any(actual[k].dtype!=saved[k].dtype
            or not np.array_equal(actual[k],saved[k]) for k in saved)):
        raise ValueError("Changed decisions on replay")


def bundle(d):
    extra = dict(left=d.guide[0],right=d.guide[1]) if d.mode=="phy" else {}
    return dict(group=d.group,source=d.source,sp=d.sp,called=d.called,z=d.z,
                x=d.tasks.x,y=d.tasks.y,**vars(d.scopes),**extra)


def run(dest,key):
    if key not in study.KEYS or task_cpus()!=2 or shutil.disk_usage(base()).free<200*1024**3:
        raise ValueError("Unregistered history or resources")
    root = base()
    files = paths(root,key)
    src,journal = files[:2]
    initial,inputs = driver(),sources(files)
    meta = verify(journal)
    if (meta["source"]!=sources(study.paths(root)) or meta["driver"]!=study.driver()
            or {r["mode"] for r in meta["decisions"] if r["status"]=="reject"}!=set(study.MODES)):
        raise ValueError("This requires closure of both D-only finalists")
    cpus = transfer.logic.jr.cli.sim.pin_cores(2)
    transfer.logic.jr.identities()
    dest.mkdir()
    clock,rows,observed = {},[],{}
    for mode in study.MODES:
        out = root/f"J017-predict-{mode}-{key}"
        lock = root/f"J017-lock-{mode}"
        args = transfer.frozen.load(lock,"J017-selection",mode)
        choice = args[0]
        rec = study.check(out,src,lock,mode,key,choice)
        if choice["stage"]!="J015" or choice["method"]!="augmented":
            raise ValueError("Unexpected D choice")
        folder = src/f"stress-{mode}-R138"
        observed[mode] = rec["observed"]["stress"]
        if transfer.logic.inputs(folder,mode)!=observed[mode]:
            raise ValueError("Observations changed")
        with timed(clock,mode):
            d,cost = transfer.logic.design(folder,key,"stress",choice,2)
            data,stats = transfer.logic.evaluate(d,*args)
            with np.load(out/"stress.npz",allow_pickle=False) as saved:
                same(data,dict(saved))
            expected, = study.tab(out/"effort.tsv")
            actual = dict(key=key,view="stress",mode=mode,**cost,**stats)
            transfer.REG.exact(expected,actual)
            rows.append(actual)
            path = dest/f"stress-{mode}.npz"
            np.savez_compressed(path,**bundle(d))
            test = transfer.remote.design(dest,key,"stress",mode)
            transfer.logic.replay(test,d,len(args[2]))
            if transfer.logic.inputs(folder,mode)!=observed[mode]:
                raise ValueError("Changed during replay")
    if driver()!=initial or sources(files)!=inputs:
        raise ValueError("Source changed")
    table(dest/"effort.tsv",rows)
    finish(dest,clock,inputs,initial,cpus=cpus,key=key,observed=observed)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output")
    ap.add_argument("key",choices=study.KEYS)
    arg = ap.parse_args()
    run(base()/arg.output,arg.key)
