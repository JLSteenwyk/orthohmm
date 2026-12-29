"""J021. Seal the fixed additional contrasts; only then attach development targets."""
import argparse
import shutil
import numpy as np

import shift_audit as shift
import profile_contrast as profile
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
import remote_cases as remote
import ancestry_cases as ancestry
import witness_cases as grouped


D,U,MODES = grouped.DEV,shift.KEYS,shift.MODES
KEYS = D+U
FIELDS = profile.FIELDS
SETS = {m:dict(mixed=len(profile.dense.FIELDS[m]),profile=len(FIELDS[m])) for m in MODES}


def views(key):
    if key not in KEYS:
        raise ValueError("Not development data")
    return grouped.VIEWS if key in D else ("stress",)


def paths(root,key):
    views(key)
    if key in D:
        return remote.paths(root,[key])
    return shift.replay.paths(root,key)+[root/f"J020-{key}"]


def driver():
    return {**shift.driver(),**code(__file__,profile,remote,grouped,profile.assignment,profile.dense)}


def design(root,key,view,mode):
    if view not in views(key) or mode not in MODES:
        raise ValueError("Unregistered context")
    if key in D:
        return remote.design(remote.check(root,key,mode),key,view,mode)
    return shift.design(root,key,mode)[1]


def observed(root,key,mode):
    views(key)
    if key in D:
        yield from remote.cases(root,key,mode)
    else:
        yield shift.observed(root,key,mode)


def file(folder,view,mode):
    return folder/f"{view}-{mode}.npz"


def run(dest,key):
    if task_cpus()!=1 or shutil.disk_usage(base()).free<200*1024**3:
        raise ValueError("Require one CPU and adequate space")
    root = base()
    files = paths(root,key)
    source,initial = sources(files),driver()
    clock,details = {},[]
    dest.mkdir()
    for mode in MODES:
        with timed(clock,mode+":contrasts"):
            for view in views(key):
                d = design(root,key,view,mode)
                z = profile.augment(d,check=True)
                if not np.array_equal(z[:,:d.z.shape[1]],d.z):
                    raise ValueError("Changed original evidence")
                np.savez_compressed(file(dest,view,mode),z=z,called=d.called,
                        codes=d.code(),strata=ancestry.strata(d))
        seen = []
        with timed(clock,mode+":development_labels"):
            for obs in observed(root,key,mode):
                d = obs.design
                with np.load(file(dest,d.view,mode),allow_pickle=False) as f:
                    if (not np.array_equal(f["codes"],d.code()) or
                            not np.array_equal(f["called"],d.called) or
                            not np.array_equal(f["z"][:,:d.z.shape[1]],d.z)):
                        raise ValueError("Mismatched context")
                y = ancestry.target(obs)
                np.save(dest/f"{d.view}-{mode}-label.npy",y,allow_pickle=False)
                seen.append(d.view)
                details.append(dict(key=key,view=d.view,mode=mode,rows=len(y),
                         positives=int(y.sum()),called=int(d.called.sum()),features=len(FIELDS[mode])))
        if tuple(seen)!=views(key):
            raise ValueError("Missing views")
    if sources(files)!=source or driver()!=initial:
        raise ValueError("Changed code or inputs")
    table(dest/"rows.tsv",details)
    finish(dest,clock,source,initial,fields=FIELDS,key=key)


def checked(root,key):
    folder = root/f"J021-{key}"
    meta = verify(folder)
    if (meta["key"]!=key or meta["source"]!=sources(paths(root,key)) or meta["driver"]!=driver()
            or {m:tuple(v) for m,v in meta["fields"].items()}!=FIELDS):
        raise ValueError("Incorrect design records")
    return folder


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output")
    ap.add_argument("key",choices=KEYS)
    args = ap.parse_args()
    run(base()/args.output,args.key)
