"""Check all previously successful extractions against the symmetric recomputation."""
import argparse
from itertools import product

import numpy as np

from common import timed
from joint_evidence import base,code,finish,sources,verify
from report import table
from witness_extract import MODES,VIEWS
import ancestry_features as first
import remote_dense as second


def compare(old,new,stage,mode):
    if old.keys()!=new.keys():
        raise ValueError("Changed keys")
    fields = first.FIELDS[mode] if stage=="J008" else second.FIELDS[mode]
    changed = 0
    peak = 0.
    for k in old:
        a,b = old[k],new[k]
        if a.shape!=b.shape or a.dtype!=b.dtype:
            raise ValueError("Changed representation")
        if np.array_equal(a,b):
            continue
        if k!="z" or stage not in ("J008","J013"):
            raise ValueError("Changed nominations, calls or search evidence")
        if not np.isfinite(a).all() or not np.isfinite(b).all():
            raise ValueError("Non-finite feature")
        nz = a!=b
        for i in np.flatnonzero(nz.any(axis=0)):
            if fields[i].removeprefix("filled_") not in first.TRIPLET[1:8]:
                raise ValueError("Change outside triplet arithmetic")
        changed = int(nz.sum())
        peak = float(np.max(np.abs(a-b)))
    return dict(changed=changed,peak=peak)


def run(dest):
    root = base()
    clock,files,rows = {},[],[]
    dest.mkdir()
    driver = code(__file__,first,second)
    for stage,completed in (("J008",7),("J012",7),("J013",6)):
        with timed(clock,stage):
            for i in range(completed):
                key = "D"+str(i)
                old,new = root/f"{stage}-{key}",root/f"{stage}b-{key}"
                files.extend([old,new])
                if verify(old)["key"]!=key or verify(new)["key"]!=key:
                    raise ValueError("Changed simulation")
                for view,mode in product(VIEWS,MODES):
                    path = view+"-"+mode+".npz"
                    with np.load(old/path,allow_pickle=False) as a,np.load(new/path,allow_pickle=False) as b:
                        result = compare(a,b,stage,mode)
                    rows.append(dict(stage=stage,key=key,view=view,mode=mode,**result))
    table(dest/"parity.tsv",rows)
    finish(dest,clock,sources(files),driver,changed=sum(r["changed"] for r in rows),
           peak=max(r["peak"] for r in rows))


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("output")
    args = ap.parse_args()
    run(base()/args.output)
