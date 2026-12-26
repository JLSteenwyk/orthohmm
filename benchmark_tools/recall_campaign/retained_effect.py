"""R431: adjudicate weak-edge opportunities separately from changed prior calls."""
import os
import sys

import numpy as np

import orthohmm.orthohmm
import leidenalg._c_leiden
from common import REC,digest,timed,write
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from screen_conflicts import remove
from screen_divergence import calls
from screen_inparalogs import addition


def views(bits,free):
    if "keys" not in bits or not np.array_equal(bits["unchanged"]==0,free):
        raise ValueError("Control mismatched")
    names = [k for k in bits if k not in ("unchanged","keys")]
    rows = [bits[k] for k in names]
    if any(len(row)!=len(free) or not np.isin(row,[0,1,3,7]).all() for row in rows):
        raise ValueError("Missing or invalid resolution")
    yield from zip(names,rows)
    yield "union",np.maximum.reduce(rows)
    yield "intersection",np.minimum.reduce(rows)


def sets(bits,free,votes,align):
    if not np.array_equal(bits["keys"][free],votes["keys"]):
        raise ValueError("Votes mismatched")
    direct = (votes["vote"]==2)
    rival = (votes["other"]>0)
    margin = align["values"][free,1]
    for tag,data in views(bits,free):
        yield tag,"omit","all",bits["keys"][(~free)&(data==0)]
        ids = np.nonzero(data[free])[0]
        q = data[free][ids]
        candidates = votes["keys"][ids]
        for key,keep in (("possible",q>0),("certain",q>=3),("strict",q==7)):
            for kind,mask in (("all",keep),("rbh",keep&direct[ids]),("competitor",keep&rival[ids]),
                              ("leader",keep&~rival[ids]&(margin[ids]>0))):
                yield tag,key,kind,candidates[mask]


def bounds(ref,control,output,omit):
    """Unattainable oracle: filter all changes to only the desirable ones."""
    if omit:
        if np.any(output.tp&~control.tp) or output.fp-control.fp:
            raise ValueError("Not a subset")
        best = Outcome(ref,pred=control.pred&(~ref.positive&output.pred|ref.positive),fp=output.fp)
    else:
        if np.any(control.tp&~output.tp) or control.fp-output.fp:
            raise ValueError("Not a superset")
        best = Outcome(ref,pred=control.pred|(output.pred&ref.positive),fp=control.fp)
    return best.score[2]-control.score[2]


def run(dest):
    dest.mkdir()
    clock,records = {},[]
    with timed(clock,"setup"):
        d = Dataset("qfo")
    source,current,_,_,tree,align,votes,free = calls(d,clock)
    with timed(clock,"read"):
        bits = cache(d,"R430","resolutions")
        if not np.array_equal(bits["keys"],tree["keys"]):
            raise ValueError("Mismatch")
    with timed(clock,"diagnose"):
        for name,confidence,evidence,keys in sets(bits,free,votes,align):
            omit = confidence=="omit"
            for r,prior in zip(d.refs,current,strict=True):
                run_ = (remove if omit else addition)(r,prior,keys)
                delta = run_.change(prior)
                good = delta["lost_tp" if omit else "added_tp"]
                bad = delta["removed_fp" if omit else "added_fp"]
                records.append(dict(variant=name,confidence=confidence,evidence=evidence,
                    endpoint=r.name,pairs=len(keys),adjudicated=good+bad,
                    raw_fraction=good/(good+bad) if good+bad else None,
                    oracle_delta_f= bounds(r,prior,run_,omit),**delta))
        table(dest/"effects.tsv",records)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
         code=digest(__file__),source=["R430","R135","R119","R122","R123"],
         files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
