"""R470. Replay original screens and contrast external and local competition."""
import os
import sys
from unittest.mock import patch
import numpy as np
import fragment_competition as model
import screen_spaced as prior
from common import REC,HERE,timed,write,digest
from panel import rows
from report import table
from screen_bridge import get_hits
from screen_combine import cache
from screen_sparse import read_extra


def data(d):
    a = read_extra(d,"R053")
    b = cache(d,"R185","hits")
    return [get_hits(d),tuple(a[k] for k in ("x","y","score")),
            tuple(b[k][b["old"]==0] for k in ("x","y","score"))]


def options(g,sp,f,hits,local):
    yield "control",[v for v in model.match.policies(f) if v[0] in model.BASES],None
    for band in (64,192):
        z = model.extract(g,sp,f,hits,local,band)
        tests = [(str(band)+":"+label,take,dual) for label,take,dual in model.masks(f,z)]
        yield str(band),tests,z


def compare(d,mode,g,f,source,hits,local,old,dest,clock):
    size,_,_,bits = model.composition(g,d.sp)
    expected = {(r["experiment"],r["endpoint"]):r for r in rows(HERE/"R186_scores.tsv")
                if r["mode"]==mode and r["experiment"] in model.BASES}
    out = []
    it = options(g,d.sp,f,hits,local)
    for key in ("control","64","192"):
        with timed(clock,mode+"_prepare_"+key):
            label,tests,features = next(it)
            if label!=key:
                raise ValueError("Wrong evidence")
            if features is not None:
                np.savez(dest/(mode+label+".npz"),**features)
        # Reuse the R186 evaluation unchanged, replacing only its masks.
        with timed(clock,mode+"_screen_"+key),patch.object(prior.model,"policies",lambda _:iter(tests)):
            for r in prior.compare(d,mode,old,source,g,f,size,bits):
                if label=="control":
                    stored = expected[r["experiment"],r["endpoint"]]
                    if any(r[k]!=float(stored[k]) for k in ("tp","fp","fn","precision","recall","f1",
                                                            "native","joins","extra_pairs")):
                        raise ValueError("Changed control")
                out.append(r)
    if len(out)!=51*len(d.refs):
        raise ValueError("Incomplete screen")
    return out


def run(name,dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = prior.Dataset(name)
        local = cache(d,"R469","evidence")
        hits = data(d)
        old = prior.controls(d)[-1]
    records = []
    for mode in ("seq","phy"):
        source = cache(d,"R135",mode)
        g = prior.compact(source["groups"])
        f = cache(d,"R186",mode)
        records.extend(compare(d,mode,g,f,source,hits,local,old,dest,clock))
    table(dest/"scores.tsv",records)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),policy=digest(model.__file__),previous=digest(prior.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
