"""R440. Coverage and adjudication of matched-site evidence before component selection."""
import os
import sys

import numpy as np

import copy_contrast as method
import event_diagnostic as clocked
from common import REC,digest,timed,write,read
from report import table
from reference import Dataset,contains
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition


def external(d,source):
    data = cache(d,"R439","external")
    z = clocked.cohort(d)
    if not np.array_equal(data["keys"],z["keys"]):
        raise ValueError("Different external candidates")
    keys = z["keys"]
    retained = source["groups"][keys//d.n]==source["groups"][keys%d.n]
    if contains(source["keys"],keys[~retained]).any():
        raise ValueError("Unexpected existing pairs")
    z["site"] = data["values"]
    return {k:v[~retained] for k,v in z.items()}


def internal(d,source):
    z = cache(d,"R439","internal")
    keys = z["keys"]
    bits = cache(d,"R430","resolutions")
    v = cache(d,"R123","votes")
    align = cache(d,"R119","evidence")
    index = np.searchsorted(bits["keys"],keys)
    pos = np.searchsorted(v["keys"],keys)
    if (not np.array_equal(bits["keys"][index],keys) or not np.array_equal(v["keys"][pos],keys)
          or not np.array_equal(align["keys"][index],keys) or np.any(bits["unchanged"][index])
          or contains(source["keys"],keys).any()
          or np.any(source["groups"][keys//d.n]!=source["groups"][keys%d.n])):
        raise ValueError("Different internal candidates")
    lo = np.minimum(bits["weak70_d1"][index],bits["weak70_d2"][index])
    hi = np.minimum(bits["weak90_d1"][index],bits["weak90_d2"][index])
    return dict(keys=keys,site=z["values"],rbh=v["vote"][pos]==2,contradicted=v["other"][pos]>0,
            strict=lo==7,weak70=lo,weak90=hi,align=align["values"][index])


def support(values):
    count,covered,common,sites,direct,copies = values.T
    if np.any((count<covered)|(direct>copies)|(common>sites)):
        raise ValueError("Missing block contrast")
    mask = (count>0)&(count==covered)
    yield "all",count>=0
    yield "absent",count==0
    yield "partial",(count>covered)&(covered>0)
    yield "missing",(count>0)&(covered==0)
    yield "opposed",(covered>0)&(copies<=-2.)
    yield "complete",mask
    for k in (0,1,2,3):
        yield "direct"+str(k),mask&(direct>k)
        yield "either"+str(k),mask&(copies>k)


def results(d,source,kind,z):
    keys = z["keys"]
    controls = [Outcome(r,pairs=source["keys"]) for r in d.refs]
    before = dict(all=np.ones(len(keys),bool),strict=z["strict"],mutual=z["rbh"]&z["strict"])
    for criterion,take in support(z["site"]):
        for layer,mask in before.items():
            selected = keys[take&mask]
            for ref,base in zip(d.refs,controls,strict=True):
                out = addition(ref,base,selected)
                yield dict(endpoint=ref.name,kind=kind,layer=layer,criterion=criterion,
                    proposed=len(selected),**out.summary,**out.change(base))


def inputs(name):
    receipt = REC/f"results/R439-{name}/verified.json"
    if read(receipt)["code"]!=digest(method.__file__):
        raise ValueError("Contrast implementation changed")
    return digest(receipt)


def run(dest):
    method.validate()
    dest.mkdir()
    stamp = inputs("qfo")
    clock,values = {},[]
    with timed(clock,"setup"):
        d = Dataset("qfo")
        source = cache(d,"R135","phy")
    for tag,read_ in (("external",external),("internal",internal)):
        with timed(clock,tag):
            values.extend(results(d,source,tag,read_(d,source)))
    table(dest/"scores.tsv",values)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),input=stamp,files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
