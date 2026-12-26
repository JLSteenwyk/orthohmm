"""R416. Native-pair diagnostics with identical inference on untrimmed and trimmed alignments."""
from collections import Counter
import os
import sys

import numpy as np

import likelihood_score as matched
from common import REC,HERE,digest,timed,write
from panel import rows
from partial_review import source
from report import table
from reference import Dataset,contains
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition
from stress_cli import validate


def channels(forest,native):
    # Generic same-parent masks. Translate legacy names at the data boundary.
    for label,keys in matched.channels(forest,native):
        yield label.replace("fasttree","untrimmed").replace("iqtree","trimmed"),keys


def data(path,stamp):
    meta = source(path,stamp)
    if meta["lock"]["code"]!=digest(HERE/"gap_forest.py"):
        raise ValueError("Different inference")
    known = list(rows(HERE/"R414_mask.tsv"))
    records = list(rows(path/"families.tsv"))
    lookup = {(r["source"],r["family"]):r for r in known}
    matched = Counter((r["source"],r["family"]) for r in records)
    if matched!=Counter(lookup.keys()) or len(lookup)!=len(known):
        raise ValueError("Incomplete trimming")
    for r in records:
        original = lookup[r["source"],r["family"]]
        if (r["matched"]!="True" or r["active"]!=original["active"] or
                original["masked"]!=r["mask"] or original["size"]!=r["size"]):
            raise ValueError("Different source")
        if r["active"]=="True":
            folder = path/(r["source"]+"_"+r["family"])
            if digest(folder/"tree.nwk")!=r["raw"] or digest(folder/"engine.log")!=r["engine_log"]:
                raise ValueError("Different FastTree artifact")
    with np.load(path/"forest.npz") as packet:
        z = dict(packet)
    if (len(z["control"])!=sum(int(r["control"]) for r in records)
            or len(z["alternative"])!=sum(int(r["masked"]) for r in records)
            or np.sum(contains(z["control"],z["alternative"]))!=sum(int(r["shared"]) for r in records)):
        raise ValueError("Wrong overlap")
    return z


def run(dest,label):
    validate()
    dest.mkdir()
    clock,results = {},[]
    with timed(clock,"input"):
        job, = rows(HERE/f"{label}_jobs.tsv")
        root = REC/f"results/{label}-qfo"
        forest = data(root,job["sha256"])
        d = Dataset("qfo")
        baseline = cache(d,"R135","phy")
        prior = {r.name:Outcome(r,pairs=baseline["keys"]) for r in d.refs}
        control = cache(d,"R400","graph")
        if not np.array_equal(forest["control"],control["tree"]) or len(forest["family"])!=d.n:
            raise ValueError("Not the full baseline")
    with timed(clock,"assess"):
        for name,k in channels(forest,baseline["keys"]):
            if np.any(d.sp[k//d.n]==d.sp[k%d.n]) or contains(baseline["keys"],k).any():
                raise ValueError("Not a novel cross-species prediction")
            for ref in d.refs:
                old = prior[ref.name]
                after = addition(ref,old,k)
                change = after.change(old)
                upper = matched.ceiling(ref,old,contains(k,ref.keys))
                if upper["available"]!=change["added_tp"] or change["lost_tp"] or change["removed_fp"]:
                    raise ValueError("Nonadditive result")
                results.append(dict(channel=name,endpoint=ref.name,extra=len(k),
                    **after.summary,**change,**upper))
        table(dest/"scores.tsv",results)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],clock=clock,
           input=job["sha256"],code=digest(__file__),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
