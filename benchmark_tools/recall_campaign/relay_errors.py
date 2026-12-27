"""R611. Recover the source products and copy-mixing errors of both R608 projections."""
import os
import sys

import numpy as np
from common import REC, HERE, WORKING, digest, equivalent, read, timed, write
from panel import rows
from partial_review import source
from report import table
import influence_errors as err
import relay_challenge as challenge


def tally(blocks):
    result = {k:sum(v[k] for v in blocks) for k in ("tp","within","between")}
    return dict(joins=len(blocks),bad=sum(int(v["within"]+v["between"]>0) for v in blocks),
                pure_error=sum(int(v["tp"]==0) for v in blocks),
                worst_product=max((v["within"]+v["between"] for v in blocks),default=0),**result)


def run(dest):
    dest.mkdir()
    clock,blocks,totals = {},[],[]
    folder = REC/"results/R608-dev"
    job, = rows(HERE/"R608_jobs.tsv")
    meta = source(folder,job["sha256"])
    if meta["code"]!=digest(challenge.__file__):
        raise ValueError("Wrong challenge")
    scores = {(r["condition"]+"_"+r["seed"],r["policy"]):r for r in rows(folder/"cases.tsv")}
    if len(scores)!=80:
        raise ValueError("Unexpected test count")
    for tag,parent in meta["prior"].items():
        original = REC/f"results/R580-{tag}"
        ctl = source(original,parent)
        for n in (24,40):
            root,prior,items = err.tr.histories.parent(int(tag[1:]),n)
            if ctl["parents"][str(n)]!=prior:
                raise ValueError("Changed simulation")
            for r in rows(root/"attempts.tsv"):
                case = r["case"]
                with timed(clock,case):
                    records = {key:scores.pop((case,key)) for key in ("cheap","guard")}
                    info = items[case]
                    if digest(info["truth"])!=info["truth_sha256"] or digest(root/case/"audit.json")!=r["audit"]:
                        raise ValueError("Changed truth")
                    cp = root/case/"out"/WORKING/"high_sensitivity_checkpoint"
                    ids = {v:i for i,v in enumerate((cp/"gene_names.txt").read_text().splitlines())}
                    sp = np.load(cp/"gene_to_species.npy")
                    data = read(info["truth"])
                    truth = {tuple(sorted((ids[x],ids[y]))) for x,y in data["ortholog_pairs"]}
                    family = {ids[x]:k for k,a in data["families"].items() for x in a}
                    a,b = original/case/"groups.npz",folder/case/"groups.npz"
                    if digest(a)!=records["cheap"]["projection"] or digest(b)!=records["guard"]["projection"]:
                        raise ValueError("Prediction mismatch")
                    with np.load(a) as first,np.load(b) as second:
                        if not equivalent(first["control"],second["control"]):
                            raise ValueError("Control mismatch")
                        arms = dict(control=second["control"],cheap=first["cheap"],guard=second["guard"])
                    joined,(counts,) = err.contrast(arms,sp,family,truth,records)
                    if any(counts["both_"+key]!=int(records["guard"]["shared_"+key]) for key in ("tp","fp")):
                        raise ValueError("Changed overlap")
                    flags = dict(taxa=n,condition=r["condition"],seed=r["seed"])
                    blocks.extend(dict(**flags,**rec) for rec in joined)
                    for method in records:
                        desc = tally([v for v in joined if v["method"]==method])
                        totals.append(dict(**flags,method=method,**desc,
                                    shared_tp=counts["both_tp"],shared_fp=counts["both_fp"]))
    if scores or len(totals)!=80:
        raise ValueError("Missing challenge record")
    table(dest/"joins.tsv",blocks)
    table(dest/"summary.tsv",totals)
    write(dest/"verified.json",dict(dataset="audit",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parent=job["sha256"],method=digest(err.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
