"""R269. Upper bounds and unfiltered outcomes for species-split corner recovery."""
import os
import sys
import numpy as np

from teacher_data import Input
from common import REC, digest, write, timed
from reference import Dataset, contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_graft import mapping
from stress_cli import validate
from flow_witness import witnesses,rec
from backbone import backbone
import cross_corners as model


def opportunity(d,prior,items):
    baselines = [Outcome(r,pairs=prior) for r in d.refs]
    for mode,f in items.items():
        for kind,use in (("all",f["key"]>=0),("corners",f["paths"]>0),("clean",f["clean_paths"]>0),
                         ("separate",f["separate"]),("seeds",f["seed"])):
            extra = f["key"][use]
            all_pairs = np.union1d(prior,extra)
            if len(all_pairs)!=len(prior)+len(extra):
                raise ValueError("Repeated addition")
            for r,before in zip(d.refs,baselines):
                result = Outcome(r,pairs=all_pairs)
                change = result.change(before)
                if change["lost_tp"] or change["removed_fp"]:
                    raise ValueError("Unexpected deletion")
                perfect = Outcome(r,pred=before.pred|result.tp,fp=before.fp)
                yield dict(mode=mode,scope=kind,endpoint=r.name,n=len(extra),
                     **result.summary,**change,upper_f1=perfect.score[2],max_gain=perfect.score[2]-before.score[2])


def run(dataset,dest):
    if dataset!="qfo":
        raise ValueError("Pair-only intervention")
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Input(dataset)
        lca = mapping(d)
        c = cache(d,"R135","phy")
        g,prior = c["groups"],c["keys"]
        active = g[prior//d.n]==g[prior%d.n]
        calls = prior[active]
        p = cache(d,"R201","prior")
        h = rec.Leaders(*(p[k] for k in ("offset","target","score","runner")))
        x,y,gap = backbone(g,d.sp,h)
        cand = model.pack(x,y,d.n)
        unused = ~contains(prior,cand)
        del p
    counts = []
    items = {}
    for mode,take in (("native",np.zeros(len(gap),bool)),("strong",gap>=.05),("unique",gap>0)):
        with timed(clock,mode):
            seeds = np.sort(cand[unused&take])
            if np.any(gap < -1e-6):
                raise ValueError("Negative leader margin")
            data,summary = model.propose(d.sp,lca,calls,seeds)
            x,y = np.divmod(data["key"],d.n)
            if np.any(g[x]!=g[y]) or np.any(contains(prior,data["key"])):
                raise ValueError("Outside protected group")
            statements = witnesses(d.sp,g,h,data["key"])
            if np.any(data["seed"]&(statements[:,0]!=2)):
                raise ValueError("Nonmutual suggestion")
            np.savez_compressed(dest/(mode+".npz"),events=data,votes=statements)
            counts.append(dict(mode=mode,protected=int((~active).sum()),**summary))
            items[mode] = data
    with timed(clock,"bounds"):
        scored = Dataset(dataset)
        if not np.array_equal(d.sp,scored.sp) or d.ids!=scored.ids:
            raise ValueError("Mismatched inputs")
        table(dest/"capacity.tsv",list(opportunity(scored,prior,items)))
        table(dest/"counts.tsv",counts)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__),method=digest(model.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
