"""R395 raw pair diagnostic; R396 measured group and native effects of the locked rule."""
import os
import sys
import time

import numpy as np
import calibration_fit as fit
import calibration_real as design
import teacher_merge as merge
import teacher_votes as votes
from common import HERE, REC, digest, read, timed, write
from panel import rows
from partial_review import source
from report import table
from reference import Dataset, contains
from scores import Outcome
from screen_combine import cache
from screen_islands import controls
from screen_inparalogs import addition
from screen_outgroup import score

PRIMARY = "calibrated_mutual_1"


def locked(name):
    trained = REC/"results/R393-calibration"
    rec, = rows(HERE/"R393_jobs.tsv")
    meta = source(trained,rec["sha256"])
    choice = read(trained/"selection.json")["selection"]
    if choice is None or meta["code"]!=digest(fit.__file__) or meta["build"]!=digest(HERE/"R392b_jobs.tsv"):
        raise ValueError("No matching model")
    raw = [dict(weight=r["weight"],cut=float(r["cut"]),condition=r["condition"],
                 taxa=int(r["taxa"]),tp=int(r["tp"]),fp=int(r["fp"])) for r in rows(trained/"strata.tsv")]
    if choice!=fit.choose(raw):
        raise ValueError("Unverified validation threshold")
    folder = REC/f"results/R394-{name}"
    original, = (r for r in rows(HERE/"R394_jobs.tsv") if r["dataset"]==name)
    info = source(folder,original["sha256"])
    if (info["features"]!=digest(fit.pairs.__file__) or info["code"]!=digest(design.__file__) or
        tuple(info["fields"])!=fit.pairs.FIELDS):
        raise ValueError("Incompatible evidence")
    with np.load(trained/(choice["weight"]+".npz")) as z:
        model = dict(z)
    with np.load(folder/"input.npz") as z:
        return dict(input=original["sha256"],fit=rec["sha256"],**choice), model, dict(z)


def evidence(keys, g, sp, prior, p, cut):
    n = len(g)
    a,b = np.divmod(keys,n)
    if (len(p)!=len(keys) or np.any(np.diff(keys)<=0) or np.any(sp[a]==sp[b]) or
            not np.isfinite(p).all() or np.any(p<0) or np.any(p>1)):
        raise ValueError("Invalid prediction")
    best = votes.rival(a,b,sp,p)
    # Previous assignments outside this forest never move. Block endpoints with
    # their own native partners, unless those partners are the present prediction.
    left,right = np.divmod(prior,n)
    active = np.zeros(n,bool)
    active[a] = active[b] = True
    width = int(sp.max())+1
    q = active[left] | active[right]
    occupied = np.unique(np.r_[left[q]*width+sp[right[q]],right[q]*width+sp[left[q]]])
    free = ~contains(occupied,a*width+sp[b]) & ~contains(occupied,b*width+sp[a])
    new = (g[a]!=g[b]) & ~contains(prior,keys)
    chosen = p>=cut
    clean = (p>best)&free
    return dict(keys=keys[new],p=p[new],calibrated=chosen[new],mutual=clean[new])


def rules(z):
    for label,take in (("raw",np.ones(len(z["keys"]),bool)),("calibrated",z["calibrated"])):
        yield label,take
        yield label+"_mutual",take & z["mutual"]


def variants(g,sp,z):
    state = merge.inventory(g,sp,z["keys"])
    for label,mask in rules(z):
        p = z["p"] if label.startswith("calibrated") else np.zeros_like(z["p"])
        for cap in (1,2,4):
            wall,cpu = time.monotonic(),time.process_time()
            at = np.flatnonzero(mask)
            order = at[np.lexsort((z["keys"][at],-p[at]))]
            new,extra,joins = merge.selected(g,z["keys"],state,order,cap)
            cost = dict(wall_s=time.monotonic()-wall,cpu_s=time.process_time()-cpu,selected=len(at),
                        outside_group=len(order)-len(extra))
            yield f"{label}_{cap}",new,extra,joins,cost


def direct(d,prior,z,dest):
    data = []
    for ref in d.refs:
        old = Outcome(ref,pairs=prior)
        for label,take in rules(z):
            keys = z["keys"][take]
            after = addition(ref,old,keys)
            data.append(dict(experiment=label,endpoint=ref.name,selected=len(keys),
                             **after.summary,**after.change(old)))
    table(dest/"scores.tsv",data)


def run(name,dest,probe):
    fit.pairs.design.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"predict"):
        proof,model,data = locked(name)
        d,seqs,species = design.control(name)
        del seqs,species
        d.ids = {name:j for j,name in enumerate(d.names)}
        from common import WORKING, frozen
        sp = np.load(frozen(name)/"out"/WORKING/"high_sensitivity_checkpoint/gene_to_species.npy")
        d.name = name
        base = cache(d,"R135","phy")
        p = fit.score(data["features"],model)
        z = evidence(data["keys"],base["groups"],sp,base["keys"],p,proof["cut"])
        np.savez_compressed(dest/"proposed.npz",**z)
        if not probe:
            for arm,new,extra,joins,cost in variants(base["groups"],sp,z):
                if arm==PRIMARY:
                    np.savez_compressed(dest/"locked.npz",groups=new,keys=extra,joins=joins)
    with timed(clock,"evaluate"):
        panel = Dataset(name)
        if not np.array_equal(panel.sp,sp) or panel.ids!=d.ids:
            raise ValueError("Universe mismatch")
        if probe:
            if name!="qfo":
                raise ValueError("Direct diagnostic only for native pair endpoints")
            direct(panel,base["keys"],z,dest)
        else:
            def verified():
                for result in variants(base["groups"],sp,z):
                    k,new,keys,count,_ = result
                    if k==PRIMARY:
                        with np.load(dest/"locked.npz") as data:
                            if (not np.array_equal(new,data["groups"]) or not np.array_equal(keys,data["keys"])
                                      or int(data["joins"])!=count):
                                raise ValueError("Non-reproducible projection")
                    yield result
            score(panel,dest,base,controls(panel)[-1]["phy"],verified())
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,proof=proof,
          code=digest(__file__),probe=bool(probe),main=PRIMARY,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],int(sys.argv[3]))
