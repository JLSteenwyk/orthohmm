"""R409. Recompute only the prespecified R408 candidate from raw trees and HMM hits."""
import os
import sys

import numpy as np

import complement as screen
import calibration_score as calibration
from common import HERE,REC,WORKING,PHY,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table
from reference import contains
from screen_combine import cache

design = screen.study.design
model = design.model
features = calibration.fit.pairs
tree = features.design.tree
RULE = "0:unanimous:all"


def lock():
    model.prior.validate()
    tests = [r for r in rows(HERE/"R408_screen.tsv") if r["advance"]=="True"
             and ":open:" not in r["experiment"]]
    if len(tests)!=7 or max(tests,key=lambda r:float(r["mean_F1"]))["experiment"]!=RULE:
        raise ValueError("Bad prespecified nominee")
    if any(source(REC/f"results/R408-{r['dataset']}",r["sha256"])["code"]!=digest(screen.__file__)
           for r in rows(HERE/"R408_jobs.tsv")):
        raise ValueError("Changed design")
    item, = rows(HERE/"R393_jobs.tsv")
    training = REC/"results/R393-calibration"
    meta = source(training,item["sha256"])
    if (meta["code"]!=digest(calibration.fit.__file__) or
        read(training/"selection.json")["selection"]!={"cut":.97,"weight":"pairs","tp":717932,"fp":476}):
        raise ValueError("Changed score model")
    return dict(rule=RULE,choice=digest(HERE/"R408_screen.tsv"),inputs=digest(HERE/"R408_jobs.tsv"),
           model=item["sha256"],files={p.__name__:digest(p.__file__) for p in
            (features,calibration.fit,calibration,design.solve,design,tree,screen,screen.merge,model,model.prior)},
           run=digest(__file__))


def fitted():
    with np.load(REC/"results/R393-calibration/pairs.npz") as z:
        return dict(z)


def raw(folder,records,d,seqs,species,lca,depth):
    with np.load(folder/"calls.npz") as dataset:
        z = dict(dataset)
    x = z["pairs"]//d.n
    parent = z["family"][x]
    stamps = []
    for j,genes in enumerate(records):
        name = f"Family{j:07d}"
        file = folder/"gene_trees"/(name+".raw.nwk")
        old = parent==j
        baseline = z["pairs"][old]
        if not np.array_equal(np.flatnonzero(z["family"]==j),genes):
            raise ValueError("Mismatched record")
        names = [d.names[g] for g in genes]
        if not tree.pipeline.family_requires_reconciliation(names,species):
            if file.exists() or len(baseline)!=len(genes)*(len(genes)-1)//2:
                raise ValueError("Unexpected bypass")
            continue
        ids = dict(zip(names,genes,strict=True))
        t,check = design.parse(folder,j,ids)
        if check["species_tree_sha256"]!=digest(d.out/PHY/"species_tree.rooted.nwk"):
            raise ValueError("Different guide for reconciliation")
        replay,_ = design.solve.reconcile(t,ids,d.sp,lca,depth,0,1)
        if not np.array_equal(baseline,design.flatten(replay,genes,d.n)[0]):
            raise ValueError("Zero-contraction mismatch")
        corrected,_ = design.solve.reconcile(t,ids,d.sp,lca,depth,.9,1)
        keys,flags = design.flatten(corrected,genes,d.n)
        both = keys[flags>=3]
        strict = keys[(flags==7)&~contains(baseline,keys)]
        # Preserve the legacy feature representation before any contraction.
        rooted = folder/"gene_trees"/(name+".rooted.nwk")
        ij = np.searchsorted(genes,np.column_stack(np.divmod(baseline,d.n)))
        values = features.features(rooted.read_text(),names,np.array([species[k] for k in names]),
                    np.array([len(seqs[k]) for k in names]),ij,z["high"][old])
        stamps.append(dict(key=name,raw=check["raw_tree_sha256"],rooted=check["rooted_tree_sha256"]))
        yield baseline,values,both,strict,stamps[-1]


def ranks(g,sp,prior,original,probability,supported,novel,direct,mutual):
    # Score-based competition is evaluated before applying the topology veto.
    old = calibration.evidence(original,g,sp,prior,probability,.97)
    extra = old["keys"]
    i = np.flatnonzero(old["mutual"]&old["calibrated"]&contains(supported,extra))
    c = extra[i[np.lexsort((extra[i],-old["p"][i]))]]
    d = novel[g[novel//len(g)]!=g[novel%len(g)]]
    d = d[np.lexsort((d,~contains(direct,d),~contains(mutual,d)))]
    if len(np.intersect1d(c,d)):
        raise ValueError("Non-disjoint candidate decisions")
    return c,d


def project(d,seqs,species,parents,g,native,hits):
    expected = tree.isolated(d.pre,d.can,d.sp,1000)
    groups = [part for _,current in parents for part in current]
    if sorted(groups)!=sorted(expected):
        raise ValueError("Different parent pool")
    if not groups:
        empty = np.empty(0,np.int64)
        return g,empty,0,empty,empty,[]
    membership = np.full(d.n,-1,np.int32)
    for i,genes in enumerate(groups):
        membership[genes] = i
    evidence = model.prior.extract(d,membership,np.empty(0,np.int64),hits)
    lca = evidence["lca"]
    depth = [0]*len(lca)
    for v,children in reversed(model.postorder(lca,int(d.sp.max())+1)):
        for c in children:
            depth[c] = depth[v]+1
    original,prob,supported,novel,stamps = [],[],[],[],[]
    fit = fitted()
    for folder,records in parents:
        keys,feats = [],[]
        for baseline,x,both,extra,stamp in raw(folder,records,d,seqs,species,lca,depth):
            keys.append(baseline)
            feats.append(x)
            supported.append(both)
            novel.append(extra)
            stamps.append(stamp)
        if keys:
            original.extend(keys)
            prob.append(calibration.fit.score(np.vstack(feats),fit))
    if not original:
        empty = np.empty(0,np.int64)
        return g,empty,0,empty,empty,stamps
    base = np.concatenate(original)
    order = np.argsort(base)
    c,d_new = ranks(g,d.sp,native,base[order],np.concatenate(prob)[order],np.sort(np.concatenate(supported)),
                np.sort(np.concatenate(novel)),evidence["keys"],evidence["rbh"])
    one,first,a = screen.apply(g,d.sp,c,1)
    after,second,b = screen.apply(one,d.sp,d_new,4)
    extra = np.union1d(first,second)
    if (contains(native,extra).any() or np.any(after[extra//d.n]!=after[extra%d.n]) or
            np.any(d.sp[extra//d.n]==d.sp[extra%d.n]) or len(extra)!=len(first)+len(second)):
        raise ValueError("Changed original pairs")
    return after,extra,a+b,c,d_new,stamps


def record(dest,g,native,result):
    after,extra,n,c,d,stamps = result
    np.savez_compressed(dest/"projection.npz",original=g,native=native,final=after,extra=extra,
                        calibrated=c,parsimony=d,joins=n)
    write(dest/"trees.json",stamps)
    return dict(added=len(extra),joins=n,c=len(c),d=len(d),active_trees=len(stamps))


def real(name,dest):
    proof = lock()
    dest.mkdir()
    clock = {}
    with timed(clock,"parents"):
        d = model.prior.Input(name)
        u,seqs,species = calibration.design.control(name)
        d.names = u.names
        if list(d.ids)!=list(d.names):
            raise ValueError("Names mismatch")
        parents = []
        for label in design.LABELS[name]:
            p = REC/f"results/{label}-{name}"
            r, = (q for q in rows(HERE/f"{label}_jobs.tsv") if q["dataset"]==name)
            source(p,r["sha256"])
            parents.append((p,read(p/"records.json")))
        d.checkpoint = d.out/WORKING/"high_sensitivity_checkpoint"
        base = cache(d,"R135","phy")
    with timed(clock,"recompute"):
        result = project(d,seqs,species,parents,base["groups"],base["keys"],model.prior.get_hits(d))
        after,keys,count,c,p,_ = result
    with timed(clock,"compare"):
        _,cc,dd = screen.nominate(base["groups"],cache(d,"R401","balanced"),
                      cache(d,"R396","proposed"),cache(d,"R406","weak90_d1"))
        if not np.array_equal(cc["unanimous"],c) or not np.array_equal(dd,p):
            raise ValueError("Different candidate order")
        original,extra,n = screen.join(base["groups"],d.sp,c[:0],cc["unanimous"],dd,False)
        if not np.array_equal(original,after) or not np.array_equal(keys,extra) or n!=count:
            raise ValueError("Different predictions")
        expected = [r for r in rows(HERE/"R408_scores.tsv") if r["dataset"]==name and r["experiment"]==RULE]
        if not expected or any((int(q["extra_pairs"]),int(q["joins"]))!=(len(extra),n) for q in expected):
            raise ValueError("Screen mismatch")
        entry = record(dest,base["groups"],base["keys"],result)
        table(dest/"replay.tsv",[dict(**entry,same=True)])
    if proof!=lock():
        raise ValueError("Inputs changed")
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          lock=proof,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    real(sys.argv[1],REC/"results"/sys.argv[2])
