"""R443. Independent direct implementation of the fixed matched-site rule."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import disjoint_transfer as predecessor
import contrast_combine as decision
from orthohmm.phylogeny_pipeline import family_requires_reconciliation
from common import HERE,REC,WORKING,PHY,digest,labels,read,task_cpus,timed,write
from copy_contrast import evaluate
from panel import rows
from partial_review import source
from report import table
from reference import contains
from screen_graft import mapping

trial = predecessor.trial
prior = predecessor.prior
old = predecessor.old
model = predecessor.previous.protocol.model
SIZES = {**predecessor.previous.audit.panel.SEEDS,**trial.controls.SEEDS}
POLICY = dict(external="narrow_tree:young.1.all",internal="weak70_certain:young.1.all")


def lock():
    screen, = rows(HERE/"R442_screen.tsv")
    if decision.lock()!=POLICY or screen["advance"]!="True" or screen["experiment"]!="site":
        raise ValueError("Not locked")
    for name in ("ob","three","qfo"):
        job, = (v for v in rows(HERE/"R442_jobs.tsv") if v["dataset"]==name)
        proof = source(REC/f"results/R442-{name}",job["sha256"])
        if proof["lock"]!=POLICY or proof["code"]!=digest(decision.__file__):
            raise ValueError("Different input experiment")
    return dict(recipe=POLICY,seal=digest(HERE/"R442_jobs.tsv"),code=digest(__file__),
                foundation=digest(predecessor.__file__),site=digest(evaluate.__code__.co_filename))


def site_mask(v):
    count,usable,_,n,_,strength = v.T
    return ((count==0)&(n>=48))|((count>0)&(usable==count)&(strength>1))


def short_external(z):
    return z["strict"]&z["valid"]&(z["votes"]>=3)&(z["local"]>=1./1.5)&(z["local"]<=1.5)


def short_internal(z):
    return (z["weak70"]>=3)&(z["align"][:,0]>0)&(z["align"][:,3]<=0)&~z["contradicted"]


def project(z,g,sp,eligible):
    # Rank reciprocal leaders first, then prefer paths shorter than
    # within-species competitors in that tier. No novel topology here.
    ids = np.flatnonzero(eligible)
    if not len(ids):
        return g.copy(),z["keys"][:0],0
    keys = z["keys"][ids]
    rb = z["rbh"][ids]
    rank = np.lexsort((keys,np.abs(np.log(z["local"][ids])),~rb,~(z["inside"][ids]&rb)))
    merge = predecessor.recipe.event.merge
    state = merge.inventory(g,sp,keys)
    return merge.selected(g,keys,state,rank,4)


def isolated(d,base,hits,g,native,lca,path,depth):
    families = predecessor.previous.roster(base)
    if not families:
        return g,native[:0],0,0
    with np.load(base/"calls.npz") as f:
        z = dict(f)
    graph = old.model.prior.extract(d,z["family"],z["pairs"],hits)
    if not np.array_equal(graph["lca"],lca):
        raise ValueError("Changed species guide")
    fragments = []
    for i,genes in enumerate(families):
        prior_votes = predecessor.previous.from_tree(d,base,z,genes,i,lca,depth,path)
        if prior_votes is None:
            continue
        a,b = np.divmod(prior_votes["keys"],d.n)
        keep = prior_votes["old"]&short_external(prior_votes)&(g[a]!=g[b])
        if not keep.any():
            continue
        considered = {k:v[keep] for k,v in prior_votes.items()}
        aligned = predecessor.chars(base,f"Family{i:07d}.faa",genes,d.names)
        x,y = np.searchsorted(genes,a[keep]),np.searchsorted(genes,b[keep])
        if not np.array_equal(np.asarray(genes)[x],a[keep]) or not np.array_equal(np.asarray(genes)[y],b[keep]):
            raise ValueError("Changed family order")
        considered["site"] = evaluate(aligned,d.sp[genes],x,y)
        fragments.append(considered)
    if not fragments:
        return g,native[:0],0,len(families)
    scored = model.assemble(fragments)
    scored["rbh"] = contains(graph["rbh"],scored["keys"])
    if contains(native,scored["keys"]).any():
        raise ValueError("Already called")
    return (*project(scored,g,d.sp,site_mask(scored["site"])),len(families))


def within(d,groups,species,h,g,native,lca,depth):
    base = d.out/PHY
    sha = digest(base/"species_tree.rooted.nwk")
    can = labels(groups,d.n)
    root = g.astype(np.int64)*d.n+can
    valid = root[native//d.n]==root[native%d.n]
    expected = native[valid]
    n = np.bincount(can[expected//d.n],minlength=len(groups))
    result = []
    trees,total,proposed = 0,0,0
    for i,part in enumerate(groups):
        ids = {d.names[k]:k for k in part}
        if not family_requires_reconciliation(list(ids),species):
            continue
        genes = np.sort(np.asarray(part,np.int64))
        tree,check = old.parse(base,i,ids)
        if check["species_tree_sha256"]!=sha:
            raise ValueError("Changed guide")
        eligible = []
        for cut,weight in [(0.,1),(.7,1),(.7,2)]:
            pieces,_ = old.solve.reconcile(tree,ids,d.sp,lca,depth,cut,weight)
            keys,bits = predecessor.project(*old.flatten(pieces,genes,d.n),root)
            if not cut:
                if len(keys)!=n[i] or not contains(expected,keys).all():
                    raise ValueError("Non-equivalent control")
                total += len(keys)
            else:
                eligible.append(keys[(bits>=3)&~contains(native,keys)])
        trees += 1
        pairs = np.intersect1d(*eligible,assume_unique=True)
        if not len(pairs):
            continue
        proposed += len(pairs)
        a,b = np.divmod(pairs,d.n)
        x,y = np.searchsorted(genes,a),np.searchsorted(genes,b)
        chars = predecessor.chars(base,f"Family{i:07d}.faa",genes,d.names)
        align = predecessor.quartet(predecessor.alignment_scores(chars),d.sp[genes],x,y)
        _,veto = predecessor.confirm(pairs,d.sp,h)
        mask = (veto==0)&(align[:,0]>0)&(align[:,3]<=0)
        if mask.any():
            sites = evaluate(chars,d.sp[genes],x[mask],y[mask])
            result.append(pairs[mask][site_mask(sites)])
    return np.sort(np.concatenate(result+[native[:0]])),trees,total,proposed


def predict(root,base,dest):
    files,seqs,species,_,_,names,sp,groups,_ = prior.load(root)
    ids = {x:i for i,x in enumerate(names)}
    d = SimpleNamespace(n=len(names),root=root,out=root/"out",ids=ids,names=names,sp=sp)
    g = prior.projected_groups(root,ids)
    native = prior.native_pairs(d.out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    with np.load(base/"projection.npz") as z:
        if not np.array_equal(g,z["original"]) or not np.array_equal(native,z["native"]):
            raise ValueError("Different original predictions")
    _,_,*hits = prior.trial.load_accuracy_checkpoint(d.out/WORKING/"high_sensitivity_checkpoint")
    lca = mapping(d)
    path,depth = predecessor.paths(d,lca)
    new,a,njoin,parents = isolated(d,base,hits,g,native,lca,path,depth)
    h = predecessor.independent_leaders(d,files,seqs,hits,dest)
    b,trees,total,count = within(d,groups,species,h,g,native,lca,depth)
    extra = predecessor.recipe.check(g,new,sp,native,a,b)
    np.savez_compressed(dest/"projection.npz",original=g,final=new,native=native,extra=extra,joins=njoin,
                         external=a,internal=b)
    meta = dict(joins=njoin,added=len(extra),parents=parents,retained=trees,control=total,
                proposed=count,used_a=len(a),used_b=len(b))
    return ids,native,g,new,extra,meta


def cases(i):
    base = REC/f"results/R410-p{i}"
    job, = (r for r in rows(HERE/"R410_jobs.tsv") if r["dataset"]==f"p{i}")
    receipt = source(base,job["sha256"])
    for size in SIZES:
        items,folder,sha = trial.inputs(size,i)
        if receipt["controls"][str(size)]!=sha:
            raise ValueError("Different controls")
        for item in items:
            yield item,folder,base/item["parent"]


def run(dest,i):
    stamp = lock()
    dest.mkdir()
    attempts,scores,clock = [],[],{}
    for item,folder,base in cases(i):
        name = item["parent"]
        root = folder/name/"phy"
        control = read(root/"status.json")
        if control["status"]!="complete":
            raise ValueError("Control changed")
        with timed(clock,name):
            output = predict(root,base,dest/name)
            details = predecessor.previous.audit.tag(item)
            attempts.append(dict(**details,status="complete",**output[-1]))
            scores.extend(dict(**details,**r) for r in trial.previous.score(output,item,control))
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(dataset=f"p{i}",clock=clock,job=os.environ["SLURM_JOB_ID"],
          lock=stamp,files={str(p.relative_to(dest)):digest(p)
            for p in dest.rglob("*") if p.is_file() and not p.is_symlink()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
