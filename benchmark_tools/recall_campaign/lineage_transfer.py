"""R458/R462: direct implementation of locked A+L, external families only."""
import os
import sys
from types import SimpleNamespace

import numpy as np

import lineage_joint as recipe
import contrast_controls as controls
import event_rates as rate
from common import HERE,REC,WORKING,PHY,digest,read,timed,write
from panel import rows
from partial_review import source
from reference import contains
from report import table

prev = recipe.contrast
stage = recipe.trial.study.stage
prior = prev.prior
POLICY = "A+L"


def lock():
    nominated = recipe.choose(list(rows(HERE/"R457_screen.tsv")),list(rows(HERE/"R457_scores.tsv")))
    if nominated!=POLICY:
        raise ValueError("Unrecognized lineage nomination")
    studies = {}
    for j in rows(HERE/"R457_jobs.tsv"):
        record = source(REC/f"results/R457-{j['dataset']}",j["sha256"])
        if record["code"]!=digest(recipe.__file__) or record["study"]!=digest(recipe.trial.__file__):
            raise ValueError("Changed nomination")
        studies[j["dataset"]] = j["sha256"]
    if set(studies)!={"ob","three","qfo"}:
        raise ValueError("Incomplete projection sources")
    return dict(policy=POLICY,studies=studies,recipe=prev.lock(),method=digest(__file__),
                block=digest(stage.__file__),choice=digest(HERE/"R457_screen.tsv"))


def resolve(g,sp,parts):
    # A+L first preserves all calibrated anchor nominees. Every L nominee
    # is reciprocal, directly connected and already on the family tree.
    def combine(name):
        return np.concatenate([v[name] for v in parts])
    if not parts:
        return g.copy(),np.empty(0,np.int64),0,np.empty(0,np.int64)
    keys = combine("keys")
    if len(keys)!=len(np.unique(keys)):
        raise ValueError("Repeated link")
    eligible = combine("a")
    rb = combine("rbh")
    l = combine("l")&~eligible
    if (l&~rb).any():
        raise ValueError("Non-reciprocal lineage link")
    ix = np.flatnonzero(eligible)
    first = ix[np.lexsort((keys[ix],np.abs(np.log(combine("local")[ix])),~rb[ix],
                          ~(rb&combine("inside"))[ix]))]
    ix = np.flatnonzero(l)
    last = ix[np.lexsort((keys[ix],-combine("gap")[ix],-combine("identity")[ix]))]
    selected = keys[np.r_[first,last]]
    new,extra,count = recipe.projection(g,sp,selected)
    return new,extra,count,np.intersect1d(extra,keys[last],assume_unique=True)


def family(d,folder,i,genes,tree,old,graph,g,order,path):
    if tree is None or not len(old):
        return None
    genes = np.asarray(genes)
    a,b = np.divmod(old,d.n)
    x,y = np.searchsorted(genes,a),np.searchsorted(genes,b)
    if not np.array_equal(genes[x],a) or not np.array_equal(genes[y],b):
        raise ValueError("Tree and calls disagree")
    names = [d.names[k] for k in genes]
    sp = d.sp[genes]
    z = rate.opportunities(tree,names,sp,graph["lca"],path,x,y)
    rb = contains(graph["rbh"],old)
    active = g[a]!=g[b]
    a0 = prev.short_external(z)&active
    l0 = rb&z["strict"]&active
    if not (a0|l0).any():
        return None
    seq = stage.chars(folder,f"Family{i:07d}.faa",genes,d.names)
    anchor = np.zeros(len(old),bool)
    if a0.any():
        anchor[a0] = prev.site_mask(prev.evaluate(seq,sp,x[a0],y[a0]))
    l0 &= ~anchor
    identity = np.zeros(len(old),np.float32)
    gap = np.zeros(len(old))
    accepted = np.zeros(len(old),bool)
    if l0.any():
        post = stage.traversal(tree,{k:j for j,k in enumerate(names)})
        sim = stage.alignment_scores(seq)
        # A species split is irrelevant if it has no possible L pair.
        required = np.unique(graph["lca"][sp[x[l0]],sp[y[l0]]])
        subset = [(u,kids) for u,kids in order if u in required]
        blocks,_,_ = stage.extract(post,sp,graph["lca"],subset,sim)
        for block in blocks:
            u,v = block["x"],block["y"]
            pairs = np.minimum(genes[u],genes[v]).astype(np.int64)*d.n+np.maximum(genes[u],genes[v])
            take = contains(old,pairs)
            at = np.searchsorted(old,pairs[take])
            accepted[at] = True
            gap[at] = np.maximum(block["raw"][take],block["centered"][take])
            identity[at] = sim[u[take],v[take]]
    lineage = accepted&l0
    keep = anchor|lineage
    if not keep.any():
        return None
    return dict(keys=old[keep],a=anchor[keep],l=lineage[keep],rbh=rb[keep],
                local=z["local"][keep],inside=z["inside"][keep],gap=gap[keep],identity=identity[keep])


def process(d,base,hits,g,native):
    families = prev.predecessor.previous.roster(base)
    if not families:
        return g,native[:0],0,native[:0],0
    with np.load(base/"calls.npz") as z:
        graph = stage.guide.prior.extract(d,z["family"],z["pairs"],hits)
    guide = graph["lca"]
    order = stage.guide.postorder(guide,int(d.sp.max())+1)
    path,depth = prev.predecessor.paths(d,guide)
    old = graph["tree"]
    membership = graph["membership"]
    groups = membership[old//d.n]
    check = digest(d.out/PHY/"species_tree.rooted.nwk")
    proposals = []
    for i,genes in enumerate(families):
        if not np.array_equal(np.flatnonzero(membership==i),genes):
            raise ValueError("Changed family order")
        ids = {d.names[k]:k for k in genes}
        pairs = old[groups==i]
        if not (base/"gene_trees"/f"Family{i:07d}.raw.nwk").exists():
            if len(pairs)!=len(genes)*(len(genes)-1)//2 or len(set(d.sp[genes]))!=len(genes):
                raise ValueError("Missing gene tree")
            continue
        tree,meta = stage.tree_replay.parse(base,i,ids)
        calls,_ = stage.tree_replay.solve.reconcile(tree,ids,d.sp,guide,depth,0.,1)
        if meta["species_tree_sha256"]!=check or not np.array_equal(stage.tree_replay.flatten(calls,genes,d.n)[0],pairs):
            raise ValueError("Guide or original tree mismatch")
        values = family(d,base,i,genes,tree,pairs,graph,g,order,path)
        if values is not None:
            proposals.append(values)
    new,extra,count,second = resolve(g,d.sp,proposals)
    prev.predecessor.recipe.check(g,new,d.sp,native,extra,extra[:0])
    return new,extra,count,second,len(families)


def predict(root,base,dest):
    _,_,_,_,_,names,sp,_,_ = prior.load(root)
    ids = {v:i for i,v in enumerate(names)}
    d = SimpleNamespace(n=len(names),names=names,ids=ids,sp=sp,out=root/"out",root=root)
    g = prior.projected_groups(root,ids)
    native = prior.native_pairs(d.out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    with np.load(base/"projection.npz") as original:
        if not np.array_equal(original["original"],g) or not np.array_equal(original["native"],native):
            raise ValueError("Changed reference")
    _,_,*hits = prior.trial.load_accuracy_checkpoint(d.out/WORKING/"high_sensitivity_checkpoint")
    new,extra,count,tail,parents = process(d,base,hits,g,native)
    dest.mkdir()
    np.savez_compressed(dest/"projection.npz",original=g,final=new,native=native,external=extra,
                        internal=native[:0],extra=extra,joins=count,lineage=tail)
    return ids,native,g,new,extra,dict(joins=count,added=len(extra),parents=parents,used_a=len(extra),
                                       used_b=0,lineage=len(tail))


def cases(i,jtt):
    if not jtt:
        yield from prev.cases(i)
        return
    for size in controls.design.SEEDS:
        label = f"x{size}p{i}"
        root = REC/f"results/R447-{label}"
        job, = (r for r in rows(HERE/"R447_jobs.tsv") if r["dataset"]==label)
        receipt = source(root,job["sha256"])
        records,stamp = controls.inputs(size,i)
        if receipt["source"]!=stamp or receipt["code"]!=digest(controls.__file__):
            raise ValueError("Unverified JTT inputs")
        for r in records:
            yield r,root,root/"trees"/r["parent"]


def run(dest,i,jtt):
    stamp = lock()
    dest.mkdir()
    attempts,scores,clock = [],[],{}
    for item,folder,base in cases(i,jtt):
        name = item["parent"]
        root = folder/name/"phy"
        control = read(root/"status.json")
        tag = prev.predecessor.previous.audit.tag(item)
        card = dict(**tag,status=control["status"])
        if card["status"]=="complete":
            with timed(clock,name):
                output = predict(root,base,dest/name)
                card.update(output[-1])
                scores.extend(dict(**tag,**r) for r in prev.trial.previous.score(output,item,control))
        elif not jtt:
            raise ValueError("Different exposure set")
        attempts.append(card)
    table(dest/"attempts.tsv",attempts)
    if scores:
        table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(dataset=f"p{i}",clock=clock,job=os.environ["SLURM_JOB_ID"],
         choice=stamp,jtt=jtt,files={str(p.relative_to(dest)):digest(p) for p in dest.rglob("*") if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),sys.argv[3]=="jtt")
