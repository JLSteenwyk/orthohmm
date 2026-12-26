"""R434. Reconstruct R433 on exposed WAG histories, only inferred candidate groups."""
import os
import sys
from types import SimpleNamespace

import numpy as np

import event_rate_transfer as previous
import disjoint_events as recipe
import screen_risk as search
from common import HERE,REC,PHY,WORKING,digest,labels,read,task_cpus,timed,write
from panel import rows
from partial_review import source
from quartets import alignment_scores,chars,quartet
from reference import contains
from report import table
from retained_resolution import project
from screen_events import confirm
from screen_graft import mapping

trial = previous.trial
old = previous.old
prior = trial.prior


def lock():
    recipe.event.validate()
    chosen, = rows(HERE/"R433_screen.tsv")
    if chosen["advance"]!="True" or chosen["experiment"]!="AB":
        raise ValueError("No fixed proposal")
    jobs = list(rows(HERE/"R433_jobs.tsv"))
    if sorted(r["dataset"] for r in jobs)!=["ob","qfo","three"]:
        raise ValueError("Missing primary test")
    for r in jobs:
        data = source(REC/f"results/R433-{r['dataset']}",r["sha256"])
        if (data["code"]!=digest(recipe.__file__) or data["origin"]!=digest(recipe.event.__file__)
                or (tuple(data["A"]),tuple(data["B"]))!=(recipe.A,recipe.B)):
            raise ValueError("Method changed")
    return dict(source=digest(__file__),model=digest(recipe.__file__),solver=digest(old.solve.__file__),
                rates=digest(previous.__file__),input=digest(HERE/"R433_jobs.tsv"))


def independent_leaders(d,files,seqs,hits,scope):
    (scope/"out"/WORKING).mkdir(parents=True)
    (scope/"metrics.json").symlink_to(d.root/"metrics.json")
    (scope/"out"/WORKING/"orthohmm_edges.txt").symlink_to(d.out/WORKING/"orthohmm_edges.txt")
    _,seq = prior.primary(scope,d.names,d.sp,hits)
    store = search.SequenceStore.from_fasta_directory(d.root/"input",files)
    lengths = np.array([len(seqs[x]) for x in d.names],np.int32)
    genes,masks = search.rec.representatives(seq,d.sp,lengths)
    extra,count = search.mt.search(store,d.ids,d.sp,genes,masks,"BLOSUM62",1e-4,task_cpus())
    stats = read(d.root/"metrics.json")["counts"]
    if (len(genes)!=stats["recovery_representatives"] or count!=stats["recovery_candidates"]
            or len(extra[0])!=stats["recovery_significant_hits"]):
        raise ValueError("Changed nominee search")
    return search.rec.evidence.leaders(d.sp,hits,extra)


def paths(d,lca):
    path = previous.protocol.model.model.distances(d,lca)
    depth = [0]*len(lca)
    for v,kids in reversed(old.model.postorder(lca,len(path))):
        for c in kids:
            depth[c] = depth[v]+1
    return path,depth


def bridges(d,base,hits,g,native,lca,path,depth):
    records = previous.roster(base)
    if not records:
        return g,native[:0],0,0
    with np.load(base/"calls.npz") as bundle:
        z = dict(bundle)
    graph = old.model.prior.extract(d,z["family"],z["pairs"],hits)
    if not np.array_equal(graph["lca"],lca):
        raise ValueError("Guide mismatch")
    pieces = [previous.from_tree(d,base,z,genes,i,lca,depth,path) for i,genes in enumerate(records)]
    kept = [v for v in pieces if v is not None]
    if not kept:
        return g,native[:0],0,len(records)
    evidence = previous.protocol.model.assemble(kept)
    evidence["rbh"] = contains(graph["rbh"],evidence["keys"])
    evidence["direct"] = contains(graph["keys"],evidence["keys"])
    return (*recipe.isolated(g,d.sp,native,evidence),len(records))


def retained(d,groups,species,leaders,g,native,lca,depth):
    base = d.out/PHY
    sha = digest(base/"species_tree.rooted.nwk")
    # Recovery never splits an original source. Intersect with the
    # candidate partition to prevent any rescue between root lineages.
    can = labels(groups,d.n)
    root = g.astype(np.int64)*d.n+can
    expected = native[root[native//d.n]==root[native%d.n]]
    result = []
    total,proposed = 0,0
    for i,part in enumerate(groups):
        ids = {d.names[k]:k for k in part}
        if len(set(species[k] for k in ids))==len(part):
            continue
        genes = np.sort(np.array(part,np.int64))
        tree,check = old.parse(base,i,ids)
        if check["species_tree_sha256"]!=sha:
            raise ValueError("Guide changed")
        def resolve(cut,weight):
            pieces,_ = old.solve.reconcile(tree,ids,d.sp,lca,depth,cut,weight)
            return project(*old.flatten(pieces,genes,d.n),root)
        ctrl,_ = resolve(0,1)
        if not contains(expected,ctrl).all():
            raise ValueError("Original native mismatch")
        total += len(ctrl)
        eligible = []
        for weight in (1,2):
            keys,bits = resolve(.7,weight)
            eligible.append(keys[(bits==7)&~contains(native,keys)])
        retain = np.intersect1d(*eligible,assume_unique=True)
        if not len(retain):
            continue
        proposed += len(retain)
        aligned = chars(base,f"Family{i:07d}.faa",genes,d.names)
        x,y = np.divmod(retain,d.n)
        v = quartet(alignment_scores(aligned),d.sp[genes],np.searchsorted(genes,x),np.searchsorted(genes,y))
        _,other = confirm(retain,d.sp,leaders)
        result.append(retain[recipe.align_gate(v,other)])
    active = np.zeros(len(groups),bool)
    for i,part in enumerate(groups):
        active[i] = len(set(species[d.names[k]] for k in part))!=len(part)
    if total!=int(active[can[expected//d.n]].sum()):
        raise ValueError("Original coverage mismatch")
    return np.sort(np.concatenate(result+[native[:0]])),int(active.sum()),total,proposed


def predict(root,base,folder):
    files,seqs,species,_,_,names,sp,groups,_ = prior.load(root)
    n = len(names)
    ids = {x:i for i,x in enumerate(names)}
    d = SimpleNamespace(n=n,root=root,out=root/"out",ids=ids,names=names,sp=sp)
    g = prior.projected_groups(root,ids)
    native = prior.native_pairs(d.out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    with np.load(base/"projection.npz") as z:
        if not np.array_equal(g,z["original"]) or not np.array_equal(native,z["native"]):
            raise ValueError("Different original predictions")
    _,_,*hits = prior.trial.load_accuracy_checkpoint(d.out/WORKING/"high_sensitivity_checkpoint")
    lca = mapping(d)
    path,depth = paths(d,lca)
    new,a,njoin,parents = bridges(d,base,hits,g,native,lca,path,depth)
    leaders = independent_leaders(d,files,seqs,hits,folder)
    b,trees,total,proposed = retained(d,groups,species,leaders,g,native,lca,depth)
    extra = recipe.check(g,new,sp,native,a,b)
    np.savez_compressed(folder/"projection.npz",original=g,final=new,native=native,extra=extra,joins=njoin,
                         external=a,internal=b)
    meta = dict(joins=njoin,added=len(extra),parents=parents,retained=trees,control=total,
                strict=proposed,used_a=len(a),used_b=len(b))
    return ids,native,g,new,extra,meta


def run(dest,i):
    stamp = lock()
    dest.mkdir()
    scope = f"p{i}"
    base = REC/f"results/R410-{scope}"
    prior_job, = (r for r in rows(HERE/"R410_jobs.tsv") if r["dataset"]==scope)
    previous_run = source(base,prior_job["sha256"])
    attempts,scores,clock = [],[],{}
    for size in previous.audit.panel.SEEDS:
        items,folder,sha = trial.inputs(size,i)
        if previous_run["controls"][str(size)]!=sha:
            raise ValueError("Control mismatch")
        for record in items:
            name = record["parent"]
            path = folder/name/"phy"
            control = read(path/"status.json")
            if control["status"]!="complete":
                raise ValueError("Changed R371 completion")
            with timed(clock,name):
                output = predict(path,base/name,dest/name)
                attrs = previous.audit.tag(record)
                attempts.append(dict(**attrs,status="complete",**output[-1]))
                scores.extend(dict(**attrs,**row) for row in trial.previous.score(output,record,control))
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(dataset=scope,clock=clock,job=os.environ["SLURM_JOB_ID"],
          lock=stamp,receipt=prior_job["sha256"],files={str(p.relative_to(dest)):digest(p)
            for p in dest.rglob("*") if p.is_file() and not p.is_symlink()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
