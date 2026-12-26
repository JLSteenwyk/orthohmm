"""R366. Reproduce the sole R351 admission using only native predictions and labels."""
import os
import shutil
import sys
from types import SimpleNamespace

import numpy as np
import context_policy as study
import rival_stress as prior
from combined_review import partition,groups_to_pairs,counts
from common import HERE,REC,ARCHIVE,PHY,WORKING,digest,labels,read,task_cpus,timed,write
from marker_reach import cases
from panel import rows
from partial_review import source
from reference import contains
from report import table
from screen_combine import cache
from stress_cli import validate

RULE = "loose:recruit:all"
tree = study.parent.tree
original = tree.original


def lock():
    validate()
    selected, = (r for r in rows(HERE/"R351_screen.tsv") if r["advance"]=="True")
    if selected["experiment"]!=RULE:
        raise ValueError("Wrong rule")
    check = [source(REC/f"results/R351-{key}") for key in ("ob","three","qfo")]
    if any(x["driver"]!=digest(study.__file__) for x in check):
        raise ValueError("Different method")
    return dict(replay=digest(__file__),choice=RULE,algorithm=digest(study.__file__),
                context=digest(tree.__file__),trees=digest(original.__file__))


def infer(g,native,can,full):
    n = len(g)
    family = full["family"]
    keys = full["pairs"]
    a,b = np.divmod(native,n)
    tested = (family[a]==family[b])&(family[a]>=0)
    absent = native[tested&~contains(keys,native)]
    opposed = np.zeros(n,bool)
    opposed[absent//n] = opposed[absent%n] = True
    isolated = np.bincount(can)[can]==1
    x,y = np.divmod(keys,n)
    take = (isolated[x]^isolated[y])&~(opposed[x]|opposed[y])&(g[x]!=g[y])
    take &= (full["roots"][x]==full["roots"][y])&~contains(native,keys)
    extra = keys[take]
    new,keep,count = study.merge(g,extra,cap=tree.LIMIT)
    extra = extra[keep]
    if np.any(new[extra//n]!=new[extra%n]) or np.any(np.diff(extra)<=0):
        raise ValueError("Inconsistent placements")
    return new,extra,count


def real(name,dest):
    d = tree.inputs(name)
    full,_,_ = study.parent.current(d)
    z = cache(d,"R351","channels")
    original_ = cache(d,"R135","phy")
    g,native = original_["groups"],original_["keys"]
    new,extra,count = infer(g,native,d.can,full)
    mask, = (take for tag,take in study.policies(z) if tag==RULE)
    expected,keep,j = study.merge(g,z["keys"][mask],cap=tree.LIMIT)
    if (j!=count or not np.array_equal(new,expected) or not np.array_equal(z["keys"][mask][keep],extra)):
        raise ValueError("Not the same decision")
    np.savez_compressed(dest/"projections.npz",groups=new,extra=extra)
    return dict(joins=count,native=len(native),additions=len(extra))


def inputs():
    for stage,case,_,path in cases():
        if stage not in ("dev","validation"):
            yield stage,case,path
    for size in (32,64):
        for r in rows(HERE/"R291b_attempts.tsv"):
            if int(r["taxa"])==size:
                label = r["case"]
                folder, = (REC/"results").glob(f"R291-x{size}p?/strict/{label}")
                yield f"marker{size}",label,folder
    for r in rows(HERE/"R355_attempts.tsv"):
        stage = r["stage"]
        label = f"{r['condition']}_{r['seed']}"
        folder, = (REC/"results").glob(f"R354-n{stage[5:]}p?/{label}")
        yield stage,label,folder


def project(root,dest):
    files,seqs,sp_names,_,_,names,sp,groups,_ = prior.load(root)
    n = len(names)
    ids = {x:i for i,x in enumerate(names)}
    out = root/"out"
    work = out/WORKING
    g = prior.projected_groups(root,ids)
    native = prior.native_pairs(out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    can = labels(groups,n)
    _,_,*hits = prior.trial.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
    (dest/"out"/WORKING).mkdir(parents=True)
    (dest/"metrics.json").symlink_to(root/"metrics.json")
    (dest/"out"/WORKING/"orthohmm_edges.txt").symlink_to(work/"orthohmm_edges.txt")
    pre,_ = prior.primary(dest,names,sp,hits)
    records,notes = tree.select(pre,can,sp)
    meta = dict(proteins=n,parents=len(records),candidates=sum(len(p) for p in records),
                too_large=sum(x["disposition"]=="over_limit" for x in notes))
    if not records:
        return ids,native,g,g,native[:0],dict(**meta,joins=0)
    tree_ = original.parse_species_tree(out/PHY/"species_tree.rooted.nwk",files)
    bind = read(REC/"results/R349-qfo/verified.json")
    aligner = str(ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa")
    builder = shutil.which("FastTree")
    if digest(aligner)!=bind["aligner_sha"] or digest(builder)!=bind["builder_sha"]:
        raise ValueError("Wrong aligner or tree builder")
    cfg = original.PhylogenyConfig(mode="reconcile",species_tree=str(tree_.path),aligner=aligner,
          tree_builder=builder,root_duplication_rule="species_overlap",pair_orthology_rule="positive_paralogy")
    d = SimpleNamespace(n=n,ids=ids,names=names)
    stats = original.job(cfg,"R351",dest,tree_,sp_names,d,seqs,records,task_cpus())
    if stats["n_cached"] or stats["n_families"]!=len(records):
        raise ValueError("Cached or incomplete")
    with np.load(dest/"calls.npz") as z:
        new,extra,count = infer(g,native,can,dict(z))
    if np.any(sp[extra//n]==sp[extra%n]):
        raise ValueError("Inconsistent species")
    np.savez_compressed(dest/"projection.npz",original=g,final=new,native=native,extra=extra)
    return ids,native,g,new,extra,dict(**meta,joins=count)


def score(output,record,control):
    ids,native,g,new,extra,meta = output
    truth = read(record["truth"])
    if digest(record["truth"])!=record["truth_sha256"]:
        raise ValueError("Changed truth")
    target = {tuple(sorted((ids[a],ids[b]))) for a,b in truth["ortholog_pairs"]}
    ancestry = groups_to_pairs([[ids[x] for x in p] for p in truth["families"].values()])
    n = len(g)
    before = set(zip(*np.divmod(native,n)))
    added = set(zip(*np.divmod(extra,n)))
    if added&before or len(added)!=len(extra):
        raise ValueError("Inconsistent new pairs")
    for endpoint,a,b,t in (("native",before,before|added,target),
                            ("ancestral",partition(g),partition(new),ancestry)):
        prior_ = counts(a,t)
        after = counts(b,t)
        if (not a<=b or endpoint=="native" and any(abs(float(control[k])-v)>1e-14 for k,v in prior_.items())):
            raise ValueError("Incorrect baseline")
        yield dict(endpoint=endpoint,**meta,**after,**{"d_"+k:v-prior_[k] for k,v in after.items()})


def exercise(dest,clock):
    manifest = {}
    attempts,scores = [],[]
    for stage,key,root in inputs():
        if stage not in manifest:
            manifest[stage] = {item["parent"]:item for item in
                      read(REC/f"simulation/{stage}/verified.json")["datasets"]}
        record = manifest[stage].pop(key)
        ctl = read(root/"status.json")
        task = dict(stage=stage,condition=record["condition"],seed=record["seed"])
        attempts.append(dict(**task,status=ctl["status"],source=digest(root/"status.json")))
        if ctl["status"]!="complete":
            continue
        with timed(clock,key):
            projection = project(root,dest/key)
            scores.extend(dict(**task,**row) for row in score(projection,record,ctl))
    if len(attempts)!=140 or len(scores)!=130 or any(manifest.values()):
        raise ValueError("Wrong transfer cohort")
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",scores)


def run(name,dest):
    binding = lock()
    dest.mkdir()
    clock = {}
    if name=="exposed":
        exercise(dest,clock)
    else:
        with timed(clock,"compare"):
            table(dest/"identity.tsv",[real(name,dest)])
    if binding!=lock():
        raise ValueError("Policy changed")
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          lock=binding,files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
