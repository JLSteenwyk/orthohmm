"""R477. Exercise complementary fixed-group channels with known controls."""
from types import SimpleNamespace
import os
import sys

import numpy as np
# Load the recall topology helpers before the earlier speed replay.
import contrast_standard as previous
import internal_consensus as model
from common import HERE,REC,WORKING,digest,read,timed,write,task_cpus
from panel import rows
from partial_review import source
from reference import contains
from report import table

trial = previous.trial


def channels(sp,pre,g,native,h,hits,tree,b):
    graph = model.graph
    keys,weights = graph.matrix(sp,pre,g,graph.vacant(sp,native),hits)
    a = keys[:0]
    if np.any((weights>0).all(axis=1)):
        selected,_ = model.assignment.assign(sp,h,dict(keys=keys,weights=weights),{})
        u = selected["keys"]
        tracks = model.traces
        pos,against,_ = tracks.observed(u,sp,tree,h,tracks.tracks(sp,h))[:,0,:].T
        take = ((selected["margin"][:,1]>=.05)&(selected["reciprocal"]>0)&(pos>0)&(against==0)
                 &(g[u//len(g)]==g[u%len(g)]))
        a = u[take]
    paths = model.cc.inputs(g,native,h,sp,tree,"native")["events"]
    return dict(A=a,N=paths["key"][paths["separate"]],B=b)


def rebuild(root,sp,pre,lengths,h):
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    names,tax,*hits = trial.load_accuracy_checkpoint(cp)
    ids = {k:i for i,k in enumerate(names)}
    if len(ids)!=len(sp) or not np.array_equal(sp,tax):
        raise ValueError("Changed control")
    files = sorted(p.name for p in (root/"input").iterdir())
    store = trial.SequenceStore.from_fasta_directory(root/"input",files)
    genes,masks = trial.rec.representatives(pre,sp,lengths)
    more,_ = trial.mt.search(store,ids,sp,genes,masks,"BLOSUM62",1.e-4,task_cpus())
    if any(not np.array_equal(v,w) for v,w in zip(h,trial.rec.evidence.leaders(sp,hits,more))):
        raise ValueError("Different secondary search")
    tree = model.cc.mapping(SimpleNamespace(sp=sp,ids=ids,out=root/"out",root=root))
    return [hits,more],tree


def run_case(stage,folder,row,expected,previews):
    name = f"{row['condition']}_{row['seed']}"
    uid = (stage,row["condition"],int(row["seed"]))
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,folder)
    status = read(folder/name/"phy.json")
    record = dict(stage=stage,condition=row["condition"],seed=row["seed"],status=status["status"])
    if "phy" not in arms:
        if uid in expected or status["status"]=="complete" or not status["reason"]:
            raise ValueError("Wrong failure")
        return record,[]
    phy,can,_,orig = arms["phy"]
    g,_ = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(phy)
    native = np.sort(np.r_[orig,trial.extra_pairs(len(g),phy,g,sp,np.arange(len(g)))])
    baseline = trial.summary(native,truth)
    if tuple(baseline[k] for k in ("tp","fp","fn"))!=expected.pop(uid):
        raise ValueError("R133 mismatch")
    with np.load(previews/(stage+"_"+name+".npz")) as z:
        if any(not np.array_equal(z[k],v) for k,v in (("native",native),("sp",sp),("groups",g))):
            raise ValueError("R449 control changed")
        b = z["extra"]
    hits,tree = rebuild(folder/name/"phy",sp,pre,lengths,h)
    options = channels(sp,pre,g,native,h,hits,tree,b)
    output = []
    for label,add in model.choices(sp,h,tree,native,options):
        x,y = np.divmod(add,len(g))
        if ((sp[x]==sp[y]).any() or (g[x]!=g[y]).any() or contains(native,add).any() or
            np.any(np.diff(add)<=0)):
            raise ValueError("Malformed addition")
        final = trial.summary(np.sort(np.r_[native,add]),truth)
        change = {"d_"+k:v-baseline[k] for k,v in final.items()}
        if change["d_tp"]+change["d_fp"]!=len(add) or change["d_tp"]!=int(contains(truth,add).sum()):
            raise ValueError("Unverified intervention")
        output.append(dict(**record,experiment=label,additions=len(add),**final,**change))
    return record,output


def run(dest):
    model.graph.validate()
    dest.mkdir()
    job, = rows(HERE/"R449_jobs.tsv")
    path = REC/"results/R449-standard"
    prev = source(path,job["sha256"])
    if prev["code"]!=digest(previous.__file__) or prev["lock"]!=previous.proposal.lock():
        raise ValueError("Stale internal channel")
    expected = previous.expected_cases()
    attempts,result,clock = [],[],{}
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("New data")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            item,cases = run_case(stage,folder,row,expected,path)
            attempts.append(item)
            result.extend(cases)
    if expected or len(attempts)!=105 or len(result)!=98*29:
        raise ValueError("Incomplete panel")
    table(dest/"attempts.tsv",attempts)
    table(dest/"cases.tsv",result)
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),model=digest(model.__file__),prior=job["sha256"],
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
