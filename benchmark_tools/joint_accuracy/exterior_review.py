"""J057. Quantify the exterior-taxon intervention and the cost of omitting it."""
import numpy as np

from common import task_cpus, timed
from joint_evidence import base, code, finish, sources
from joint_scores import tab
from report import table
import exterior_project as study
from exterior_project import MODE, ex, rule
import scope_experiment as review
from scope_experiment import reg


def paths(root):
    return [*study.paths(root),root/"J056"]


def driver():
    return {**study.driver(), **review.driver(), **code(__file__)}


def choose(spec,add,drop,join,split,observed,outside):
    """Independent scalar version, using the two scores for every changed link."""
    if join:
        return not spec["guard"] or all(min(x)>.05 for x in add)
    if not add:
        if not (split and observed and (spec["ablate"] or not outside)):
            return False
        cut = spec["cut"]
        if cut is None:
            return True
        return all(max(x)<=cut if cut==.5 else max(x)<cut for x in drop)
    if not drop and spec["residual"]=="mixed":
        return False
    if drop and spec["residual"]=="union":
        return (all(min(x)>.05 and max(x)>=.5 for x in add)
                and all(max(x)<.95 and min(x)<=.5 for x in drop))
    return all(min(x)>=.5 for x in add) and all(max(x)<=.5 for x in drop)


def background(d,block,group):
    m = block.members
    old = d.group[m]
    score = d.z[block.index,rule.evidence.dense.FIELDS[d.mode].index("filled_background")]
    for parent in np.unique(old):
        if len(set(group[m[old==parent]]))<2:
            continue
        mask = (old[block.x]==parent)&(old[block.y]==parent)
        if (score[mask]<0).any():
            return False
    return True


def independent(d,blocks,ev,group,events,a,b,retained,f,meta,books,accepted):
    with np.load(ex.filename(base()/"J051-seq",d.key,d.view),allow_pickle=False) as prev:
        if not np.array_equal(prev["blocks"],ev.blocks):
            raise ValueError("Different proposals")
        levels = prev["levels"]
    info = f["predicates"]
    ops = np.zeros((len(ev.blocks),3),bool)
    for i,j in enumerate(ev.blocks):
        block = blocks[j]
        join,split = bool(levels[i,0]>=2), bool(levels[i,1])
        idx = block.index
        def pairs(mask):
            positions = idx[mask]
            return list(zip(a[positions],b[positions]))
        add = pairs(~d.called[idx] & (events[idx]>=0))
        drop = pairs(d.called[idx] & (events[idx]<0))
        if not (add or drop) or (join and drop) or (split and add):
            raise ValueError("Inconsistent movements")
        observed = outside = False
        if split:
            case = books["signals"].pop((d.key,d.view,str(j)))
            observed = background(d,block,group)
            outside = int(case["outside"])>0
        if not np.array_equal(info[i,:4],(join,split,observed,outside)) or info[i,rule.AGREE]!=retained[i]:
            raise ValueError("Different split evidence")
        ops[i] = join,split,bool(add and drop)
        for number,spec in enumerate(meta["rules"].values()):
            if choose(spec,add,drop,join,split,observed,outside)!=accepted[number,i]:
                raise ValueError("Independent decision disagrees")
    output = {}
    lookup = dict(zip(meta["rules"],accepted))
    for name,mask in lookup.items():
        if name in rule.policies():
            relaxed = lookup["ignore_"+name]
            if np.any(mask & ~relaxed) or not np.array_equal(relaxed & info[:,rule.OUTSIDE],relaxed & ~mask):
                raise ValueError("Unpaired removal of veto")
        output[name] = dict(zip(("joins","splits","mixed"),ops[mask].sum(0).tolist()))
    return output


def rank(spec,scores,contrast):
    reasons,pr,effects = [],[],[]
    if spec["ablate"]:
        reasons.append("diagnostic")
    for panel in ("D","U"):
        main,intervals = scores[panel]
        changes = contrast[panel][0]
        pr.extend([main["d_precision"],main["d_recall"]])
        effects.append(changes["d_f1"])
        if not main["eligible"]:
            reasons.append(panel+":"+main["exclusions"])
        if min(intervals["d_precision"],intervals["d_recall"])<0:
            reasons.append(panel+":interval")
        for k in ("d_precision","d_recall","d_f1"):
            if changes[k]<=0:
                reasons.append(panel+":vs_J047_"+k)
        if changes["d_f1"]<.002 and changes["error_reduction"]<.05:
            reasons.append(panel+":vs_J047_effect")
        if min(changes["d_gene_p"],changes["d_gene_r"])<-.002:
            reasons.append(panel+":gene")
    return dict(mode=MODE,policy=spec["policy"],min_pr=min(pr),min_f1=min(effects),
                eligible=not reasons,exclusions=";".join(reasons) or "none")


def run():
    if task_cpus()!=1:
        raise ValueError("One CPU for Seq readback")
    root = base()
    initial,src = driver(),sources(paths(root))
    dest = root/"J057-seq"
    dest.mkdir()
    clock = {}
    with timed(clock,"setup"):
        folder = study.verify_decisions(root)
        meta = study.settings(root)
        books = review.records(root,folder,MODE,meta)
        books["signals"] = reg.unique(tab(root/"J055-seq/features.tsv"),("key","view","block"))
    direct,contrast = review.assess(root,dest,folder,MODE,meta,books,independent,clock)
    scores = [rank(plan,direct[k],contrast[k]) for k,plan in meta["rules"].items()]
    eligible = [(-r["min_f1"],-r["min_pr"],r["policy"]) for r in scores if r["eligible"]]
    choice = meta["rules"][min(eligible)[2]] if eligible else None
    table(dest/"ranking.tsv",scores)
    if src!=sources(paths(root)) or initial!=driver():
        raise ValueError("Source drift")
    finish(dest,clock,src,initial,chosen=choice,settings=meta)


if __name__=="__main__":
    run()
