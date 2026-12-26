"""R199. YGOB transfer of one locked sequence proposal, without selection on these results."""
from collections import defaultdict
import os
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden

from common import ARCHIVE, HERE, REC, WORKING, digest, equivalent, frozen, read, task_cpus, timed, write
from family_space import compact, admissible
from fresh_verify import inputs, projected_groups
from report import table
from scope import composition
from spaced_challenge import CHOICE, recover_primary, model, sim, validate
import ygob_confirmation as yc


def predictions(root,dest,clock):
    with timed(clock,"replay"):
        receipt=inputs(root)
        if receipt["dataset"]!="ygob" or receipt["mode"]!="seq":
            raise ValueError("Wrong trial")
        work=root/"out"/WORKING
        names,sp,*hits=sim.trial.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
        ids={g:i for i,g in enumerate(names)}
        sp=np.asarray(sp,np.int32)
        store=sim.trial.SequenceStore.from_fasta_directory(root/"input",sorted(p.name for p in (root/"input").iterdir()))
        lengths=np.empty(len(ids),np.int32)
        for _,gene,length in store.get_gene_lengths():
            lengths[ids[gene]]=length
        # Link only immutable inputs; replay the graph in its own new folder.
        (dest/"out"/WORKING).mkdir(parents=True)
        (dest/"metrics.json").symlink_to(root/"metrics.json")
        (dest/"out"/WORKING/"orthohmm_edges.txt").symlink_to(work/"orthohmm_edges.txt")
        raw,seq=recover_primary(dest,names,sp,hits)
        prior=projected_groups(frozen("ygob","seq"),ids)
        if not equivalent(seq,prior):
            raise ValueError("Control sequence partition")
        original=projected_groups(root,ids)
    with timed(clock,"search"):
        hit,evidence=sim.inputs(root,seq,sp,lengths)
    with timed(clock,"control"):
        h=sim.trial.rec.evidence.leaders(sp,*evidence)
        plan=sim.trial.rec.RecoveryPlan.prepare(sp,raw,seq,lengths,h,phylogenetic=False)
        combined,_=plan.recover(seq)
        g=compact(sim.trial.cores.separate_cores(combined,sp,h))
        if not equivalent(g,original):
            raise ValueError("R138 wrong partition")
    with timed(clock,"projection"):
        sizes,_,_,masks=composition(g,sp)
        f=model.features(sp,g,admissible(g,raw,seq,seq),masks,sizes,lengths,hit,evidence)
        (take,dual),=((use,v) for label,use,v in model.policies(f) if label==CHOICE)
        new,_,count,joins=model.assemble(f,take,dual,g,sizes,masks)
        np.savez(dest/"projection.npz",pre=raw,primary=seq,groups=g,proposed=new)
        calls=defaultdict(list)
        for i,label in enumerate(new):
            calls[str(int(label))].append(names[i])
    return dict(calls),dict(joins=joins,extra_cross_pairs=count,novel_hits=len(hit["x"]))


def run(dest):
    validate()
    root=REC/"confirmation/R141-ygob-seq"
    dest.mkdir()
    clock={}
    calls,stats=predictions(root,dest,clock)
    with timed(clock,"reference"):
        _,_,_,_,pillars,universe=yc.ygob.preflight(ARCHIVE)
        original=yc.groups(root,"seq")
        src=REC/"results/R158-ygob"
        scorefile=src/"seq_pillars.json"
        if digest(scorefile)!=read(src/"verified.json")["files"][scorefile.name]:
            raise ValueError("Prior results changed")
        scores=read(scorefile)
        if yc.score_groups(original,pillars,universe)!=scores["recovery"]:
            raise ValueError("Pillar control")
        challenger=yc.score_groups(calls,pillars,universe)
        if yc.ygob.assess(calls,pillars,universe)!={k:v for k,v in challenger.items() if k!="records"}:
            raise ValueError("Changed score")
        scores[CHOICE]=challenger
        known=set(yc.membership(pillars))
        truth=yc.projected(pillars,universe)
        before=yc.projected(original,known)
        after=yc.projected(calls,known)
        changes=yc.change(truth,before,after)
        if changes["lost_tp"] or changes["removed_fp"]:
            raise ValueError("Not additive on YGOB")
        assignments=yc.membership(calls)
        roots=yc.membership(pillars)
        stats.update(groups=len(calls),singletons=sum(len(v)==1 for v in calls.values()),
              exact=challenger["exact_reference_groups"],
              fragmented=sum(len({assignments[g] for g in p})>1 for p in pillars.values()),
              merged=sum(len({roots[g] for g in part if g in roots})>1 for part in calls.values()))
        table(dest/"scores.tsv",[dict(experiment=CHOICE,**challenger["metrics"],**challenger["counts"],
                                        **stats,**changes)])
    with timed(clock,"bootstrap"):
        bootstrap=yc.paired_bootstrap(scores,baseline="recovery",replicates=20000,seed=61125)
        rows=[]
        for metric,r in bootstrap["comparisons"][CHOICE].items():
            a,b=scores["recovery"]["metrics"][metric],challenger["metrics"][metric]
            if abs(b-a-r["difference_percentage_points"]/100)>1e-14:
                raise ValueError("Bootstrap point estimate")
            lo,hi=r["paired_95_percent_ci"]
            rows.append(dict(experiment=CHOICE,metric=metric,control=a,candidate=b,delta=b-a,
                             low=lo/100,high=hi/100,point_gate=b>=a if metric=="precision" else b>a))
        table(dest/"contrast.tsv",rows)
        write(dest/"bootstrap.json",bootstrap)
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],clock=clock,cpus=task_cpus(),
        script=digest(__file__),replay=digest(HERE/"spaced_challenge.py"),application=digest(root/"verified.json"),
        files={p.name:digest(p) for p in dest.iterdir() if p.is_file() and not p.is_symlink()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
