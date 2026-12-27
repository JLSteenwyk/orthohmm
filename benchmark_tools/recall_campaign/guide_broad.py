"""R927. Single-guide exchange on 16 previously seen complete artificial inputs."""
import os
from pathlib import Path
import sys

from Bio import SeqIO
import numpy as np

from common import HERE,REC,WORKING,digest,labels,read,read_groups,task_cpus,timed,write
from exchange_broad import original,scorer,product,decode,extra
from family_exchange import Product
import guide_work as alg
from report import table
from validation_register import records


def lengths(before, n, names, replay):
    raw = read(before/"command.json")["inputs"]
    inventory = {Path(f).name:sha for f,sha in raw.items()}
    if len(inventory)!=n or original.std.inputs(before/"input",inventory)!=replay["input_sha"]:
        raise ValueError("Changed input")
    seq = {}
    for file in sorted(inventory):
        for record in SeqIO.parse(before/"input"/file,"fasta"):
            if record.id in seq or not len(record.seq):
                raise ValueError("Invalid input sequence")
            seq[record.id] = len(record.seq)
    if sorted(seq)!=names:
        raise ValueError("Gene inventory")
    return np.array([seq[k] for k in names])


def guided(before, after, filters):
    a,b = (digest(v/"out"/original.std.TREE) for v in (before,after))
    expected, = records("R793_trees",policy="observed",arm="recovery",**filters)
    donor, = records("R793_trees",policy="no_large",arm="control",**filters)
    if a!=b or a!=expected["guide"] or b!=donor["guide"]:
        raise ValueError("Not one guide")
    return a,int(expected["trees"]),int(donor["trees"])


def cases(i, shared):
    checked = original.branch.checked
    tag = "p"+str(i)
    start, receipt = checked("R704",tag)
    replay, proof = checked("R792",tag)
    regen, source = checked("R751",tag)
    seed = scorer.panel.SEEDS[i]
    if (source["seed"]!=seed or proof["stamp"]!=original.driver.fingerprint()
            or proof["source"]!=digest(start/"verified.json")
            or proof["ref"]!=digest(shared/"verified.json")):
        raise ValueError("Unverified campaign inputs")
    for n in (50,51):
        case = f"dense{n}_{seed}"
        header = dict(seed=seed,taxa=n)
        filters = dict(seed=str(seed),taxa=str(n),mode="phy")
        reference = scorer.reference(regen/"raw",seed,n)
        names = sorted(reference[0])
        ids = {gene:j for j,gene in enumerate(names)}
        sp = np.unique([reference[0][k] for k in names],return_inverse=True)[1].reshape(-1)
        before,after = start/case/"recovery_phy",replay/case/"no_large"/"control_phy"
        stamps = receipt["proofs"][case]["recovery_phy"]
        if (digest(before/"audit.json")!=stamps["audit"] or digest(before/"command.json")!=stamps["command"]
                or digest(before/"out"/original.std.PAIRS)!=read(before/"audit.json")["outputs"][original.std.PAIRS.name]):
            raise ValueError("Unverified anchor")
        ablation, = records("R792_attempts",policy="no_large",arm="control",**filters)
        size = lengths(before,n,names,ablation)
        a,old = product(before/"out",reference,ids,shared/case,"observed",dict(arm="recovery",**filters))
        path = after/"out"/WORKING/original.driver.CANDIDATES
        if digest(path)!=digest(shared/case/"no_large"/WORKING/original.driver.CANDIDATES):
            raise ValueError("Different donor candidates")
        candidates = labels(read_groups(path,ids),len(ids))
        plan = alg.prior(a,candidates,sp)
        work = list(alg.workloads(a,candidates,sp,size,plan))
        guide,total,donors = guided(before,after,filters)
        if work[0]["trees"]!=total or work[1]["trees"]!=donors:
            raise ValueError("Reconciliation census")
        original.std.validate(after/"out",ablation)
        groups,calls,_ = scorer.parser.infer(after/"out",reference[0],"control","phy")
        expected, = records("R793_scores",scope="full",arm="control",policy="no_large",**filters)
        scorer.compare(scorer.statistics(groups,calls,reference),expected)
        native = np.sort(np.fromiter((ids[x]*len(ids)+ids[y] for x,y in calls),dtype=np.int64))
        b = Product(candidates,labels([[ids[x] for x in g] for g in groups],len(ids)),native)
        group,pairs,meta = alg.execute(a,b,sp,plan)
        baseline, = records("R793_scores",scope="full",arm="recovery",policy="observed",**filters)
        output,actual = decode(group,pairs,names)
        result = scorer.statistics(output,actual,reference)
        change = extra(actual,old,reference,baseline,result)
        yield (dict(**header,guide=guide,**meta),dict(**header,**result,**change),
               [dict(**header,**r) for r in work])


def run(name):
    if name.split("-")[1]!="all" or task_cpus()!=1 or digest(HERE/"SINGLE_GUIDE_COST.md")!=alg.LOCK:
        raise ValueError("Execution protocol")
    dest = REC/"results"/name
    dest.mkdir()
    shared,_ = original.branch.checked("R786","all")
    clock,audit,scores,work = {},[],[],[]
    for i in range(8):
        with timed(clock,f"history{i}"):
            for proof,result,profile in cases(i,shared):
                audit.append(proof)
                scores.append(result)
                work.extend(profile)
    if len(audit)!=16 or len(work)!=80:
        raise ValueError("Missing history")
    for label,data in (("audit",audit),("scores",scores),("work",work)):
        table(dest/(label+".tsv"),data)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),routing=digest(alg.__file__),lock=alg.LOCK,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
