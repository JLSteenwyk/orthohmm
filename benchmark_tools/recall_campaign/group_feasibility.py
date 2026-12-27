"""R874. Feasibility witnesses using labels. Never emit assignments or evaluate a predictor."""
from collections import Counter, defaultdict
from itertools import combinations
import os
import shutil
import sys

from common import HERE, REC, digest, frozen, task_cpus, write
import direct_qfo as d
from group_constraints import connected, cases
from group_witnesses import roots_by_gene
from raw_score import Study, prediction, summary, sufficient
from raw_sources import roots
from report import table
from standalone_check import stamp
from validation_register import records


def joined(table,a,b):
    return table.get(a,a)==table.get(b,b)


def members(mapping):
    bins = defaultdict(list)
    for gene,name in mapping.items():
        bins[name].append(gene)
    return bins


def eligible(panel,groups):
    tagged = {}
    for v in panel.labels:
        if v in groups:
            tagged[v] = groups[v]
    pairs = (p for part in members(tagged).values() for p in combinations(sorted(part),2))
    return set(d.eligible_errors(pairs,panel.labels,panel.sp))


def ledger(panel):
    yes,no = Counter(),Counter()
    for endpoint,unit,n,t,f in cases(panel):
        yes.update(t)
        if endpoint!="VGNC":
            no.update(f)
    group = connected(yes)
    no.update(eligible(panel,group))
    errors = Counter({p:m for p,m in no.items() if joined(group,*p)})
    return group,yes,errors


def assignment(policy,whole,truth,wrong,keep):
    if policy not in ("all","clean","four") or not keep<=truth.keys():
        raise ValueError("Unplanned rule")
    good,bad = Counter(),Counter()
    for (x,y),n in truth.items():
        good[whole[x]] += n
    for (x,y),n in wrong.items():
        bad[whole[x]] += n
    take = {g for g in good if policy=="all" or not bad[g] or policy=="four" and good[g]>=4*bad[g]}
    edges = {edge for edge in truth if whole[edge[0]] in take or edge in keep}
    groups = connected(edges)
    if (any(not joined(groups,*p) for p in keep) or
            any(whole[k]!=whole[v] for k,v in groups.items()) or
            any(whole[x] in take and not joined(groups,x,y) for x,y in truth)):
        raise ValueError("Inconsistent component inclusion")
    independent = roots_by_gene(edges)
    # Minimum gene ID canonicalizes each independent connected component.
    representatives = {label:min(part) for label,part in members(independent).items()}
    if {k:representatives[label] for k,label in independent.items()}!=groups:
        raise ValueError("Independent grouping differs")
    return groups,len(take)


def score(panel,groups):
    def called(a,b):
        return panel.sp[a]!=panel.sp[b] and joined(groups,a,b)
    tp = sum(called(*p) for p in panel.vg)
    counters = {"VGNC":[(tp,len(eligible(panel,groups)),len(panel.vg)-tp,1.)]}
    for end,units in panel.sets.items():
        counters[end] = d.tree_counts(units,called)
    return counters


def recovery(panel):
    source, = records("R222_ledger",dataset="qfo",mode="seq")
    tag = source["experiment"]+"-qfo-seq"
    where = REC/"confirmation"/tag
    file,parser,pin = prediction("qfo","OrthoHMM2-Seq","recovery",where/"out")
    if digest(where/"verified.json")!=source["execution"] or digest(file)!=pin or parser!="named":
        raise ValueError("Different recovery seed")
    groups = {}
    for block in d.group_inventory(d.read_groups(file,parser),panel.owners,complete=True):
        genes = {panel.genes[k] for k in block}
        if len(genes)>1:
            groups.update(dict.fromkeys(genes,min(genes)))
    original = score(panel,groups)
    for end,counts in original.items():
        prior, = records("R827_scores",endpoint=end,configuration="OrthoHMM2-Seq",arm="recovery")
        if prior["counts_sha"]!=sufficient(counts):
            raise ValueError("Recovery count check")
    return groups,original


def witnesses(data):
    panel = data.qfo
    whole,truth,wrong = ledger(panel)
    source,control = recovery(panel)
    protected = {p for p in truth if joined(source,*p)}
    size = len(panel.sp)
    scope = dict(proteins=size,cross_labels=sum(truth.values()),unique_cross_positive=len(truth),
                 repeated=sum(n>1 for n in truth.values()),opposed=len(truth.keys() & wrong.keys()),
                 joint_forced=sum(wrong.values()),unique_forced=len(wrong),
                 true_retained_min=len(protected),components=len(set(whole.values())))
    units,arms,profiles = [],[],[]
    for policy in ("all","clean","four"):
        for keep in (False,True):
            groups,n = assignment(policy,whole,truth,wrong,protected if keep else set())
            called = {p for p in truth if joined(groups,*p)}
            missed = len(protected-called)
            if missed and keep:
                raise ValueError("Forced positive lost")
            seen = score(panel,groups)
            pairs = sum(n for p,n in truth.items() if p in called)
            forced = sum(n for p,n in wrong.items() if joined(groups,*p))
            meta = dict(rule=policy,protect=int(keep))
            if pairs!=sum(r[0] for c in seen.values() for r in c) or forced!=sum(r[1] for c in seen.values() for r in c):
                raise ValueError("Disjoint counts do not reconcile")
            bins = members(groups)
            if len(groups)>size or any(len(v)<2 for v in bins.values()):
                raise ValueError("Wrong coverage")
            # The remaining genes are separate singletons, including all unlabelled genes.
            arms.append(dict(**meta,kept_components=n,groups=len(bins)+size-len(groups),
                  singletons=size-len(groups),positives=pairs,negatives=forced,
                  prior_positive_not_called=missed,assignment=stamp(sorted(groups.items()))))
            for end,counts in seen.items():
                stats = summary(end,counts)
                profiles.append(dict(**meta,endpoint=end,**stats,count_digest=sufficient(counts)))
                names = sorted(panel.sets[end]) if end in d.ENDS else ["VGNC"]
                for name,row,prior in zip(names,counts,control[end],strict=True):
                    if (keep and row[0]<prior[0] or keep and policy=="clean" and row[1]>prior[1] or
                            not keep and policy=="clean" and row[1]):
                        raise ValueError("Impossible preserved decision")
                    units.append(dict(**meta,endpoint=end,unit=name,tp=row[0],fp=row[1],fn=row[2]))
    if arms[0]["assignment"]!=arms[1]["assignment"] or arms[0]["negatives"]!=scope["joint_forced"]:
        raise ValueError("Full protection changed group assignment")
    return dict(scope=[scope],units=units,profiles=profiles,arms=arms)


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    dest = REC/"results"/label
    dest.mkdir()
    data = Study("qfo",frozen("qfo","seq")/"input",roots()["qfo"])
    for name,rows in witnesses(data).items():
        table(dest/(name+".tsv"),rows)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          inputs=data.input_sha,reference=stamp(data.manifest),protocol=digest(HERE/"GROUP_FEASIBILITY.md"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
