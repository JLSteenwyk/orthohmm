"""R1039. Pair assignments by anchor before anonymizing for the unit comparison."""
from collections import Counter
import os
from pathlib import Path
import re
import shutil
import sys

from common import HERE, REC, digest, frozen, task_cpus, timed, write
import direct_groups as groups
import journal_groups
import raw_rerun
import raw_score
import raw_sources
from report import table
from validation_register import records


def anchors(partition,refs,cells):
    catalogue = {g:i for i,(genes,mask) in enumerate(refs,1) for g in genes}
    if len(catalogue)!=sum(len(x) for x,y in refs):
        raise ValueError("Conflicting references")
    seen = {}
    observed = []
    fields = ("unit","group","n","hit","size","masked","extra")
    for j,group in enumerate(partition,1):
        labelled = catalogue.keys() & group
        for i in sorted({catalogue[g] for g in labelled}):
            genes,mask = refs[i-1]
            hits = genes & group
            a,s,b = len(hits),len(group),len(group-mask)
            if b<a or genes & mask:
                raise ValueError("Conflicting mask")
            observed.append((i,j,len(genes),a,s,s-b,0))
            for gene in hits:
                if gene in seen:
                    raise ValueError("Duplicate anchor")
                seen[gene] = (a,b-a,s)
    if seen.keys()!=catalogue.keys():
        raise ValueError("Missing anchor")
    if observed!=[tuple(int(r[k]) for k in fields) for r in cells]:
        raise ValueError("Different R1033 intersections")
    return seen


def joint(method,refs,control,recovery):
    if set(control)!=set(recovery):
        raise ValueError("Unpaired assignments")
    rows = []
    for i,(genes,mask) in enumerate(refs,1):
        counts = Counter(control[g]+recovery[g] for g in genes)
        for (a,e,s,x,y,z),v in sorted(counts.items()):
            rows.append(dict(configuration=method,unit=i,n=len(genes),count=v,
                             old_hit=a,old_out=e,old_size=s,new_hit=x,new_out=y,new_size=z))
    if sum(r["count"] for r in rows)!=len(control):
        raise ValueError("Not a reference partition")
    return rows


def measure(study,refs,tasks):
    info = []
    states = {}
    for method,arm,where in tasks:
        if arm=="external":
            continue
        key = dict(configuration=method,arm=arm)
        prior, = records("R827_scores",study="ob",**key)
        earlier, = records("R1033_panels",source="local",**key)
        path = Path(where)
        sha,stats,counts = journal_groups.local(study,refs,method,arm,path,prior)
        if (earlier["reason"]!="eligible" or earlier["prediction"]!=sha or
                any(int(earlier[k])!=v for k,v in stats.items()) or (method,arm) in states):
            raise ValueError("Different panel")
        file,parser,prediction = raw_score.prediction("ob",method,arm,path)
        partition = groups.group_inventory(groups.read_groups(file,parser),study.owners,complete=True)
        cells = records("R1033_cells",source="local",**key)
        data = anchors(partition,refs,cells)
        if digest(file)!=sha or sha!=prediction or len(counts)!=len(cells) or len(data)!=1895:
            raise ValueError("Changed source")
        states[method,arm] = data
        info.append(dict(**key,prediction=sha,inputs=prior["inputs"],references=prior["references"],
                         proteins=stats["assigned"],groups=stats["groups"],cells=len(cells),genes=len(data)))
    if len(info)!=4 or len(study.owners)!=251378 or len(refs)!=70:
        raise ValueError("Different OrthoBench input")
    paired = []
    for method in ("OrthoHMM2-Seq","OrthoHMM2-Phy"):
        paired.extend(joint(method,refs,states[method,"control"],states[method,"recovery"]))
    return info,paired


def run(name):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30 or not re.fullmatch(r"R1039[a-z]?-ob",name):
        raise ValueError("Resources or destination")
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    with timed(clock,"match"):
        study = raw_score.Study("ob",frozen("ob","seq")/"input",raw_sources.roots()["ob"])
        refs = list(groups.raw_refs("ob",study.folder,study.manifest))
        info,paired = measure(study,refs,raw_rerun.tasks("ob"))
        table(dest/"inputs.tsv",info)
        table(dest/"anchors.tsv",paired)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="ob",script=digest(__file__),
          protocol=digest(HERE/"GENE_PRECISION.md"),clock=clock,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(*sys.argv[1:])
