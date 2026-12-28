"""R1033. Anonymous OrthoBench intersections for two separate measurement sources."""
from collections import Counter
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

from common import HERE, REC, WORK, digest, frozen, task_cpus, timed, write
import direct_groups as groups
import raw_rerun
import raw_score
import raw_sources
from report import table
from validation_register import records


WORKBOOK = "0493e077312cb333aa1de13646a9792128fbe40f7d0c70a448e058d1ea5e20c2"
PDF = "be9fe29b88cd237554769cd3f6c6e4fb029215359dddf75b5f150c78abaa47f5"
SHEETS = ("OF3_Align_ST","OF3_DB","OF3_Linear")
ADDITIONAL = {"Mnemiopsis_leidyi","Nematostella_vectensis","Trichoplax_adhaerens"}
FIELDS = ("missing_groups","missing_genes","fusion","fission","recall","precision","entropy")


def intersections(refs, partition, outside):
    labelled = {}
    for i,(genes,mask) in enumerate(refs,1):
        if len(genes)<2 or genes & (mask | labelled.keys()):
            raise ValueError("Reference overlap")
        labelled.update(dict.fromkeys(genes,i))
    data,occurrences = [],Counter()
    number = singles = 0
    for number,genes in enumerate(partition,1):
        assigned = set(genes)
        if not genes or len(genes)!=len(assigned):
            raise ValueError("Invalid group")
        occurrences.update(genes)
        singles += len(assigned)==1
        counts = Counter(labelled[g] for g in assigned if g in labelled)
        if not counts:
            continue
        extra = len(assigned & outside)
        for i,a in sorted(counts.items()):
            data.append(dict(unit=i,group=number,n=len(refs[i-1][0]),hit=a,
                             size=len(assigned),masked=len(refs[i-1][1] & assigned),extra=extra))
    if not number or not data:
        raise ValueError("Empty panel")
    stats = dict(groups=number,assigned=len(occurrences),singletons=singles,
                 overlap=sum(v>1 for v in occurrences.values()),
                 reference_overlap=sum(occurrences[g]>1 for g in labelled))
    return stats, data


def local(study,refs,method,arm,location,prior):
    scores, = study.read(method,arm,location)
    for k,v in scores.items():
        if k not in raw_score.RATES and str(v)!=prior[k]:
            raise ValueError(("Different R827 result",method,arm,k))
    path,parser,expected = raw_score.prediction("ob",method,arm,location)
    assigned = groups.memberships(groups.read_groups(path,parser),study.owners,restore=parser=="of_native")
    stats,data = intersections(refs,assigned,set())
    if any(stats[k]!=int(prior[k]) for k in ("assigned","groups","overlap")) or digest(path)!=expected:
        raise ValueError("Different membership inventory")
    return expected, stats, data


def from_sheet(values,owners):
    # The workbook contains one labelled group per non-empty cell, not a column per species.
    seen = set()
    inventory = Counter()
    species = set()
    extra = set()
    output = []
    for cells in values:
        if len(cells)!=1:
            raise ValueError("Unexpected workbook layout")
        line, = cells
        if line is None:
            continue
        inventory["rows"] += 1
        if len(line)>=32767:
            inventory["capped"] += 1
        label,sep,tail = line.partition(":")
        if not sep or not tail.strip() or not label.strip() or label in seen:
            inventory["malformed"] += 1
            continue
        seen.add(label)
        items = []
        for token in tail.strip().split(","):
            key = token.strip()
            sp,sep,gene = key.partition(".")
            if not sp or not sep or not gene:
                inventory["malformed"] += 1
                continue
            species.add(sp)
            if sp in ADDITIONAL:
                extra.add(key)
                items.append(key)
            elif gene in owners and owners[gene].split(".")[0]==sp:
                items.append(gene)
            else:
                inventory["unknown"] += 1
        if not items or len(items)!=len(set(items)):
            inventory["malformed"] += 1
        else:
            output.append(items)
    if extra & owners.keys():
        raise ValueError("External name collision")
    bad_species = species != ADDITIONAL | {v.split(".")[0] for v in owners.values()}
    audit = {k:inventory[k] for k in ("capped","malformed","unknown","rows")}
    audit.update(species=len(species),outside=len(extra),different_species=int(bad_species))
    return output,extra,audit


def printed(text):
    found = []
    for name in SHEETS:
        row, = [line.split() for line in text.splitlines() if line.split()[:1]==[name]]
        if len(row)!=10 or any(not re.fullmatch(r"[0-9]+(?:[.][0-9]+)?",s) for s in row[1:]):
            raise ValueError("Check the Supplementary Table 1.1 extraction")
        found.append(dict(configuration=name,**dict(zip(FIELDS,row[1:8],strict=True))))
    return found


def measure(study,refs,book):
    import openpyxl

    cells,profiles,raw = [],[],[]
    expected = {(r["configuration"],r["arm"]):r for r in records("R827_scores",study="ob")}

    def add(source,method,arm,sha,stats,info,rows):
        key = dict(source=source,configuration=method,arm=arm)
        bad = [k for k in ("capped","malformed","unknown","different_species") if info.get(k)]
        if stats.get("overlap"):
            bad.append("overlap")
        record = dict(**key,prediction=sha,**stats,**info,reason=";".join(bad) or "eligible")
        profiles.append(record)
        if bad:
            return
        cells.extend(dict(**key,**r) for r in rows)
        print(method,arm,len(rows),flush=True)

    for name,arm,path in raw_rerun.tasks("ob"):
        sha,stats,data = local(study,refs,name,arm,Path(path),expected.pop((name,arm)))
        add("local",name,arm,sha,stats,dict(species=12,outside=0),data)
    if len(profiles)!=12 or expected:
        raise ValueError("Local coverage")
    w = openpyxl.load_workbook(book,read_only=True,data_only=True)
    try:
        if len(w.sheetnames)!=14:
            raise ValueError("Publication coverage")
        for name in SHEETS:
            assignments,extra,info = from_sheet(w[name].values,study.owners)
            stats,cross = {},[]
            if not any(info[k] for k in ("capped","malformed","unknown","different_species")):
                stats,cross = intersections(refs,assignments,extra)
            add("article",name,"published",WORKBOOK,stats,info,cross)
    finally:
        w.close()
    for i,(ref,mask) in enumerate(refs,1):
        raw.append(dict(unit=i,n=len(ref),mask=len(mask)))
    return profiles,cells,raw


def run(name):
    root = WORK/"nature_methods_panel_20261201/oriented-sources"
    book = root/"41592_2026_3126_MOESM4_ESM.xlsx"
    pdf = root/"orthofinder-v3-supp-2026.pdf"
    if (task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30 or
            digest(book)!=WORKBOOK or digest(pdf)!=PDF or not re.fullmatch(r"R1033[a-z]?-ob",name)):
        raise ValueError("Resources or source integrity")
    clock = {}
    dest = REC/"results"/name
    dest.mkdir()
    with timed(clock,"recheck"):
        study = raw_score.Study("ob",frozen("ob","seq")/"input",raw_sources.roots()["ob"])
        refs = list(groups.raw_refs("ob",study.folder,study.manifest))
        if len(refs)!=70 or sum(len(g) for g,_ in refs)!=1895:
            raise ValueError("Reference set size")
        readings = printed(subprocess.check_output(["pdftotext","-layout",str(pdf),"-"],text=True))
    with timed(clock,"intersections"):
        profiles,cells,families = measure(study,refs,book)
        for label,data in (("panels",profiles),("cells",cells),("families",families),("printed",readings)):
            table(dest/(label+".tsv"),data)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="ob",script=digest(__file__),
          protocol=digest(HERE/"ORTHOBENCH_UNITS.md"),workbook=WORKBOOK,publication=PDF,clock=clock,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(*sys.argv[1:])
