"""Read the published group workbook by cell width and independently by group labels."""
from collections import defaultdict
from hashlib import sha256
import os
import re
import shutil
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from common import HERE, REC, WORK, digest, frozen, task_cpus, timed, write
import direct_groups as groups
from journal_groups import SHEETS, WORKBOOK, from_sheet, intersections
import raw_score
import raw_sources
from report import table
from validation_register import records


BOUNDARIES = {SHEETS[0]:[10,12,14,16], SHEETS[1]:[28,107], SHEETS[2]:[1]}
LIMIT = 32759
LABEL = re.compile(r"^[^\s:,]+:")


def by_width(cells, limit=LIMIT):
    stream = iter(cells)
    result = []
    for i,a in stream:
        if not LABEL.match(a) or len(a)>limit:
            raise ValueError("Unlabelled cell or unexpected width")
        if len(a)==limit:
            j,b = next(stream,(0,""))
            if j!=i+1 or not b or ":" in b or len(b)>=limit:
                raise ValueError("Invalid continuation")
            result.append((i,j,a+b))
        else:
            result.append((i,i,a))
    return result


def by_label(cells):
    result = []
    for i,value in cells:
        if ":" in value:
            result.append((i,i,value))
        elif not result or i!=result[-1][1]+1 or not value:
            raise ValueError("Gap or empty continuation")
        else:
            start,_,part = result[-1]
            result[-1] = start,i,part+value
    return result


def fingerprint(line):
    return sha256(line.encode("utf-8")).hexdigest()


def compare(name,physical,independent,starts):
    if physical!=independent or len(dict(physical))!=len(physical):
        raise ValueError("Physical cell mismatch")
    joined = by_width(physical)
    if joined!=by_label(independent) or [a for a,b,_ in joined if b!=a]!=starts:
        raise ValueError("Logical line mismatch")
    divisions,original = [],[]
    for i,j,s in joined:
        if i==j:
            original.append((i,s))
        else:
            lhs,rhs = s[:LIMIT],s[LIMIT:]
            original.extend(((i,lhs),(j,rhs)))
            divisions.append(dict(configuration=name,first=i,last=j,width=len(lhs),continued=len(rhs),
                                  left=fingerprint(lhs),right=fingerprint(rhs),joined=fingerprint(s)))
    if original!=physical:
        raise ValueError("Lossy conversion")
    return [(s,) for _,_,s in joined],divisions


def independent(path):
    with ZipFile(path) as z:
        workbook = ET.parse(z.open("xl/workbook.xml"))
        nodes = workbook.findall(".//{*}sheet")
        links = {item.get("Id"):item.get("Target")
                 for item in ET.parse(z.open("xl/_rels/workbook.xml.rels")).getroot()}
        if [r.get("name") for r in nodes[:3]]!=list(SHEETS):
            raise ValueError("Worksheet order")
        loc = defaultdict(list)
        for i,sheet in enumerate(nodes[:3],1):
            key, = [v for k,v in sheet.items() if k.endswith("}id")]
            target = links[key]
            if target!="worksheets/sheet%d.xml" % i:
                raise ValueError("Worksheet path")
            tree = ET.parse(z.open("xl/"+target))
            previous = 0
            for row in tree.findall(".//{*}row"):
                number = int(row.get("r"))
                item, = row.findall("{*}c")
                if (number<=previous or item.get("r")!="A"+str(number)
                        or item.get("t")!="s" or item.find("{*}f") is not None):
                    raise ValueError("Worksheet format")
                loc[sheet.get("name")].append((number,int(item.findtext("{*}v"))))
                previous = number
        wanted = {v for name in SHEETS for _,v in loc[name]}
        strings = {}
        index = -1
        with z.open("xl/sharedStrings.xml") as stream:
            for _,item in ET.iterparse(stream):
                if not item.tag.endswith("}si"):
                    continue
                index += 1
                if index in wanted:
                    text, = item.findall("{*}t")
                    strings[index] = text.text
                item.clear()
    return {s:[(n,strings[i]) for n,i in loc[s]] for s in SHEETS}


def logical_groups(rows,owners):
    # Physical width has already been checked. A reassembled group can
    # exceed the Excel cell limit without losing any identifiers.
    panel,outside,audit = from_sheet(rows,owners)
    audit["long_lines"] = audit.pop("capped")
    if audit["long_lines"]!=sum(len(s)>=32767 for s, in rows):
        raise ValueError("Unexpected logical width")
    return panel,outside,audit


def extract(path,study,refs):
    import openpyxl

    prior = {r["configuration"]:r for r in records("R1033_panels",source="article")}
    other = independent(path)
    book = openpyxl.load_workbook(path,read_only=True,data_only=True)
    stats,counts,divisions = [],[],[]
    try:
        for name in SHEETS:
            earlier = prior[name]
            physical = [(i,v) for i,(v,) in enumerate(book[name].values,1) if v is not None]
            if (len(physical)!=int(earlier["rows"]) or earlier["prediction"]!=WORKBOOK
                    or earlier["reason"]!="malformed;unknown"):
                raise ValueError("Earlier workbook mismatch")
            rows,info = compare(name,physical,other[name],BOUNDARIES[name])
            divisions.extend(info)
            panel,outside,audit = logical_groups(rows,study.owners)
            errors = [k for k in ("malformed","unknown","different_species") if audit[k]]
            key = dict(source="article",configuration=name,arm="published")
            measurements,cells = {},[]
            if not errors:
                measurements,cells = intersections(refs,panel,outside)
                if measurements["overlap"]:
                    errors.append("overlap")
            if not errors:
                counts.extend(dict(**key,**r) for r in cells)
            stats.append(dict(**key,prediction=WORKBOOK,**measurements,**audit,joins=len(info),
                              physical=len(physical),reason=";".join(errors) or "eligible"))
    finally:
        book.close()
    return stats,counts,divisions


def run(name):
    path = WORK/"nature_methods_panel_20261201/oriented-sources/41592_2026_3126_MOESM4_ESM.xlsx"
    if (task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30 or digest(path)!=WORKBOOK
            or not re.fullmatch(r"R1037[a-z]?-ob",name)):
        raise ValueError("Resources or source integrity")
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    with timed(clock,"cells"):
        study = raw_score.Study("ob",frozen("ob","seq")/"input",raw_sources.roots()["ob"])
        refs = list(groups.raw_refs("ob",study.folder,study.manifest))
        info,data,joins = extract(path,study,refs)
        table(dest/"panels.tsv",info)
        table(dest/"joins.tsv",joins)
        if data:
            table(dest/"cells.tsv",data)
    write(dest/"verified.json",dict(dataset="ob",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          clock=clock,protocol=digest(HERE/"CONTINUED_GROUPS.md"),reader=digest(HERE/"journal_groups.py"),
          workbook=WORKBOOK,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(*sys.argv[1:])
