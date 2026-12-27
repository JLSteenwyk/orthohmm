"""R882: cross-species overlap of Seq, full-run memberships and native calls on QfO."""
from collections import Counter
from itertools import islice
from math import comb
import os
from pathlib import Path
import shutil
import sys

import numpy as np

from benchmark_tools.orthofinder_mcl_to_orthogroups import iter_mcl_clusters, load_sequence_ids
from common import HERE, REC, digest, frozen, task_cpus, write
import direct_qfo as q
from group_constraints import cases
from group_feasibility import eligible
import matched_sources as external
from raw_rerun import tasks
from raw_score import Study, sufficient, summary
from raw_sources import roots
from report import table
import standalone_check as cli
from validation_register import records


def cross(groups,sp):
    within = Counter((v,sp[g]) for g,v in groups.items())
    return sum(comb(n,2) for n in Counter(groups.values()).values())-sum(comb(n,2) for n in within.values())


def labels(panel,source,n):
    blocks = q.group_inventory(source,panel.owners,complete=True)
    ids = {panel.genes[g]:i for i,b in enumerate(blocks) for g in b}
    if len(ids)!=len(panel.sp) or max(ids.values())+1!=int(n):
        raise ValueError("Wrong partition")
    return ids


def own(panel,arm,locations):
    tables = []
    hashes = []
    for mode in ("seq","phy"):
        _,row = cli.reference("qfo",mode,arm)
        out = locations[mode,arm]
        file = out/cli.GROUPS
        if digest(file)!=row["membership"]:
            raise ValueError("Different assignment")
        tables.append(labels(panel,q.read_groups(file,"named"),row["groups"]))
        hashes.append(row["membership"])
    return tables,hashes,out/cli.PAIRS,row["pairs"]


def comparator(panel):
    if external.digest(external.OF)!=external.PINS[external.OF]:
        raise ValueError("Changed OrthoFinder manifest")
    src = external.read(external.OF)["rows"]["QfO"]
    seq,_,_,mcl,full = map(external.checked,src["checked"])
    if src["identifiers_restored"] or src["genes"]!=len(panel.genes):
        raise ValueError("Unexpected QfO identifiers")
    pins = []
    source = {}
    for r in external.read(external.QFO)["methods"]:
        if not r["key"].startswith("orthofinder_3_1_5_"):
            continue
        converter = external.read(external.checked(r["conversion"]))
        records_ = {item["path"]:item for item in converter["checked_records"]}
        if any(records_[v["path"]]!=v for v in src["checked"]):
            raise ValueError("Converter belongs to another run")
        expected, = records("R667_inventory",study="qfo",configuration=external.MAP[r["key"]])
        if (expected["sha256"]!=converter["filtered_pairs"]["sha256"]
                or expected["receipt"]!=r["conversion"]["sha256"] or converter["removed_mapping_pairs"]):
            raise ValueError("Different pair stage")
        pins.append(converter["admission"]["sha256"])
        source[r["key"]] = converter["filtered_pairs"]
    if external.digest(external.QFO)!=external.PINS[external.QFO] or len(pins)!=2 or pins[0]!=pins[1]:
        raise ValueError("Different OrthoFinder runs")
    mapping = load_sequence_ids(seq)
    if set(mapping.values())!=panel.genes.keys() or len(mapping)!=len(panel.genes):
        raise ValueError("Incomplete initial mapping")
    partition = ([mapping[i] for i in part] for part in iter_mcl_clusters(mcl))
    a = labels(panel,partition,src["mcl_groups"])
    b = labels(panel,q.read_groups(full,"named"),src["official_groups"])
    native = source["orthofinder_3_1_5_full"]
    hashes = [digest(mcl),digest(full)]
    return (a,b),hashes,Path(native["path"]),native["sha256"]


def native_overlap(values,a,b):
    # Count all membership intersections without enumerating all within-group pairs.
    ids = np.zeros((2,max(a)+1),np.int32)
    for col,source in enumerate((a,b)):
        if source.keys()!=a.keys():
            raise ValueError("Different assignment universe")
        ids[col,list(source)] = list(source.values())
    counts = np.zeros(4,dtype=np.int64)
    for k in range(0,len(values),250000):
        keys = values[k:k+250000]
        x,y = keys>>32,keys&0xffffffff
        sa,gb = ids[:,x]==ids[:,y]
        counts += np.bincount(sa.astype(np.int8)+2*gb,minlength=4)
    return list(map(int,counts))


def combinations3(a,b,sp,keys):
    both = cross({g:(v,b[g]) for g,v in a.items()},sp)
    union = [0,cross(a,sp)-both,cross(b,sp)-both,both]
    native = native_overlap(keys,a,b)
    result = {k:union[k]-native[k] for k in range(1,4)}
    result.update({4+k:n for k,n in enumerate(native)})
    if min(result.values())<0 or sum(native)!=len(keys):
        raise ValueError("Unbalanced pair paths")
    return result


def mask_counts(sets):
    a,b,c = sets
    return Counter(int(p in a)+2*(p in b)+4*(p in c) for p in a|b|c)


def readback(panel,products,tool,arm):
    (a,b),hashes,path,pin = products
    ours = tool=="OrthoHMM2"
    if digest(path)!=pin:
        raise ValueError("Different native predictions")
    with path.open() as stream:
        keys = np.fromiter(q.native(stream,ours,panel.genes if ours else panel.accessions,panel.sp),np.int64)
    selected = q.restrict(keys,panel.selected)
    whole = combinations3(a,b,panel.sp,keys)
    errors = (eligible(panel,a),eligible(panel,b),set(q.eligible_errors(selected,panel.labels,panel.sp)))
    meta = dict(tool=tool,arm=arm)
    inventory = dict(**meta,seq=hashes[0],groups=hashes[1],pairs=pin,
                     **{"mask"+str(k):v for k,v in whole.items()})
    units,paths = [],[]
    for endpoint,unit,n,true,wrong in cases(panel):
        def called(pool):
            return ({p for p in pool if a[p[0]]==a[p[1]]},
                    {p for p in pool if b[p[0]]==b[p[1]]},selected & pool)
        t = mask_counts(called(true))
        f = mask_counts(errors if endpoint=="VGNC" else called(wrong))
        info = dict(**meta,endpoint=endpoint,unit=unit)
        for i in range(1,8):
            if max(f[i],t[i])>whole[i]:
                raise ValueError("Impossible path")
            paths.append(dict(**info,mask=i,tp=t[i],fp=f[i]))
        for bit,name in ((1,"seq"),(2,"groups"),(4,"native")):
            tp = sum(v for k,v in t.items() if bit & k)
            fp = sum(v for k,v in f.items() if bit & k)
            units.append(dict(**info,product=name,tp=tp,fp=fp,fn=n-tp))
    for name,bit,mode in (("seq",1,"Seq"),("native",4,"Phy")):
        for endpoint in ("VGNC",*q.ENDS):
            totals = [(r["tp"],r["fp"],r["fn"],1.) for r in units
                      if r["product"]==name and r["endpoint"]==endpoint]
            ref, = records("R827_scores",configuration=tool+"-"+mode,arm=arm,endpoint=endpoint)
            valid = hashes[0] if name=="seq" else pin
            if not ours and name=="seq":
                manifest, = records("R667_inventory",study="qfo",configuration="OrthoFinder-Seq")
                valid = manifest["sha256"]
            if (ref["prediction"]!=valid or sufficient(totals)!=ref["counts_sha"]
                    or any(ref[k]!=str(v) for k,v in summary(endpoint,totals).items())
                    or ref["pairs"]!="NA" and int(ref["pairs"])!=sum(v for k,v in whole.items() if k&bit)):
                raise ValueError("Prior score disagreement")
    return inventory,units,paths


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    dest = REC/"results"/label
    dest.mkdir()
    study = Study("qfo",frozen("qfo","seq")/"input",roots()["qfo"])
    paths = {(key.rsplit("-",1)[1].lower(),arm):Path(path) for key,arm,path in islice(tasks("qfo"),4)}
    data = dict(inventory=[],units=[],paths=[])
    for arm in ("control","recovery","external"):
        product = comparator(study.qfo) if arm=="external" else own(study.qfo,arm,paths)
        tool = "OrthoFinder" if arm=="external" else "OrthoHMM2"
        row,units,moves = readback(study.qfo,product,tool,arm)
        data["inventory"].append(row)
        data["units"].extend(units)
        data["paths"].extend(moves)
        print(arm,row,flush=True)
        for name,items in data.items():
            table(dest/(name+".tsv"),items)
        del product
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",source=digest(__file__),
          inputs=study.input_sha,references=cli.stamp(study.manifest),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
