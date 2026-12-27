"""R739. Reconstruct length classes on the recovery inputs, not the trace sequences."""
import os
import sys

from Bio.SeqIO.FastaIO import SimpleFastaParser
import numpy as np

import matched_calls as cli
from common import HERE,REC,digest,task_cpus,write
from observed_rescue import original
from recall_origins import checked
from recall_points import KINDS,SCOPES
from report import table
from screen_combine import cache
import stages
from validation_register import records


def read_lengths(d):
    ds = d.name
    arm, = records("R696_products",dataset=ds,mode="phy",arm="recovery")
    parent = "production" if ds=="qfo" else "confirmation"
    path = REC/parent/(arm["source"]+"-"+ds+"-phy")
    files = {r["filename"]:r["sha256"] for r in records("R696_inputs",dataset=ds)}
    if digest(path/"manifest.json")!=arm["manifest"]:
        raise ValueError("Different application run")
    lengths = np.zeros(d.n,np.int64)
    fragments = np.zeros(d.n,bool)
    notes = []
    for file in sorted((path/"input").iterdir()):
        if digest(file)!=files.pop(file.name):
            raise ValueError("Different application input")
        n = flags = residues = 0
        with file.open() as f:
            for header,seq in SimpleFastaParser(f):
                idx = d.ids[header.split()[0]]
                if lengths[idx] or not seq:
                    raise ValueError("Missing sequence or nonunique key")
                desc = header.partition(" OS=")[0].lower()
                label = "(fragment)" in desc or "(fragments)" in desc
                lengths[idx] = len(seq)
                n += 1
                residues += len(seq)
                if label:
                    flags += 1
                    fragments[idx] = True
        if ds=="qfo":
            tip, = records("R737_tips",dataset=ds,proteome=file.stem)
            if int(tip["flagged"])!=flags:
                raise ValueError("Different count of fragment labels")
        notes.append(dict(filename=file.name,genes=n,residues=residues,
                          flagged=flags if ds=="qfo" else None))
    if files or not lengths.all():
        raise ValueError("Incomplete protein census")
    root = REC/"results"/("R003-"+ds)
    ref = stages.checked(root,"trace.npz","trace")
    if not np.array_equal(ref["lengths"],lengths):
        raise ValueError("Lengths disagree")
    return lengths,fragments,notes


def types(x,y,significant,same):
    a,b = np.minimum(x,y),np.maximum(x,y)
    if np.any(a<=0):
        raise ValueError("Invalid lengths")
    return 8*same.astype(int)+4*(a<150)+2*(a*2<b)+(~significant).astype(int)


def compress(unit,scope,cell,first,second):
    """Sparse cube of reference positives by both outcomes and control evidence."""
    if (len(cell)==0 or min(unit)<0 or min(scope)<0 or not 0<=min(cell)<=max(cell)<16
            or max(scope)>=len(SCOPES)):
        raise ValueError("Invalid or missing observations")
    key = (unit*len(SCOPES)+scope)*16+cell
    state = 2*(~first).astype(int)+(~second).astype(int)
    counts = np.bincount(key*4+state)
    for i in np.unique(key):
        values = np.pad(counts[4*i:4*i+4],(0,max(0,4*i+4-len(counts))))
        idx,cat = divmod(i//16,len(SCOPES))
        yield dict(index=idx,scope=list(SCOPES)[cat],within=int(bool(i&8)),
                   short=int(bool(i&4)),unequal=int(bool(i&2)),indirect=i&1,
                   **dict(zip(KINDS,values,strict=True)))


def measure(r,ev,after,peer,lengths,fragments):
    sel = r.positive
    if (not r.present.all() or any(not np.array_equal(getattr(r,k),ev[k])
                                  for k in ("positive","x","y","fi"))):
        raise ValueError("Different label order")
    x,y = r.x[sel],r.y[sel]
    same = r.sp[x]==r.sp[y]
    if r.qfo:
        flags = fragments[x]|fragments[y]
        for z,keep in (("all",np.ones_like(same)),("cross",~same)):
            row, = records("R737_census",endpoint=r.name,stratum="fragment",scope=z)
            if np.count_nonzero(keep & flags)!=int(row["n"]):
                raise ValueError("Different reference fragment count")
    labels = types(lengths[x],lengths[y],ev["significant"][sel],same)
    scope = np.full(len(sel),-1,dtype=int)
    groups = {reason:i for i,key in enumerate(SCOPES) for reason in SCOPES[key]}
    for reason,mask in [("control_hit",ev["final"] & sel), *original(ev,r)]:
        if (mask & ~sel).any() or (scope[mask]!=-1).any():
            raise ValueError("Category overlap")
        scope[mask] = groups[reason]
    unit = r.fi[sel] if r.name in ("OrthoBench","SwissTrees") else np.zeros_like(x)
    return [dict(endpoint=r.name,**v) for v in
            compress(unit,scope[sel],labels,after.tp[sel],peer.tp[sel])]


def run(label):
    if task_cpus()!=1:
        raise ValueError("One reader only")
    _,ds = label.split("-")
    dest = REC/"results"/label
    dest.mkdir()
    for k in ("R003","R005"):
        ref, = records("TRACE_inventory",experiment=k,dataset=ds)
        if digest(REC/"results"/(k+"-"+ds)/ref["receipt"])!=ref["sha256"]:
            raise ValueError("Unverified trace")
    d = cli.Dataset(ds)
    lengths,fragments,notes = read_lengths(d)
    (item,path), = ((v,p) for v,p in cli.arms(ds) if v["configuration"]=="OrthoFinder-Phy")
    peer,_ = cli.predictions(d,item,path)
    ours = {e:(v,h) for a,e,v,h in cli.ours(d,"OrthoHMM2-Phy") if a=="recovery"}
    output = []
    for r in d.refs:
        state,stamp = ours[r.name]
        checked(r,"OrthoHMM2-Phy","recovery",stamp,state)
        checked(r,"OrthoFinder-Phy","external",item["sha256"],peer[r.name])
        output.extend(measure(r,cache(d,"R005",r.name),state,peer[r.name],lengths,fragments))
    table(dest/"lengths.tsv",notes)
    table(dest/"cells.tsv",output)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
          driver=digest(__file__),reader=digest(cli.__file__),peer=item["sha256"],
          design=digest(HERE/"R737_design.tsv"),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
