"""R776. Direct support for the QfO Phy additions in both production searches."""
from hashlib import sha256
import os
import sys

import numpy as np

import orthohmm.orthohmm
import leidenalg._c_leiden
import evidence_channels as ec
import functional_contrast as fn
from common import HERE,REC,digest,read,task_cpus,timed,verify,write
from reference import contains,packed
from report import table
from validation_register import records


def prior(name):
    path = REC/"results"/(name+"-qfo")
    row, = records(name+"_jobs",dataset="qfo")
    stamp = digest(path/"verified.json")
    control = read(path/"verified.json")
    if (row["sha256"]!=stamp or row["job"]!=str(control["job"]) or
            any(digest(path/k)!=v for k,v in control.get("files",{}).items())):
        raise ValueError("Unverified search data")
    return path,control,stamp


def index(q,t,n):
    if (len(q)!=len(t) or q.min()<0 or t.min()<0 or q.max()>=n or t.max()>=n):
        raise ValueError("Nonlocal hit index")
    return q.astype(np.int64)*n+t


def verify_subset(n,first,later,original):
    q,t,s = later
    keys = index(q,t,n)
    other = index(*original[:2],n)
    order = np.argsort(keys)
    if not np.all(np.diff(keys[order])>0):
        raise ValueError("Duplicate supplementary match")
    new = order[~contains(first,keys[order])]
    wanted = np.argsort(other)
    if (not np.array_equal(keys[new],other[wanted]) or
            not np.array_equal(s[new],original[-1][wanted])):
        raise ValueError("Novel match or normalized score differs")
    return keys[new]


def bind(d):
    warm,_,receipt = prior("R769b")
    old,_,source = prior("R053")
    _,prior_run,repeat = prior("R327")
    if prior_run["script"]!=digest(HERE/"check_missing.py") or prior_run["source"]!=source:
        raise ValueError("Unlinked multi-target search")
    q,t = (np.load(d.checkpoint/("hit_"+key+".npy"),mmap_mode="r")
           for key in ("queries","targets"))
    first = index(q,t,d.n)
    first.sort()
    cross = tuple(np.load(warm/(k+".npy"),allow_pickle=False) for k in "qts")
    with np.load(old/"novel.npz",allow_pickle=False) as npz:
        base = [npz[k] for k in ("x","y","score")]
    extra = verify_subset(d.n,first,cross,base)
    if prior_run["n"]!=len(cross[0]) or prior_run["new"]!=len(extra):
        raise ValueError("Different supplementary support")
    record = dict(primary=len(q),tested=prior_run["tested"],additional=len(cross[0]),novel=len(extra),
                  original=source,gather=repeat,probe=receipt,keys=sha256(extra).hexdigest())
    return first,extra,record


def direct(keys,hits,n):
    return contains(hits,keys).astype(np.int8)+contains(hits,keys%n*n+keys//n)


def arms(d):
    base = REC/"production/R139-qfo-phy"
    owners = ec.gene_species(base/"input",read(base/"manifest.json")["inputs"])
    all_calls,tiers,proof = ec.catalog(base,d.ids,owners,True)
    row, = records("R700_proof",arm="recovery")
    original = d.pairs()
    control, = records("R175_composition",arm="control",mode="phy",metric="GO")
    if (any(str(v)!=row[k] for k,v in proof.items()) or fn.key_sha(original)!=control["pair_sha"]):
        raise ValueError("Unexpected call files")
    added = ~contains(original,all_calls)
    return all_calls,all_calls[added],tiers[added]


def reference(ref,all_calls,keys):
    known = ref.eligible
    pos = contains(np.sort(ref.keys[known & ref.positive]),keys)
    if ref.macro:
        neg = contains(np.sort(ref.keys[known & ~ref.positive]),keys)
    else:
        false = ref.false_positives(ref.prediction(pairs=all_calls),pairs=all_calls)
        a,b = np.array(sorted(false),np.int64).reshape((-1,2)).T
        neg = contains(np.sort(packed(a,b,ref.n)),keys)
    if np.any(pos&neg):
        raise ValueError("Ambiguous reference")
    return pos,neg


def cell(code):
    tier,directions = divmod(int(code),9)
    main,new = divmod(directions,3)
    if main+new>2 or not tier:
        raise ValueError("Repeated direction or absent call")
    return dict(source=ec.TIERS[tier],primary=main,novel=new)


def functional(d,all_calls,keys,bins,sizes):
    path = REC/"official/R155"
    ids = {fn.official._strip_to_uniprot(name):i for i,name in enumerate(d.names)}
    if len(ids)!=d.n:
        raise ValueError("Ambiguous accession")
    for metric,meta in read(path/"native.json")["evidence"]["functional"].items():
        expected, = records("R773_scores",arm="recovery",metric=metric)
        if (digest(path/"verified.json")!=expected["assessment"] or
                meta["raw_sha256"]!=expected["raw_sha256"] or fn.key_sha(all_calls)!=expected["pair_sha"]):
            raise ValueError("Changed assessment")
        pairs,values = fn.raw_scores(path,metric,meta,ids)
        if not contains(all_calls,pairs).all() or len(pairs)!=len(np.unique(pairs)):
            raise ValueError("Duplicate or unsubmitted observation")
        selected = contains(keys,pairs)
        code = bins[np.searchsorted(keys,pairs[selected])]
        seen = np.bincount(code,minlength=len(sizes))
        total = np.bincount(code,weights=values[selected],minlength=len(sizes))
        for i in np.flatnonzero(sizes):
            yield dict(metric=metric,**cell(i),submitted=int(sizes[i]),
                       scored=int(seen[i]),total=float(total[i]))


def run(label):
    verify()
    dest = REC/"results"/label
    dest.mkdir()
    if task_cpus()!=1:
        raise ValueError("Use one evaluator")
    clock = {}
    with timed(clock,"score_binding"):
        d = ec.Dataset("qfo")
        main,new,receipt = bind(d)
        table(dest/"binding.tsv",[receipt])
    with timed(clock,"evidence"):
        calls,added,tiers = arms(d)
        a,b = direct(added,main,d.n),direct(added,new,d.n)
        bins = tiers*9+a*3+b
        sizes = np.bincount(bins,minlength=45)
        counts = []
        for ref in d.refs:
            pos,neg = reference(ref,calls,added)
            hits,errors = (np.bincount(bins[mask],minlength=45) for mask in (pos,neg))
            for i in np.flatnonzero(sizes):
                counts.append(dict(endpoint=ref.name,**cell(i),added=int(sizes[i]),
                                   tp=int(hits[i]),fp=int(errors[i]),
                                   unlabelled=int(sizes[i]-hits[i]-errors[i])))
        table(dest/"counts.tsv",counts)
    with timed(clock,"functional"):
        table(dest/"levels.tsv",list(functional(d,calls,added,bins,sizes)))
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",clock=clock,
         script=digest(__file__),source=digest(ec.__file__),
         files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
