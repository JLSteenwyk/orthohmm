"""R734. Re-read QfO coverage, actual scored subsets and their overlap with recovery Phy."""
from hashlib import sha256
import gzip
import json
import os
from pathlib import Path
import sys

import numpy as np

import matched_calls as cli
import matched_sources as src
from benchmark_tools.audit_qfo_fas_samples import read_sample
from benchmark_tools.compare_qfo_scored_pairs import read_scores
from common import HERE, REC, digest, read, task_cpus, timed, write
from reference import accession, contains
from report import table
from validation_register import records, check


METRICS = ("GO", "EC", "FAS")
OLD = HERE.parents[1]/"manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201"
COVERAGE = OLD/"qfo_pair_coverage.json"
BIND = src.BASE/"qfo_scored_pair_raw_binding_20260927.json"
FAS = src.BASE/"qfo_corrected_fas_sample_audit_20260928.json"
PINS = {COVERAGE:"b40950e55d3b6f540540485f71465f79c2426f45d2e8ea272d05cc068ec38201",
        BIND:"f2384c3944ec5d17d36a8bcc6e882846bf4eacba13de7cf562465c6778c0025a",
        FAS:"87adbfcd7e41804e5ffbd1f3e1c51d6b2ba1a8a3d7e61cac5d78bf42427af1d5"}


def proteomes(d,coverage):
    source = REC/"production/R139-qfo-phy/input"
    ids = {}
    for r in records("R696_inputs",dataset="qfo"):
        path = source/r["filename"]
        if digest(path)!=r["sha256"] or coverage["inputs"][path.stem]!=r["sha256"]:
            raise ValueError("Different inputs")
        with path.open() as f:
            first = next(f).split()[0].removeprefix(">")
        ids[path.stem] = int(d.sp[d.ids[first]])
    order = coverage["species_order"]
    index = [ids[k] for k in order]
    if (len(order)!=78 or set(index)!=set(range(78)) or set(ids)!=set(order)
            or d.n!=984137 or np.bincount(d.sp)[index].tolist()!=coverage["sizes"]):
        raise ValueError("Missing or reordered proteomes")
    return index


def application(mode,run):
    name = "OrthoHMM2-"+mode.title()
    receipt, = records("R175_identity",mode=mode)
    root = REC/"official"/run
    ph = digest(root/"verified.json")
    for f in ("native.json","inputs.json","pairs.qfo.tsv"):
        if digest(root/f)!=read(root/"verified.json")["files"][f]:
            raise ValueError("Different scoring receipt")
    evidence = read(root/"native.json")["evidence"]
    if read(root/"inputs.json")["pair_sha"]!=receipt["pair_sha"]:
        raise ValueError("Changed pair input")
    scores = {}
    for m in METRICS:
        row, = records("R175_composition",mode=mode,arm="candidate",metric=m)
        block = evidence["functional"][m]
        if (ph!=row["assessment"] or block["raw_sha256"]!=row["raw_sha256"] or
                receipt["pairs"]!=row["submitted"] or receipt["pair_sha"]!=row["pair_sha"]):
            raise ValueError("Different functional population")
        raw, = (root/"qfo_scoring/results"/m).glob("*raw.txt.gz")
        if digest(raw)!=block["raw_sha256"]:
            raise ValueError("Changed sample")
        population = block["reported_eligible_pairs"] if m=="FAS" else block["pairs"]
        scores[m] = (raw,block["score"],population,block["scored_pairs"],"scoring_receipt")
    return name, mode, root/"pairs.qfo.tsv", int(receipt["pairs"]), scores


def earlier(key):
    prior, = (v for v in read(src.QFO)["methods"] if v["key"]==key)
    scores = {}
    for m in METRICS:
        if m=="FAS":
            match, = (v for v in read(FAS)["methods"] if v["method"]==key)
            sample = match["sample_pairs"]
            bound = match["historical_execution_output_bound"]
            check(match["mean"],prior["scores"][m],m)
        else:
            match, = (v for v in read(BIND)["rows"] if v["method"]==key and v["metric"]==m)
            if match["admission"]!=prior["admission"]:
                raise ValueError("Wrong source admission")
            sample = prior["details"][m]["assessed_relations"]
            bound = match["direct_hash_binding"]
        scores[m] = (src.checked(match["raw"]), prior["scores"][m],prior["details"][m]["assessed_relations"],
                     sample,"execution_hash" if bound else "later_hash")
    return scores


def late(key,source):
    row, = (v for v in read(src.LAST)["runs"] if v["method"]==key and v["dataset"]=="QfO")
    blob = gzip.decompress((src.LAST.parent/row["receipt"]["path"]).read_bytes())
    if sha256(blob).hexdigest()!=row["receipt"]["sha256"]:
        raise ValueError("Unbound assessment")
    payload = json.loads(blob)
    if source!=src.checked(payload["stage"]["filtered_pairs"]):
        raise ValueError("Different mapped set")
    scores = {}
    for m in METRICS:
        r = payload["assessment"]["endpoints"][m]
        reported = r["native_participant"]["metric_x"]
        check(r["native_participant"]["metric_y"],r["score"],m)
        raw, = (source.parent/"assessment/results"/m).glob("*raw.txt.gz")
        scores[m] = (raw,r["score"],reported,None if m=="FAS" else reported,"retrospective_readback")
    return scores


def sources():
    for mode,label in (("phy","R155"),("seq","R154")):
        yield application(mode,label)
    for r,p in cli.arms("qfo"):
        key = r["source"]
        scores = late(key,p) if key in ("broccoli","hieranoid") else earlier(key)
        yield r["configuration"],key,p,int(r["expected"]),scores


def covered(sp,keys):
    n = len(sp)
    seen = np.zeros(n,dtype=bool)
    for start in range(0,len(keys),1<<20):
        a,b = np.divmod(keys[start:start+(1<<20)],n)
        if np.any(sp[a]==sp[b]):
            raise ValueError("Not a cross-species pair")
        seen[a]=seen[b]=True
    return np.bincount(sp[seen],minlength=int(max(sp))+1)


def extract(m,raw,ids,submitted):
    obs = read_sample(raw) if m=="FAS" else read_scores(raw,m)
    def pack(a,b):
        i,j = ids[a],ids[b]
        return min(i,j)*len(ids)+max(i,j)
    keys = np.fromiter((pack(a,b) for a,b in obs),np.int64,len(obs))
    values = np.fromiter(obs.values(),float,len(obs))
    if m!="FAS":
        values /= 1e6
    if len(np.unique(keys))!=len(obs) or not contains(submitted,keys).all():
        raise ValueError("Repeated or foreign scored pairs")
    return keys,values


def overlap(x,y):
    _,left,right = np.intersect1d(x[0],y[0],return_indices=True,assume_unique=True)
    a,b = x[1][left],y[1][right]
    return dict(shared=len(a),changed=int(np.count_nonzero(a!=b)),shared_sum=a.sum(),
                phy_shared_sum=b.sum(),unshared_sum=x[1].sum()-a.sum())


def audit(d, name, key, pairs, file, scores, coverage, order, ids, anchor):
    with file.open() as f:
        submitted = cli.read_pairs(f,d.ids,d.sp,pairs)
    count = covered(d.sp,submitted)[order]
    if key in ("seq","phy"):
        receipt, = records("R175_identity",mode=key)
        if receipt["pair_sha"]!=sha256(submitted).hexdigest():
            raise ValueError("Inconsistent native pairs")
        audit, = records("R492_audit",endpoint="VGNC",mode=key,arm="recovery")
        check(count.sum(),audit["pair_covered_genes"],name)
        check(pairs,audit["predicted_cross_species_pairs"],name)
    else:
        prior = coverage["methods"][key]
        if (prior["sha256"]!=digest(file) or prior["pairs"]!=pairs or prior["proteins"]!=count.sum()
                or prior["by_proteome"]!=count.tolist()):
            raise ValueError("Different prior coverage")
    rows = [dict(configuration=name,proteome=k,proteins=s,covered=n) for k,s,n in
            zip(coverage["species_order"],coverage["sizes"],count,strict=True)]
    metrics = []
    stamp = digest(file)
    for m,(raw,score,assessed,sample,binding) in scores.items():
        values = extract(m,raw,ids,submitted)
        n = len(values[0])
        if (sample is not None and n!=sample) or assessed!=(pairs if m=="FAS" else n):
            raise ValueError(("Scoring population",m,n,sample,assessed,pairs))
        mean = values[1].mean()
        if abs(mean-score)>(1e-12 if m=="FAS" else 5.051e-7):
            raise ValueError(("Different mean",name,m,mean,score))
        if name=="OrthoHMM2-Phy":
            anchor[m] = values
        metrics.append(dict(configuration=name,metric=m,pairs=pairs,population=int(assessed),scored=n,
                            score=score,raw_mean=mean,**overlap(values,anchor[m]),source=stamp,
                            raw=digest(raw),binding=binding))
    return rows,metrics


def run(label):
    if task_cpus()!=1 or any(digest(p)!=s for p,s in {**PINS,**src.PINS}.items()):
        raise ValueError("Incorrect environment or source")
    dest = REC/"results"/label
    dest.mkdir()
    coverage = read(COVERAGE)
    d = cli.Dataset("qfo")
    order = proteomes(d,coverage)
    ids = {accession(k):i for k,i in d.ids.items()}
    if len(ids)!=d.n:
        raise ValueError("Overlapping identifiers")
    by_species,values,anchor,clock = [],[],{},{}
    for name,key,source,n,scores in sources():
        print(name,n,flush=True)
        with timed(clock,name):
            counts,metric = audit(d,name,key,n,source,scores,coverage,order,ids,anchor)
            by_species.extend(counts)
            values.extend(metric)
    if len(clock)!=10:
        raise ValueError("Incomplete roster")
    table(dest/"species.tsv",by_species)
    table(dest/"scores.tsv",values)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],driver=digest(__file__),
          clock=clock,reader=digest(cli.__file__),sources={p.name:s for p,s in PINS.items()},
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
