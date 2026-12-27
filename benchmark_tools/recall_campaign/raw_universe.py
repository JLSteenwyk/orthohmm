"""R828. Compare raw reference identities against previous official mapping without rescoring."""
from collections import defaultdict
import csv
import gzip
import os
import shutil
import sys

from common import HERE, REC, SPEED, digest, read, task_cpus, write
import direct_qfo as direct
from raw_score import references
from raw_sources import roots
from report import table
from standalone_check import stamp


def official_trees(stream,mapping):
    if not next(stream).startswith("# Dataset<tab>Protein ID 1<tab>Protein ID 2<tab>Correctness"):
        raise ValueError("Wrong schema")
    observed = defaultdict(dict)
    for family,a,b,label in csv.reader(stream,delimiter="\t"):
        x,y = sorted((mapping[a],mapping[b]))
        if x==y or (x,y) in observed[family] or label not in ("TP","FN","FP","TN"):
            raise ValueError("Invalid relationship identity")
        observed[family][x,y] = label in ("TP","FN")
    return dict(observed)


def official_vgnc(stream,mapping,labels):
    positives,other = set(),set()
    for a,b,tag,la,lb,sa,sb in csv.reader(stream,delimiter="\t"):
        x,y = mapping[a],mapping[b]
        pair = tuple(sorted((x,y)))
        if (labels[x]!=la or labels[y]!=lb or x==y or tag not in ("TP","FN","FP")
                or pair in positives or pair in other):
            raise ValueError("Different VGNC labels or duplicate pair")
        (other if tag=="FP" else positives).add(pair)
    return {"VGNC":dict.fromkeys(positives,True)}


def compare(endpoint,source,observed):
    if not source or source!=observed:
        raise ValueError("Different relation set: "+endpoint)
    for name,truth in sorted(source.items()):
        n = sum(truth.values())
        yield dict(endpoint=endpoint,unit=name,positive=n,negative=len(truth)-n if endpoint!="VGNC" else None,
                   identities=stamp(sorted((a,b,v) for (a,b),v in truth.items())))


def run(label):
    if task_cpus()!=1 or not label.endswith("-qfo") or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Wrong resources")
    dest = REC/"results"/label
    dest.mkdir()
    root = roots()["qfo"]
    current = references("qfo",root)
    origin = REC/"results/R002-qfo/verified.json"
    saved = read(origin)["references"]
    base = SPEED/"qcan23-98155/qfo_scoring/results"
    truth,labels,trees = direct.read_reference(root)
    mapping = direct.mapping(root)
    results = []
    for end in ("VGNC",*direct.ENDS):
        raw, = (base/end).glob("*raw.txt.gz")
        old = saved[end]
        if (digest(raw)!=old[raw.name] or any(current[f]!=h for f,h in old.items() if f!=raw.name)):
            raise ValueError("Changed R002 evidence")
        with gzip.open(raw,"rt") as f:
            if end=="VGNC":
                new = {"VGNC":dict.fromkeys(truth,True)}
                previous = official_vgnc(f,mapping,labels)
            else:
                new = trees[end]
                previous = official_trees(f,mapping)
        results.extend(dict(**r,source=old[raw.name]) for r in compare(end,new,previous))
    table(dest/"labels.tsv",results)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          sources=digest(HERE/"R826_sources.tsv"),original=digest(origin),reader=digest(direct.__file__),
          files={"labels.tsv":digest(dest/"labels.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
