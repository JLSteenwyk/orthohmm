"""R686. Source attribution including pinned, local JSON children of R682 records."""
from collections import defaultdict,Counter
import os
import re
import sys
from pathlib import Path

from common import HERE,REC,digest,read,write
from panel import rows
from report import table


def labels(value,prefix=""):
    if isinstance(value,dict):
        for k,v in value.items():
            yield from labels(v,prefix+"."+k)
    elif isinstance(value,str) and re.fullmatch("[0-9a-f]{64}",value):
        yield prefix,value


def children(base,doc):
    yield from labels(doc,"root")
    for key,sha in doc.get("files",{}).items():
        # Only top-level JSON metadata; do not traverse arbitrary recorded paths.
        if not isinstance(sha,str) or Path(key).name!=key or key not in (
                "inputs.json","checks.json","manifest.json","method.json","replay.json",
                "binding.json","prepared.json","records.json","trees.json","pillars.json"):
            continue
        f = base/key
        if f.stat().st_size>5000000:
            continue
        if digest(f)!=sha:
            raise ValueError(("Changed child",base.name,key))
        yield from labels(read(f),key)


def parent(run,registry):
    key = run.split("-")[0]
    for length in range(len(key),3,-1):
        if key[:length] in registry:
            return key[:length]
    raise ValueError(("Missing experimental parent",key))


def attribution(row,versions,reg,reruns):
    root = REC/"results"/row["run"]
    path = root/"verified.json"
    if digest(path)!=row["receipt"]:
        raise ValueError("Changed result receipt")
    tag = parent(row["run"],reg)
    driver = row["wrapper"]
    if driver=="NA":
        if tag not in ("R507","R508","R509") or reg[tag]!={"synteny_run.py"}:
            raise ValueError("Missing wrapper name")
        driver = "synteny_run.py"
    if row["classification"]=="exact":
        return tag,driver,"top_level",row["sha256"],row["committed_version"]
    matched = set()
    for k,v in children(root,read(path)):
        if v in versions[driver]:
            matched.add(v)
    if len(matched)>1:
        raise ValueError("Multiple wrapper hashes")
    if matched:
        val, = matched
        return tag,driver,"nested",val,",".join(sorted(versions[driver][val]))
    if row["run"] in reruns:
        kind = "reproduced_as_"+reruns[row["run"]]
    elif tag in ("R644","R644b"):
        kind = "failed_not_used"
    elif row["research_matches"]!="NA":
        kind = "other_source_only"
    else:
        kind = "no_identified_digest"
    return tag,driver,kind,None,None


def run(label):
    reg = defaultdict(set)
    for r in rows(HERE/"R681b_registry.tsv"):
        reg[r["id"]].add(r["script"])
    versions = defaultdict(lambda:defaultdict(set))
    for r in rows(HERE/"R681b_scripts.tsv"):
        versions[r["file"]][r["sha256"]].add(r["revision"])
    reruns = {r["prior"]+"-"+r["study"]:r["replay"] for r in rows(HERE/"R685_replication.tsv")}
    summary,extra = [],[]
    counts = Counter()
    for r in rows(HERE/"R682_drivers.tsv"):
        tag,driver,kind,h,rev = attribution(r,versions,reg,reruns)
        counts[tag,driver,kind]+=1
        if kind!="top_level":
            extra.append(dict(run=r["run"],id=tag,job=r["job"],driver=driver,assignment=kind,
                              recorded=h,script_version=rev))
    for (tag,driver,kind),n in sorted(counts.items()):
        summary.append(dict(id=tag,wrapper=driver,as_listed=driver in reg[tag],assignment=kind,receipt_count=n))
    dest = REC/"results"/label
    dest.mkdir()
    table(dest/"coverage.tsv",summary)
    table(dest/"child.tsv",extra)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
        files={k:digest(dest/k) for k in ("coverage.tsv","child.tsv")},
        inputs={k:digest(HERE/k) for k in ("R681b_registry.tsv","R681b_scripts.tsv","R682_drivers.tsv",
                                         "R685_replication.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
