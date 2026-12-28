"""R681. Locate registered experiments and code in first-parent history.

An entry supplies a base plus a working script. A Git snapshot is not an
execution receipt. Keep those facts distinct even when versions coincide.
"""
from collections import defaultdict
import csv
from hashlib import sha256
import io
import os
import re
import subprocess
import sys

from audit_space import reserve
from common import HERE,PIN,digest,task_cpus,write
from report import table


SNAP = "9d045900b646ddb49826abe981c6e3e219914afc"
BASE = PIN["research_parent"]
APP = "f9409c9d112710883f15335dc6853a5f55160ca8"
# Earlier fixed-graph analysis, not a version of the recovery build.
MATCHED = "7f3a9e40dd7e79f842cc2c11fb8b548f9a802806"
PROJECT = HERE.relative_to(HERE.parents[1]).as_posix()
# Explicit script names from RESEARCH_LOG and GNU-time invocation records.
OTHER = {
    "R001":"replay.py", "R311":"terminal_evidence.py","R312":"terminal_screen.py",
    "R316a":"complete_panel.py","R316ar":"complete_panel.py","R316":"complete_transfer.py",
    "R316b":"complete_review.py",
}
SKIPPED = {"not run","not triggered","skip","not needed","ineligible"}


def git(*args,data=None):
    return subprocess.run(["git",*args],check=True,input=data,capture_output=True,cwd=HERE).stdout


def history(first,last):
    commits = git("rev-list","--reverse","--first-parent",first+".."+last).decode().splitlines()
    if not commits or commits[-1]!=last or git("rev-parse",commits[0]+"^").decode().strip()!=first:
        raise ValueError("Expected linear campaign after base")
    return [first,*commits]


def files(revision):
    raw = git("ls-tree","-z","--full-tree",revision+":"+PROJECT)
    d = {}
    for entry in raw.split(b"\0"):
        if not entry:
            continue
        tag,name = entry.decode().split("\t",1)
        mode,kind,blob = tag.split()
        if kind=="blob":
            d[name] = blob
    return d


def contents(blobs):
    unique = sorted(set(blobs))
    answers = io.BytesIO(git("cat-file","--batch",data="".join(b+"\n" for b in unique).encode()))
    for b in unique:
        oid,kind,size = answers.readline().decode().split()
        raw = answers.read(int(size))
        if oid!=b or kind!="blob" or len(raw)!=int(size) or answers.read(1)!=b"\n":
            raise ValueError("Not an unambiguous blob")
        yield b,raw
    if answers.read():
        raise ValueError("Extra git data")


def records(blob):
    data = list(csv.DictReader(io.StringIO(blob.decode()),delimiter="\t"))
    if not data or len({r["id"] for r in data})!=len(data) or any(None in r or None in r.values() for r in data):
        raise ValueError("Missing or duplicate ledger entry")
    return {r["id"]:r for r in data}


def version(ref,choices):
    matching = [h for h in choices if h.startswith(ref)]
    if len(matching)!=1:
        raise ValueError(("Ambiguous revision",ref))
    return matching[0]


def revisions(path,trees):
    out = []
    for j,tree in enumerate(trees):
        if path in tree and (not out or out[-1][1]!=tree[path]):
            out.append((j,tree[path]))
    return out


def registry(trees,commits,applications,store,*,include_protocols=False):
    timelines = defaultdict(list)
    if not trees or "EXPERIMENTS.tsv" not in trees[-1]:
        raise ValueError("Campaign ledger missing from final tree")
    for i,tree in enumerate(trees):
        if "EXPERIMENTS.tsv" not in tree:
            continue
        doc = records(store[tree["EXPERIMENTS.tsv"]])
        for tag,row in doc.items():
            series = timelines[tag]
            if not series or row!=series[-1][1]:
                series.append((i,row))
    if set(doc)!=set(timelines):
        raise ValueError("Removed or renamed entries")
    for tag,row in doc.items():
        start = timelines[tag][0][0]
        end = timelines[tag][-1][0]
        base = version(row["research"][:8],commits)
        pattern = r"[A-Za-z0-9_]+\.(?:py|md)\b" if include_protocols else r"[A-Za-z0-9_]+\.py\b"
        codes = sorted(set(re.findall(pattern,row["research"])))
        if not codes and tag in OTHER:
            codes.append(OTHER[tag])
        application = [version(s,applications) for s in re.findall(r"\b[0-9a-f]{8}\b",row["app"])]
        if not codes and row["decision"] not in SKIPPED and tag not in ("R000","R163"):
            raise ValueError(("No script attribution",tag))
        data = dict(id=tag,decision=row["decision"],declared_base=base,app=row["app"],
                    application_commits=",".join(application) or None,first_record=commits[start],
                    last_record_change=commits[end],editions=len(timelines[tag]))
        for script in codes or [None]:
            versions = revisions(script,trees)
            if not versions:
                if script and row["decision"] not in SKIPPED:
                    raise ValueError(("No code",tag,script))
                yield dict(**data,script=script,source="not launched" if row["decision"] in SKIPPED else "prior or test")
                continue
            i = max(start,versions[0][0])
            if script not in trees[i] or script not in trees[-1]:
                raise ValueError(("Unavailable code",tag,script))
            source = "research log" if tag in OTHER else ("protocol" if script.endswith(".md") else "ledger")
            yield dict(**data,script=script,source=source,
                       introduced=commits[versions[0][0]],entry_with_script=commits[i],
                       entry_blob=trees[i][script],snapshot_blob=trees[-1][script],
                       changed_since_entry=trees[i][script]!=trees[-1][script])


def run(label,snapshot=SNAP,application=APP):
    if task_cpus()!=1:
        raise ValueError("One core inventory")
    dest, _, space = reserve(label)
    commits = history(BASE,snapshot)
    applications = history(PIN["app"],application)
    extended = snapshot!=SNAP
    if extended:
        if SNAP not in commits or APP not in applications:
            raise ValueError("Expected descendants of R681b snapshots")
        git("cat-file","-e",MATCHED+"^{commit}")
        applications.append(MATCHED)
    trees = [{}]+[files(h) for h in commits[1:]]
    bodies = dict(contents(t["EXPERIMENTS.tsv"] for t in trees if "EXPERIMENTS.tsv" in t))
    catalog = list(registry(trees,commits,applications,bodies,include_protocols=extended))
    versions = []
    for k in sorted({k for t in trees for k in t if k.endswith((".py",".c",".h"))}):
        for i,b in revisions(k,trees):
            versions.append(dict(file=k,revision=commits[i],blob=b,latest=trees[-1].get(k)==b))
    checks = {b:sha256(v).hexdigest() for b,v in contents(r["blob"] for r in versions)}
    for r in versions:
        r.update(sha256=checks[r["blob"]])
    assets = []
    for key,blob in sorted(trees[-1].items()):
        if not key.endswith((".tsv",".json")) or not re.match(r"R\d",key):
            continue
        versions_ = revisions(key,trees)
        assets.append(dict(asset=key,initial=commits[versions_[0][0]],latest=commits[versions_[-1][0]],
                           versions=len(versions_),blob=blob))
    stamps = {}
    for f,items in zip(("registry","scripts","assets"),(catalog,versions,assets)):
        table(dest/(f+".tsv"),items)
        stamps[f+".tsv"] = digest(dest/(f+".tsv"))
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],snapshot=snapshot,
        storage=space,ledger=trees[-1]["EXPERIMENTS.tsv"],files=stamps,driver=digest(__file__),application=application))


if __name__=="__main__":
    run(*sys.argv[1:])
