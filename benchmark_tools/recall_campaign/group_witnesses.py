"""R870: check every conflict against archived official QfO labels and each charged edge."""
from collections import Counter, defaultdict
import gzip
from itertools import combinations
import os
import shutil
import sys

from common import REC, HERE, SPEED, digest, read, task_cpus, write
import direct_qfo as direct
from panel import rows
from raw_score import Study
from raw_sources import roots
from raw_universe import official_vgnc, official_trees
from report import table
from standalone_check import stamp
from validation_register import records


def roots_by_gene(edges):
    parent = {}
    def root(k):
        while parent[k]!=k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k
    for a,b in sorted(edges):
        parent.setdefault(a,a)
        parent.setdefault(b,b)
        left,right = root(a),root(b)
        if left!=right:
            parent[right] = left
    return {k:root(k) for k in parent}


def within_groups(panel,genes):
    buckets,taxa = defaultdict(list),defaultdict(set)
    for p,q in genes.items():
        buckets[q].append(p)
    for p,k in panel.labels.items():
        taxa[k].add(panel.sp[p])
    for group in buckets.values():
        for x,y in combinations(sorted(group),2):
            a,b = panel.labels[x],panel.labels[y]
            u,v = panel.sp[x],panel.sp[y]
            if a!=b and u!=v and u in taxa[b] and v in taxa[a]:
                yield x,y


def verify(yes,no,proof,a,b):
    if a<=0 or b<=0:
        raise ValueError("Nonpositive limit")
    p,n = Counter(),Counter()
    for x,y,v,mass in proof:
        if (x,y) not in no or mass<=0 or v<0 or v in (x,y):
            raise ValueError("Invalid witness or negative")
        n[x,y] += mass
        for edge in ([(x,y)] if v==0 else [tuple(sorted((x,v))),tuple(sorted((y,v)))]):
            if edge not in yes:
                raise ValueError("Invalid path")
            p[edge] += mass
    used_a,used_b = max(p.values(),default=0),max(n.values(),default=0)
    if used_a>a or used_b>b:
        raise ValueError("Excess capacity")
    return dict(used_fn=used_a,used_fp=used_b,total=sum(n.values()),
                marked_fn=len(p),marked_fp=len(n),witnesses=len(proof))


def original(study,base):
    mapping = direct.mapping(base)
    for endpoint in ("VGNC","SwissTrees","TreeFam-A"):
        where = SPEED/"qcan23-98155/qfo_scoring/results"/endpoint
        file, = where.glob("*raw.txt.gz")
        before = digest(file)
        with gzip.open(file,"rt") as handle:
            labels = (official_vgnc(handle,mapping,study.labels) if endpoint=="VGNC" else
                      official_trees(handle,mapping))
        for unit,marks in labels.items():
            ref, = records("R828_labels",endpoint=endpoint,unit=unit)
            if ref["source"]!=before or ref["identities"]!=stamp(sorted((*k,v) for k,v in marks.items())):
                raise ValueError("Changed scoring population")
            yes = {p for p,g in marks.items() if g and study.sp[p[0]]!=study.sp[p[1]]}
            groups = roots_by_gene(yes)
            no = (set(within_groups(study,groups)) if endpoint=="VGNC" else
                  {p for p,g in marks.items() if not g and study.sp[p[0]]!=study.sp[p[1]]})
            required = {(u,v) for u,v in no if u in groups and groups[u]==groups.get(v)}
            info, = records("R867_units",endpoint=endpoint,unit=unit)
            conflict = {groups[x] for x,_ in required}
            expected = dict(positive=sum(marks.values()), cross=len(yes),within=sum(marks.values())-len(yes),
                            proteins=len(groups),components=len(set(groups.values())),
                            forced_negative=len(required),conflicted_components=len(conflict),
                            implicated=sum(groups[x] in conflict for x,_ in yes),overlap=len(yes & no),
                            pos_signature=stamp(sorted(yes)),forced_signature=stamp(sorted(required)))
            if any(info[k]!=str(v) for k,v in expected.items()):
                raise ValueError("Closure verification failed")
            yield endpoint,unit,yes,required


def run(label):
    from common import frozen
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    folder = REC/"results"/label
    folder.mkdir()
    src = REC/"results/R867-qfo"
    rec, = records("R867_jobs")
    meta = read(src/"verified.json")
    if (digest(src/"verified.json")!=rec["sha256"] or meta["protocol"]!=digest(HERE/"GROUP_CONSTRAINTS.md")
            or any(digest(src/k)!=v for k,v in meta["files"].items())):
        raise ValueError("Different proof inputs")
    cert = defaultdict(list)
    for r in rows(src/"private.tsv"):
        key = r["endpoint"],r["unit"],r["fn_cost"],r["fp_cost"]
        cert[key].append(tuple(int(r[k]) for k in ("x","y","v","weight")))
    folder_ref = roots()["qfo"]
    study = Study("qfo",frozen("qfo","seq")/"input",folder_ref)
    if study.input_sha!=meta["inputs"] or stamp(study.manifest)!=meta["reference"]:
        raise ValueError("Different species mapping")
    checked = []
    for endpoint,unit,yes,no in original(study.qfo,folder_ref):
        for r in records("R867_profiles",endpoint=endpoint,unit=unit):
            a,b = r["fn_cost"],r["fp_cost"]
            edges = cert.pop((endpoint,unit,a,b),[])
            row = verify(yes,no,edges,int(a),int(b))
            if (row["total"]!=int(r["total"]) or stamp(edges)!=r["certificate"]
                    or len(edges)!=int(r["witnesses"])):
                raise ValueError("Incorrect capacity count")
            checked.append(dict(endpoint=endpoint,unit=unit,fn_cost=a,fp_cost=b,
                                certificate=r["certificate"],**row))
    if cert or len(checked)!=260:
        raise ValueError("Unverified profiles")
    print(len(checked),sum(r["witnesses"] for r in checked))
    table(folder/"verified.tsv",checked)
    write(folder/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],
          driver=digest(__file__),inputs=rec["sha256"],files={"verified.tsv":digest(folder/"verified.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
