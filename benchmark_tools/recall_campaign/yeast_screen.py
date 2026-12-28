"""R1013. Repeat the fixed diagnostic screen using the actual development inputs."""
from collections import defaultdict
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys

from Bio.SeqIO.FastaIO import SimpleFastaParser

from benchmark_tools.audit_ygob_overlap import fingerprint
from benchmark_tools import screen_ygob_homology as screen
from common import HERE, REC, digest, frozen, read, task_cpus, timed, write
import raw_sources
from report import table
import standalone_check as cli


OLD = HERE.parent/"results/ygob_homology_screen_20260916.json"
DRIVER = HERE.parent/"screen_ygob_homology.py"
INPUTS = {"qfo_2020":"qfo","orthobench":"ob","three_kingdoms":"three"}
CHANGE = ("qfo_2020","UP000008143_8364.fasta",
          "924f7d0ab9f197d8e1108394ae82d8c947c08172890f6ddf91d17513711ad6e3",
          "72c13750f727da24cacca375a87ff4a8214b5d2046eeb632a4f8c129b5b0452c")
PINS = {OLD:"c142f6ecba369c8192eea131de0827eafabd498399ad25c80b7136b33d34a74f",
        DRIVER:"a2db3109432b8a9a6d957244222d8826d46bbef02b9e5e63f56eec977fbe381e",
        HERE/"YEAST_EXPOSURE.md":"45bc7f8bcd31c720311cbcf18878ed2130798e1f5d0f9803cd0ab465257f29b0",
        HERE/"R696_inputs.tsv":"31e52671c16ac37af5d9044769dbe12e7dd3c1cb0e2e870dbd8dd8f2428b2f4c",
        HERE/"R696_products.tsv":"9e25c64a6d87a05b6b83cc7b739d34e5b7e7ad0385324d24a3f780462ebb2591"}


def supplied(items):
    out = {}
    for r in items:
        file = Path(r["path"])
        if file.name in out or digest(file)!=r["sha256"]:
            raise ValueError("Repeated or changed input: "+file.name)
        out[file.name] = r["sha256"]
    return out


def compare(old,new):
    if old.keys()!=new.keys() or any(old[k].keys()!=new[k].keys() for k in old):
        raise ValueError("File set differs")
    differences = [(k,f,h,new[k][f]) for k in old for f,h in old[k].items() if new[k][f]!=h]
    if differences!=[CHANGE]:
        raise ValueError("Not the one recorded QfO correction")


def audit():
    if any(digest(path)!=sha for path,sha in PINS.items()):
        raise ValueError("Changed protocol or screen")
    history = read(OLD)
    old = history["provenance"]
    supplied([history["hits"],history["target_mapping"],old["diamond_binary"],old["manifest"]])
    if (old["source"]["sha256"]!=digest(DRIVER) or
            old["target_counts"]!=[976504,251378,443217] or history["status"]!="complete"):
        raise ValueError("Not the earlier diagnostic")
    ref = raw_sources.roots()["ygob"]
    config = read(ref/"manifest.json")
    names,info = cli.reference("ygob","seq","control")
    if (digest(ref/"manifest.json")!=old["manifest"]["sha256"] or supplied(config["inputs"])!=names
            or cli.inputs(frozen("ygob","seq")/"input",names)!=info["input_sha"]):
        raise ValueError("Incorrect yeast inventory")
    before = {k:supplied(v) for k,v in old["development_inputs"].items()}
    manifests = {}
    for label,ds in INPUTS.items():
        m,known = cli.reference(ds,"seq","control")
        if cli.inputs(frozen(ds,"seq")/"input",m)!=known["input_sha"]:
            raise ValueError("Incomplete development panel")
        manifests[label] = m
    compare(before,manifests)
    return history,ref,config,manifests


def sequences(path):
    with path.open() as stream:
        for title,seq in SimpleFastaParser(stream):
            if not seq.removesuffix("*"):
                raise ValueError("Empty sequence")
            yield title.split()[0],fingerprint(seq)


def exact(queries,development,owners):
    index = defaultdict(set)
    for gene,sha in queries.items():
        index[sha].add(gene)
    observed = {}
    totals = []
    for key,targets in development.items():
        matches = set()
        n = matching = 0
        for _,sha in targets:
            n += 1
            if sha in index:
                matches.update(index[sha])
                matching += 1
        observed[key] = matches
        totals.append((key,n,matching))
    groups = list(observed.values())
    union = set().union(*groups)
    totals.append(("union",sum(n for _,n,_ in totals),sum(t for _,_,t in totals)))
    results = []
    for key,n,matching in totals:
        genes = observed[key] if key!="union" else union
        include = genes & owners.keys()
        results.append(dict(panel=key,targets=n,matching_targets=matching,queries=len(genes),
                            distinct=len({queries[g] for g in genes}),labeled=len(include),
                            unlabeled=len(genes)-len(include),pillars=len({owners[g] for g in include})))
    return results,{k:sorted(v) for k,v in observed.items()}


def transition(unit,old,new,domain):
    if not (old|new)<=domain:
        raise ValueError("Unregistered "+unit)
    return dict(unit=unit,total=len(domain),before=len(old),after=len(new),both=len(old&new),
                gained=len(new-old),lost=len(old-new),neither=len(domain-(old|new)))


def scan(report,owners):
    with Path(report["hits"]["path"]).open() as stream:
        queries = {r[0] for r in csv.reader(stream,delimiter="\t")}
    pillars = {owners[g] for g in queries if g in owners}
    if (len(queries)!=report["matching_query_proteins"] or
            sorted(pillars)!=report["reference_pillars_with_hit_ids"]):
        raise ValueError("Wrong positive stratum")
    return queries,pillars


def run(name):
    n = task_cpus()
    if n!=2 or name!="R1013-ygob" or shutil.disk_usage(REC).free<210*2**30:
        raise ValueError("Resource or task mismatch")
    out = REC/"results"/name
    out.mkdir()
    folder = out/"screen"
    clock = {}
    with timed(clock,"verify"):
        history,ref,config,manifests = audit()
        pillars = read(Path(config["reference"]["path"]))
        owners = {g:p for p,part in pillars.items() for g in part}
        records = [pair for item in config["inputs"] for pair in sequences(Path(item["path"]))]
        queries = dict(records)
        if (len(queries)!=83404 or len(records)!=len(queries) or len(owners)!=83391 or
                sum(map(len,pillars.values()))!=len(owners) or len(pillars)!=10250 or
                not owners.keys()<=queries.keys()):
            raise ValueError("Wrong YGOB panel")
    with timed(clock,"exact"):
        def targets(k):
            for f in sorted(manifests[k]):
                yield from sequences(frozen(INPUTS[k],"seq")/"input"/f)
        counts,matches = exact(queries,{k:targets(k) for k in INPUTS},owners)
        if [r["targets"] for r in counts]!=[984137,251378,443217,1678732]:
            raise ValueError("Incorrect development sizes")
        table(out/"exact.tsv",counts)
        write(out/"matched.json",matches)
    with timed(clock,"diagnostic"):
        cmd = [sys.executable,"-B",str(DRIVER),"--prepared",str(ref)]
        for k,ds in INPUTS.items():
            cmd.extend(["--development",k+"="+str(frozen(ds,"seq")/"input")])
        binary = history["provenance"]["diamond_binary"]["path"]
        cmd.extend(["--output",str(folder),"--diamond",binary,"--threads",str(n)])
        subprocess.run(cmd,cwd=out,check=True)
    with timed(clock,"readback"):
        current = read(folder/"summary.json")
        p = current["provenance"]
        if (current["status"]!="complete" or p["source"]["sha256"]!=digest(DRIVER) or
                p["diamond_binary"]["sha256"]!=history["provenance"]["diamond_binary"]["sha256"] or
                p["target_counts"]!=[r["targets"] for r in counts[:-1]] or
                {k:supplied(v) for k,v in p["development_inputs"].items()}!=manifests or
                p["commands"][1]!=screen.search_command(binary,folder/"queries.fasta",folder/"development",
                                                         folder/"hits.tsv",n)):
            raise ValueError("Unmatched screen")
        supplied([current["hits"],current["target_mapping"]])
        before,after = [scan(v,owners) for v in (history,current)]
        changes = [transition(k,a,b,set(domain)) for k,a,b,domain in zip(
            ("gene","pillar"),before,after,(queries,pillars),strict=True)]
        table(out/"changes.tsv",changes)
        evidence = {str(f.relative_to(out)):digest(f) for f in sorted(out.rglob("*")) if f.is_file()}
    write(out/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          clock=clock,protocol={p.name:h for p,h in PINS.items()},files=evidence))


if __name__=="__main__":
    run(sys.argv[1])
