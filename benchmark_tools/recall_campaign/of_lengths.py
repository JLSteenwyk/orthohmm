"""R1047. Localize unequal OrthoFinder species-tree bytes without re-running inference."""
from collections import Counter
from hashlib import sha256
import json
from math import isfinite
import os
import sys

from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser

from audit_space import reserve
from common import HERE, REC, digest, task_cpus, write
from panel import rows
from report import table


def mark(items):
    return sha256(json.dumps(sorted(items),separators=(",",":")).encode()).hexdigest()


def fasta(path, aligned):
    with path.open() as stream:
        records = sorted(SimpleFastaParser(stream))
    if (not records or len({k for k,_ in records})!=len(records)
            or any(not k or not s for k,s in records)
            or (aligned and len({len(s) for _,s in records})!=1)):
        raise ValueError("Unexpected family records: "+str(path))
    return records


def families(folder, aligned):
    result = {}
    for path in folder.glob("OG*.fa"):
        seq = fasta(path,aligned)
        result[path.name] = (mark(seq),mark((name,s.replace("-","")) for name,s in seq))
    if not result:
        raise ValueError("No family records")
    return result


def compare(base, current):
    a,b = set(base),set(current)
    return dict(files=len(b),canonical_sha256=mark(current.items()),missing=len(a-b),new=len(b-a),
                unequal=sum(base[k][0]!=current[k][0] for k in a&b),
                unequal_ungapped=sum(base[k][1]!=current[k][1] for k in a&b))


def edges(path):
    tree = Phylo.read(path,"newick")
    names = [n.name for n in tree.get_terminals()]
    values = {}
    for node in tree.find_clades():
        if node is tree.root:
            continue
        split = tuple(sorted(n.name for n in node.get_terminals()))
        length = node.branch_length
        if split in values or length is None or not isfinite(length):
            raise ValueError("Unscored or ambiguous branch")
        values[split] = length
    if len(set(names))!=4 or len(values)!=6:
        raise ValueError("Expected four leaves in a rooted binary tree")
    return values


def sites(path):
    data = fasta(path,True)
    if [r[0] for r in data]!=list("0123"):
        raise ValueError("Expected all four species")
    return data,Counter(zip(*(s.encode("ascii") for k,s in data)))


def analyze():
    products = {r["run"]:r for r in rows(HERE/"R1010_scientific.tsv")}
    configs = [r for r in rows(HERE/"R1009_records.tsv") if r["configuration"]=="OrthoFinder-Phy"]
    if [r["block"] for r in configs]!=list("ABCD"):
        raise ValueError("Incomplete timing inputs")
    inputs, branches, checks = [],[],[]
    reference = {}
    for r in configs:
        run = r["run"]
        proof = products[run]
        folder = REC/"production"/run
        root, = (folder/"out").glob("Results_*")
        work = root/"WorkingDirectory"
        species = root/"Species_Tree/SpeciesTree_rooted.txt"
        if (r["job"]!=proof["job"] or digest(folder/"direct.json")!=r["receipt"]
                or digest(species)!=proof["tree"]):
            raise ValueError("Changed product")
        base = dict(run_id=run,block=r["block"],source_job=r["job"])
        tree = edges(species)
        if not inputs:
            names = sorted(tree)
            initial = digest(work/"SpeciesIDs.txt")
        if sorted(tree)!=names or digest(work/"SpeciesIDs.txt")!=initial:
            raise ValueError("Species or rooted clades differ")
        branches.extend(dict(**base,branch=i,descendants=len(k),length=tree[k])
                        for i,k in enumerate(names,1))
        alignment = work/"Alignments_ids/SpeciesTreeAlignment.fa"
        data, counts = sites(alignment)
        if not inputs:
            first = counts
        inputs.append(dict(**base,species_ids=initial,tree=proof["tree"],alignment=digest(alignment),
                           columns=sum(counts.values()),patterns=mark(counts.items()),
                           removed=sum((first-counts).values()),added=sum((counts-first).values()),
                           unaligned=mark((k,s.replace("-","")) for k,s in data)))
        for group in ("Sequences_ids","Alignments_ids"):
            values = families(work/group,group=="Alignments_ids")
            checks.append(dict(**base,stage=group,**compare(reference.setdefault(group,values),values)))
        print(run,len(tree),sum(counts.values()),flush=True)
    return dict(species=inputs,branches=branches,families=checks)


def run(label):
    if task_cpus()!=1 or label!="R1047-all":
        raise ValueError("Readback only")
    out,_,space = reserve(label)
    for k,v in analyze().items():
        table(out/(k+".tsv"),v)
    write(out/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          dataset="all",storage=space,files={p.name:digest(p) for p in out.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
