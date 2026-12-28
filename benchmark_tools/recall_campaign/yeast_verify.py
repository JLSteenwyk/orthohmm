"""R1014. Check both similarity screens and the corrected exact-match sets."""
from collections import Counter, defaultdict
import csv
from itertools import product
from math import comb, isfinite
import os
from pathlib import Path
import re
import shutil
import sys

from common import HERE, REC, digest, read, task_cpus, timed, write
from panel import rows
from report import table
from validation_register import records
import yeast_screen as src


def stream(path):
    # Byte-by-byte sequence equality, without the fingerprint function or SeqIO.
    name,buf = None,bytearray()
    with path.open("rb") as f:
        for line in f:
            if line.startswith(b">"):
                if name is not None:
                    if not buf:
                        raise ValueError("Empty record")
                    yield name,bytes(buf)
                fields = line[1:].split()
                if not fields:
                    raise ValueError("Empty sequence name")
                name,buf = fields[0].decode("ascii"),bytearray()
            elif line.strip():
                if name is None:
                    raise ValueError("Missing header")
                buf.extend(b"".join(line.split()))
    if not name or not buf:
        raise ValueError("Incomplete FASTA")
    yield name,bytes(buf)


def protein(raw):
    if raw.endswith(b"*"):
        raw = raw[:-1]
    if not raw:
        raise ValueError("Empty protein")
    return raw.upper()


def load_yeast(screen):
    cfg = screen["provenance"]["manifest"]
    path = Path(cfg["path"])
    if digest(path)!=cfg["sha256"]:
        raise ValueError("Changed preparation")
    manifest = read(path)
    ref, = records("R826_sources",study="ygob")
    data = path.parent/ref["source"]
    if digest(data)!=ref["sha256"] or digest(data)!=manifest["reference"]["sha256"]:
        raise ValueError("Yeast reference does not match")
    pillars = read(data)
    owner = {g:k for k,family in pillars.items() for g in family}
    if (len(owner)!=sum(map(len,pillars.values())) or len(pillars)!=10250 or
            any(not family for family in pillars.values())):
        raise ValueError("Invalid reference")
    original = {r["filename"]:r["sha256"] for r in records("R696_inputs",dataset="ygob")}
    queries,genes,taxon = [],{},{}
    for entry in manifest["inputs"]:
        fasta = Path(entry["path"])
        if original.pop(fasta.name)!=digest(fasta) or entry["sha256"]!=digest(fasta):
            raise ValueError("Different species or content")
        for name,seq in stream(fasta):
            queries.append((name,seq))
            genes[name] = protein(seq)
            taxon[name] = fasta.stem
    if (original or len(genes)!=len(queries) or len(genes)!=83404 or len(owner)!=83391
            or not owner.keys()<=genes.keys()):
        raise ValueError("Missing genes")
    return queries,genes,taxon,pillars,owner


def parse_hits(path,genes,labels,counts):
    observed = {}
    totals = Counter()
    with path.open() as f:
        for row in csv.reader(f,delimiter="\t"):
            if len(row)!=7:
                raise ValueError("Missing hit field")
            q,t = row[:2]
            values = list(map(float,row[2:]))
            identity,qcov,tcov,e,bits = values
            if (q not in genes or q in observed or not all(map(isfinite,values))
                    or not 30<=identity<=100 or not 50<=qcov<=100 or not 50<=tcov<=100
                    or not 0<=e<=.00001 or bits<0):
                raise ValueError("Bad screen hit")
            code = re.fullmatch(r"D(0|[1-9]\d*)G([1-9]\d*)",t)
            if not code or int(code[1])>=len(counts) or int(code[2])>counts[int(code[1])]:
                raise ValueError("Target out of range")
            totals[labels[int(code[1])]] += 1
            observed[q] = t
    return observed,dict(totals)


def files(sources,current):
    groups = (("qfo_2020","qfo"),("orthobench","ob"),("three_kingdoms","three"))
    if set(sources)!={k for k,d in groups}:
        raise ValueError("Incorrect source list")
    for i,(k,ds) in enumerate(groups):
        inventory = {r["filename"]:r["sha256"] for r in records("R696_inputs",dataset=ds)}
        if i==0 and not current:
            inventory[src.CHANGE[1]] = src.CHANGE[2]
        for r in sources[k]:
            path = Path(r["path"])
            if inventory.pop(path.name)!=r["sha256"] or digest(path)!=r["sha256"]:
                raise ValueError("Different target")
            yield i,k,path
        if inventory:
            raise ValueError("Missing target proteome")


def mapping(inputs,sizes,location,genes,hit_ids):
    target = stream(location/"development.fasta")
    lookup = defaultdict(list)
    for g,seq in genes.items():
        lookup[seq].append(g)
    want = set(hit_ids)
    found,counts,matched = defaultdict(set),Counter(),Counter()
    n = [0]*len(sizes)
    with (location/"target_ids.tsv").open() as stream_in:
        names = csv.reader(stream_in,delimiter="\t")
        if next(names)!=["screen_id","dataset","file","original_id"]:
            raise ValueError("Unexpected target columns")
        for i,k,path in inputs:
            for key,raw in stream(path):
                seq = protein(raw)
                n[i] += 1
                tag = f"D{i}G{n[i]}"
                if next(names,None)!=[tag,k,path.name,key] or next(target,None)!=(tag,seq):
                    raise ValueError(("Different target or encoding",k,tag))
                counts[k]+=1
                want.discard(tag)
                if seq in lookup:
                    found[k].update(lookup[seq])
                    matched[k]+=1
        if next(names,None) or next(target,None) or n!=sizes or want:
            raise ValueError("Incomplete target readback")
    return {k:found[k] for k in counts},counts,matched


def confirm(label,history,yeast):
    queries,genes,taxon,pillars,owner = yeast
    current = label=="corrected"
    p = history["provenance"]
    root = Path(history["hits"]["path"]).parent
    counts = p["target_counts"]
    labels = ["qfo_2020","orthobench","three_kingdoms"]
    if (counts!=[984137 if current else 976504,251378,443217] or
            not all(digest(root/f)==history[key]["sha256"] for f,key in
                    (("hits.tsv","hits"),("target_ids.tsv","target_mapping"))) or
            list(stream(root/"queries.fasta"))!=queries or
            p["diamond_version"]!="diamond version 2.1.11" or
            p["commands"][1][10:]!=["--very-sensitive","--evalue","1e-5","--id","30",
                "--query-cover","50","--subject-cover","50","--max-target-seqs","1","--max-hsps","1",
                "--outfmt","6","qseqid","sseqid","pident","qcovhsp","scovhsp","evalue","bitscore"]):
        raise ValueError("Noncomparable overlap screen")
    hits,best = parse_hits(root/"hits.tsv",genes,labels,counts)
    positive = {owner[g] for g in hits if g in owner}
    group = Counter(taxon[g] for g in hits)
    if (sorted(positive)!=history["reference_pillars_with_hit_ids"] or
            len(positive)!=history["reference_pillars_with_hit"] or len(hits)!=history["matching_query_proteins"]
            or history["query_proteins"]!=len(genes) or len(pillars)!=history["reference_pillars"]
            or best!=history["best_hit_dataset_counts"] or set(history["by_species"])!=set(taxon.values())
            or any(r["with_hit"]!=group[k] or r["proteins"]!=n for k,n in Counter(taxon.values()).items()
                   for r in [history["by_species"][k]])):
        raise ValueError("Stratum summary differs")
    exact,n,targets = mapping(files(p["development_inputs"],current),counts,root,genes,hits.values())
    union = set().union(*exact.values())
    inventory = []
    for k,subset in [*exact.items(),("union",union)]:
        ids = subset & owner.keys()
        inventory.append(dict(panel=k,targets=sum(counts) if k=="union" else n[k],
            matching_targets=sum(targets.values()) if k=="union" else targets[k],
            queries=len(subset),distinct=len({genes[g] for g in subset}),labeled=len(ids),
            unlabeled=len(subset)-len(ids),pillars=len({owner[g] for g in ids})))
    checks = dict(release=label,targets=sum(counts),genes=len(genes),queries=len(hits),positive=len(positive),
                  matched=len(union),hits=digest(root/"hits.tsv"),mapping=digest(root/"target_ids.tsv"),
                  query_sha=digest(root/"queries.fasta"),db_input=digest(root/"development.fasta"))
    return checks,inventory,exact,set(hits),positive


def scopes(pillars,genes,exact,first,last):
    sets = defaultdict(Counter)
    reverse = {g:k for k,values in pillars.items() for g in values}
    for g in genes:
        sets["gene",int(g in exact),int(g in first),int(g in last)]["labeled" if g in reverse else "unlabeled"]+=1
    for k,family in pillars.items():
        vals = [int(not s.isdisjoint(family)) for s in (exact,first,last)]
        counter = sets[("pillar",*vals)]
        counter["labeled"] += len(family)
        counter["pillars"] += 1
        counter["truth"] += comb(len(family),2)
    for unit,a,b,c in product(("gene","pillar"),(0,1),(0,1),(0,1)):
        group = sets[unit,a,b,c]
        yield dict(unit=unit,exact=a,historical=b,corrected=c,
                   **{k:group[k] for k in ("pillars","labeled","unlabeled","truth")})


def checked(name,expected):
    folder = REC/"results"/name
    proof = read(folder/"verified.json")
    if (proof["dataset"]!="ygob" or proof["script"]!=digest(expected)
            or not proof["files"] or any(digest(folder/file)!=h for file,h in proof["files"].items())):
        raise ValueError("Unverified input: "+name)
    return folder


def run(name):
    if task_cpus()!=1 or name!="R1014-ygob" or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Resources")
    dest = REC/"results"/name
    dest.mkdir()
    times = {}
    with timed(times,"bind"):
        root = checked("R1013-ygob",src.__file__)
        if digest(src.OLD)!=src.PINS[src.OLD]:
            raise ValueError("Changed historical summary")
        historical = read(src.OLD)
        corrected = read(root/"screen/summary.json")
        yeast = load_yeast(historical)
    with timed(times,"old"):
        left,_,_,a,b = confirm("historical",historical,yeast)
    with timed(times,"current"):
        right,verified,per_source,c,d = confirm("corrected",corrected,yeast)
        exact = set().union(*per_source.values())
        expected = list(rows(root/"exact.tsv"))
        if (left["query_sha"]!=right["query_sha"] or len(expected)!=4 or
                {k:sorted(v) for k,v in per_source.items()}!=read(root/"matched.json") or
                any({k:str(v) for k,v in x.items()}!=y for x,y in zip(verified,expected,strict=True))):
            raise ValueError("Overlap counts or query sequence")
        for r,u,v in zip(rows(root/"changes.tsv"),(a,b),(c,d),strict=True):
            if (len(u-v)!=int(r["lost"]) or len(v-u)!=int(r["gained"]) or len(v&u)!=int(r["both"])):
                raise ValueError("Screen changes")
        table(dest/"checks.tsv",[left,right])
        table(dest/"classes.tsv",list(scopes(yeast[3],yeast[1],exact,a,c)))
        write(dest/"sets.json",dict(exact=sorted(exact),positive=sorted(d)))
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          prior=digest(root/"verified.json"),clock=times,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
