"""R781. Reversible, one-factor changes to the packaging of evaluated simulations."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path

import simulate_check as sim
import synthetic_pairs as pairs


KINDS = ("matched","one","reverse","genes","taxa")
PROTOCOL = "REPRESENTATION_PROTOCOL.md"


def token(kind,key):
    prefix = {"taxon":"S","gene":"G"}[kind]
    return prefix+sha256(f"R780:{kind}:{key}".encode()).hexdigest()[:16]


def encode(records):
    return "".join(f">{key}\n{seq}\n" for key,seq in records).encode("ascii")


def load(path):
    from Bio.SeqIO.FastaIO import SimpleFastaParser
    data = {}
    observed = set()
    for file in sorted(path.iterdir()):
        if file.suffix!=".fasta":
            raise ValueError("Not a simulated input")
        with file.open(encoding="ascii") as handle:
            records = list(SimpleFastaParser(handle))
        if not records or encode(records)!=file.read_bytes():
            raise ValueError("Not two lines per record")
        for key,seq in records:
            if not key or not seq or key in observed or key.split()!=[key]:
                raise ValueError("Missing or ambiguous identifier")
            observed.add(key)
        data[file.stem] = records
    if not data:
        raise ValueError("Empty simulation input")
    return data


def footprint(path):
    return sim.canonical(sorted((p.name,sim.digest(p)) for p in path.iterdir()))


def mapping(original,kind):
    if kind not in KINDS:
        raise ValueError("Unknown perturbation")
    taxa = {s:token("taxon",s) if kind=="taxa" else s for s in original}
    genes = {g:token("gene",g) if kind=="genes" else g
             for records in original.values() for g,_ in records}
    if len(set(taxa.values()))!=len(taxa) or len(set(genes.values()))!=len(genes):
        raise ValueError("Not one-to-one")
    return dict(taxa=taxa,genes=genes)


def check(original,path,kind,remap):
    if remap!=mapping(original,kind):
        raise ValueError("Changed renaming rule")
    taxa,genes = ({v:k for k,v in remap[t].items()} for t in ("taxa","genes"))
    stored = load(path)
    if set(taxa)!=set(stored):
        raise ValueError("Different species inventory")
    for name,data in stored.items():
        records = [(genes.get(g),seq) for g,seq in data]
        if kind=="reverse":
            records.reverse()
        if records!=original[taxa[name]]:
            raise ValueError("Different order, sequence or taxon")
    return {remap["genes"][g]:remap["taxa"][s] for s,records in original.items() for g,_ in records}


def prepare(original,folder,kind):
    remap = mapping(original,kind)
    path = folder/"input"
    path.mkdir(parents=True)
    with (folder/"map.json").open("x") as f:
        json.dump(remap,f,sort_keys=True)
    for s,records in original.items():
        ordered = reversed(records) if kind=="reverse" else records
        with (path/(remap["taxa"][s]+".fasta")).open("xb") as f:
            f.write(encode((remap["genes"][g],seq) for g,seq in ordered))
    check(original,path,kind,sim.read(folder/"map.json"))
    return path


def identity(row):
    return f"{row['condition']}_{row['seed']}"


def root(row,base):
    return base/("R725-"+row["phase"])


def source(row,base):
    return (root(row,base)/row["truth_path"]).parent/"input"


def location(row,base,inputs):
    return (source(row,base) if row["kind"] in ("matched","one") else
            inputs/identity(row)/row["kind"]/"input")


def audit(row,base,inputs):
    path = location(row,base,inputs)
    original = load(source(row,base))
    if (footprint(source(row,base))!=row["input_digest"] or footprint(path)!=row["observed"]):
        raise ValueError("Changed input files")
    remap = mapping(original,row["kind"])
    if sim.canonical(remap)!=row["mapping"] or (row["kind"] not in ("matched","one") and
            sim.read(path.parent/"map.json")!=remap):
        raise ValueError("Incorrect map")
    return path,check(original,path,row["kind"],remap),remap


def transform(dest,base,entry):
    ref = pairs.labels(root(entry,base),entry)
    original = load(source(entry,base))
    manifest = []
    for kind in KINDS:
        row = dict(**entry,kind=kind)
        path = location(row,base,dest)
        if kind not in ("matched","one"):
            prepare(original,path.parent,kind)
        row.update(observed=footprint(path),mapping=sim.canonical(mapping(original,kind)))
        _,owners,remap = audit(row,base,dest)
        expected = {remap["genes"][g]:remap["taxa"][t] for g,t in ref[0].items()}
        if owners!=expected or (row["observed"]==entry["input_digest"])!=(kind in ("matched","one")):
            raise ValueError("Incomplete remapping")
        manifest.append(row)
    if len({row["observed"] for row in manifest})!=4:
        raise ValueError("Inputs not distinct")
    return manifest


def run(name):
    from common import REC,HERE,digest,read,write
    from report import table
    base = REC/"results"
    dest = base/name
    dest.mkdir()
    rows = []
    parents = {}
    for phase in sim.PHASES:
        folder = base/("R725-"+phase)
        stamp = folder/"verified.json"
        job, = [r for r in sim.rows("R725_jobs") if r["dataset"]==phase]
        check_source = read(stamp)
        if (digest(stamp)!=job["sha256"] or check_source["verifier"]!=digest(sim.__file__)
                or check_source["manifest"]!=digest(folder/"manifest.json")):
            raise ValueError("Different regeneration")
        parents[phase] = digest(stamp)
        for entry in sim.verify(folder,phase):
            rows.extend(transform(dest,base,entry))
        print(phase,len(rows),flush=True)
    table(dest/"inputs.tsv",rows)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          parents=parents,protocol=digest(HERE/PROTOCOL),files={"inputs.tsv":digest(dest/"inputs.tsv")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    run(parser.parse_args().name)
