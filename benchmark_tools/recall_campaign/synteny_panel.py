"""R506: independent duplicate-track transfer sets from public POInT data."""
from contextlib import ExitStack
import csv
import io
import os
import re
import sys
import tarfile

from Bio import __version__ as biopython
from Bio.Seq import translate
from Bio.SeqIO.FastaIO import SimpleFastaParser
import numpy as np

from common import REC,HERE,digest,read,timed,write
from report import table
import synteny_source as src

AA=set("ACDEFGHIKLMNPQRSTVWY")
SOURCE=HERE/"R506_sources.tsv"


def verify_pins():
    with SOURCE.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    data=list(src.inventory())
    if ([{k:str(v) for k,v in r.items()} for r in data]!=rows
        or data!=read(src.BASE/"original.json") or not src.expected()):
        raise ValueError("Different POInT source")


def read_tsv(stream):
    reader=csv.reader(stream,delimiter="\t")
    header=next(reader)
    rows=list(reader)
    if not rows or any(len(r)!=len(header) for r in rows):
        raise ValueError("Different column count")
    return header,rows


def tracks(header,rows):
    species=[k[:-1] for k in header[2::2]]
    if (not species or len(species)!=len(set(species)) or
            header!=["SITE","BESTPROB"]+[s+t for s in species for t in ("1","2")]):
        raise ValueError("Invalid paired columns")
    ids=set()
    sites=[]
    for i,r in enumerate(rows):
        site,conf=int(r[0]),float(r[1])
        if site!=i or not 0.<=conf<=1.:
            raise ValueError("Invalid site or confidence")
        found={}
        for j,g in enumerate(r[2:]):
            if g=="NONE":
                continue
            if not g or g in ids or j//2>=len(species):
                raise ValueError("Repeated or malformed track")
            ids.add(g)
            found[g]=(j//2,j%2)
        if not found:
            raise ValueError("No genes at site")
        sites.append((conf,found))
    return species,sites


def crosscheck(path,names,sites):
    # The order file has different species order and is NOT phased.
    with tarfile.open(path,"r:gz") as archive:
        g,=(r for r in archive if r.isfile() and "geneorders" not in r.name)
        with io.TextIOWrapper(archive.extractfile(g),encoding="ascii") as f:
            order=csv.reader(f,delimiter="\t")
            species=next(order)
            if sorted(species)!=sorted(names):
                raise ValueError("Different species list")
            for row,(_,members) in zip(order,sites,strict=True):
                labels=[(name,v) for name,v in zip(2*species,row,strict=True) if v!="NONE"]
                expected=[(names[i],gene) for gene,(i,_) in members.items()]
                if sorted(labels)!=sorted(expected):
                    raise ValueError("Different pillar contents")


def match(genes,members):
    mapped={}
    for g in genes:
        if not g or g in mapped:
            raise ValueError("Duplicate FASTA key")
        opts=[name for name in members if name.replace(":","_")==g
                     or name.replace(":","_").startswith(g+"_")]
        if len(opts)!=1:
            raise ValueError("Ambiguous or missing mapping")
        mapped[g]=opts[0]
    if len(mapped)!=len(members) or set(mapped.values())!=members.keys():
        raise ValueError("Nonbijective sequence mapping")
    return mapped


def convert(dna):
    dna=dna.upper()
    n=len(dna)
    trim=n%3
    ambiguous=sum(b not in "ACGT" for b in dna)
    peptide=translate(dna[:n-trim],table=1)
    terminal=int(peptide.endswith("*"))
    peptide=peptide.removesuffix("*")
    internal=peptide.count("*")
    if not peptide or not AA.intersection(peptide):
        raise ValueError("Empty translated sequence")
    clean="".join(x if x in AA else "X" for x in peptide)
    return clean,dict(nt=n,trim=trim,non_acgt=ambiguous,terminal=terminal,internal=internal,
                      x=clean.count("X"),length=len(clean),repair=int(bool(trim or ambiguous or internal)))


def proteins(path,sites):
    found={}
    seen=set()
    with tarfile.open(path,"r:gz") as archive:
        for m in archive:
            hit=re.fullmatch(r"Pillar([0-9]+)_CDS\.fas",m.name)
            if not (hit and m.isfile() and 0<m.size<=16*1024**2):
                raise ValueError("Unexpected archive member")
            i=int(hit[1])
            if i in seen or not 0<=i<len(sites):
                raise ValueError("Unexpected site")
            seen.add(i)
            confidence,members=sites[i]
            with io.TextIOWrapper(archive.extractfile(m),encoding="ascii") as f:
                records=[(h.split()[0],seq) for h,seq in SimpleFastaParser(f)]
            keys=match((g for g,_ in records),members)
            for key,dna in records:
                if key in found:
                    raise ValueError("Nonunique original gene")
                label=keys[key]
                sp,side=members[label]
                sequence,d=convert(dna)
                found[key]=(sequence,dict(provider=label,record=key,site=i,confidence=confidence,
                                           species=sp,track=side,**d))
    if seen!=set(range(len(sites))):
        raise ValueError("Incomplete CDS tarball")
    return found


def prepare(dest,name):
    label=src.DATA[name]
    dest.mkdir()
    clock={}
    with timed(clock,"read"):
        verify_pins()
        with (src.BASE/(label+"_bestorthos.txt")).open() as f:
            species,sites=tracks(*read_tsv(f))
        crosscheck(src.BASE/(label+"_orderdata.tar.gz"),species,sites)
        genes=proteins(src.BASE/(label+"_CDS.tar.gz"),sites)
    with timed(clock,"blind"):
        # Rank of the opaque gene ID conveys no provider order, pillar or track.
        rng=np.random.default_rng(62026)
        paths=[dest/"input"/f"S{i:02d}.faa" for i in range(len(species))]
        (dest/"input").mkdir()
        ledger=[]
        with ExitStack() as ctx:
            streams=[ctx.enter_context(p.open("x")) for p in paths]
            for i,g in enumerate(rng.permutation(sorted(genes))):
                seq,r=genes[g]
                code=f"G{i:07d}"
                streams[r["species"]].write(f">{code}\n{seq}\n")
                ledger.append(dict(gene=code,**r))
        table(dest/"mapping.tsv",ledger)
        census=[]
        for i,path in enumerate(paths):
            genes_=[r for r in ledger if r["species"]==i]
            if not genes_:
                raise ValueError("Empty species")
            census.append(dict(name=species[i],file=path.name,sha256=digest(path),sites=len(sites),
                  high_sites=sum(c>=.95 for c,_ in sites),proteins=len(genes_),
                  **{k:sum(v[k] for v in genes_) for k in
                     ("nt","length","trim","terminal","internal","non_acgt","x","repair")},
                  incomplete=sum(v["trim"]>0 for v in genes_)))
        table(dest/"inputs.tsv",census)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),source=digest(SOURCE),reader=digest(src.__file__),biopython=biopython,
           names=species,files={str(p.relative_to(dest)):digest(p) for p in dest.rglob("*") if p.is_file()}))


if __name__=="__main__":
    prepare(REC/"results"/sys.argv[2],sys.argv[1])
