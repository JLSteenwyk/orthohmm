"""Read native and bare-accession pair files independently of the submission adapter."""
import hashlib
import os
from pathlib import Path
import sys

import numpy as np

from common import HERE, REC, digest, frozen, read, write
import expansion_receipt as scorer
from report import table
from validation_register import records


NATIVE = Path("out/orthohmm_phylogeny/orthohmm_pairwise_orthologs.tsv")


def ordered(values, count):
    pairs = np.fromiter(values, dtype=np.int64)
    pairs.sort()
    if len(pairs)!=count or not count or np.any(pairs[1:]<=pairs[:-1]):
        raise ValueError("Incomplete pairs or duplicate call")
    return hashlib.sha256(pairs).hexdigest()


def read_keys(path, lookup, species, native):
    with path.open("rb") as stream:
        if native and next(stream).rstrip()!=b"gene_a\tspecies_a\tgene_b\tspecies_b":
            raise ValueError("Wrong native format")
        for row in stream:
            if native:
                a,x,b,y = row.rstrip().split(b"\t")
                if not x or not y or x==y:
                    raise ValueError("Invalid species label")
            else:
                a,b = row.rstrip().split(b"\t")
                if a>=b:
                    raise ValueError("Noncanonical accession order")
            i,j = lookup[a],lookup[b]
            if species[i]==species[j]:
                raise ValueError("Within species")
            yield i*len(lookup)+j if i<j else j*len(lookup)+i


def convert(names, species, source, submission, count):
    native = {gene:i for i,gene in enumerate(names)}
    if len(native)!=len(species) or len(native)!=len(names):
        raise ValueError("Ambiguous identifiers")
    a = ordered(read_keys(source,native,species,True),count)
    index = {}
    for gene,i in native.items():
        prefix,accession,description = gene.split(b"|")
        if not prefix or not accession or not description or accession in index:
            raise ValueError("Ambiguous accession")
        index[accession]=i
    b = ordered(read_keys(submission,index,species,False),count)
    if a!=b:
        raise ValueError("Different accession-level calls")
    return a


def run(label):
    if label=="R747a-qfo":
        scorer.reference()
        run, arm = "R155","candidate"
        r, = records("R222_ledger",mode="phy",dataset="qfo")
        parent = REC/"production/R139-qfo-phy"
        raw = r["pairs"]
    elif label=="R747b-qfo":
        run, arm = scorer.ORIGINAL,"original"
        parent = REC/"results/R660-qfo"
        raw = read(parent/"verified.json")["files"][NATIVE.as_posix()]
    else:
        raise ValueError("Wrong panel")
    dest = REC/"results"/label
    dest.mkdir()
    stage,_,_ = scorer.unpack(run,arm)
    if (digest(parent/NATIVE)!=raw or
            (arm=="original" and stage["freeze"]!=digest(parent/"verified.json"))):
        raise ValueError("Changed input")
    checkpoint = frozen("qfo")/"out/orthohmm_working_res/high_sensitivity_checkpoint"
    path = checkpoint/"gene_names.txt"
    if digest(path)!=stage["checkpoint"]:
        raise ValueError("Changed name order")
    species = np.load(checkpoint/"gene_to_species.npy",allow_pickle=False)
    accessions = REC/"official"/run/"pairs.qfo.tsv"
    packed = convert(path.read_bytes().splitlines(),species,parent/NATIVE,accessions,stage["total"])
    if packed!=stage["pair_sha"]:
        raise ValueError("Different packed calls")
    file = dest/"pairs.tsv"
    table(file,[dict(assessment=run,native=raw,submitted=digest(accessions),
                     count=stage["total"],packed=packed,names=digest(path),
                     species=digest(checkpoint/"gene_to_species.npy"))])
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",script=digest(__file__),
          assessor=digest(scorer.__file__),files={file.name:digest(file)}))


if __name__=="__main__":
    run(sys.argv[1])
