"""R732. Verify the three existing examples against production, not old illustrations."""
from collections import Counter
from itertools import combinations, product
import os
import re
import sys

import numpy as np
from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser

import matched_calls as cli
from common import HERE, PHY, REC, digest, read, task_cpus, write, labels
from reference import OB
from panel import rows
from report import table
from validation_register import records, check


FAMILY = "Family0022538"
PRIOR = HERE.parents[1]/"manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201"


def seqs(path, genes):
    result = {}
    with path.open() as stream:
        for head,seq in SimpleFastaParser(stream):
            gene = head.split()[0].split(".")[0]
            if gene in genes:
                if gene in result:
                    raise ValueError("Duplicate accession")
                result[gene] = seq.rstrip("*"),head
    return result


def symbols(folder,genes):
    fname = "Homo_sapiens.GRCh38.pep.all.fa"
    annotated = OB.parents[1]/"Supporting_Data/Additional_Files/proteomes"/fname
    full = seqs(annotated,genes)
    ids = seqs(folder/fname,genes)
    result = {}
    for gene,(s,head) in full.items():
        if gene not in ids or s!=ids[gene][0]:
            raise ValueError("Annotation/sequence mismatch")
        found = re.search(r"\bgene_symbol:(\S+)",head)
        if found:
            result[gene] = found.group(1)
    return result, digest(annotated)


def assigned(groups, genes, d):
    q = [d.ids[x] for x in genes]
    return [frozenset(d.names[j] for j in np.flatnonzero(groups==i)) for i in np.unique(groups[q])]


def anchors(r):
    if len(r.groups)!=70:
        raise ValueError("Expected original RefOG labels")
    for i,name in enumerate(r.families):
        source = OB/str(name)
        if digest(source)!=r.sources[name]:
            raise ValueError("Different reference")
        yield dict(index=i,label=source.stem,n=len(r.groups[i]),uncertain=len(r.excluded[i]),
                   reference=r.sources[name],exclusions=r.sources.get("low/"+name))


def original_counts(genes,groups):
    # No low-certainty exclusions in these two complete examples.
    observed = {p for g in groups for p in combinations(sorted(g),2) if genes.intersection(p)}
    positives = set(combinations(sorted(genes),2))
    return len(observed & positives),len(observed-positives),len(positives-observed)


def summary(d, masks, meta, folder):
    r, = d.refs
    out = []
    for name in ("RefOG025","RefOG049"):
        info, = (x for x in meta if x["label"]==name)
        idx = info["index"]
        genes = {d.names[i] for i in r.groups[idx]}
        if r.excluded[idx]:
            raise ValueError("Unexpected low-confidence labels in example")
        arms = {k:assigned(g,genes,d) for k,g in masks.items()}
        names,stamp = symbols(folder,set.union(genes, *(set(g) for v in arms.values() for g in v)))
        for key,groups in arms.items():
            src = "R694b_units" if key=="control" else "R668_units"
            method = "OrthoFinder-Phy" if key=="peer" else "OrthoHMM2-Phy"
            row, = records(src,index=str(idx),endpoint=r.name,configuration=method)
            tp,fp,fn = original_counts(genes,groups)
            for k,v in zip(("tp","fp","fn"),(tp,fp,fn),strict=True):
                check(v,row[k],k)
            other = set.union(set(),*groups)-genes
            sym = lambda s: ",".join(sorted(names[g] for g in s if g in names)) or None
            out.append(dict(label=name,arm=key,n=len(genes),added_genes=len(other),tp=tp,fp=fp,fn=fn,
                     parts=",".join(map(str,sorted((len(g & genes) for g in groups),reverse=True))),
                     human=sym(genes),other_human=sym(other),annotation=stamp))
        if name=="RefOG049":
            source_groups = arms["control"]
            previous = read(PRIOR/"RefOG049.json")
            if (set(previous["members"])!=genes or
                set(source_groups)!={frozenset(g) for g in previous["methods"]["OrthoHMM2-Phy"]["groups"]}):
                raise ValueError("The old split differs from the canonical control")
    return out,source_groups


def join(path, split):
    genes = set.union(set(),*split)
    evidence = list(rows(path/"orthohmm_recovery.tsv"))
    picked = [v for v in evidence if set(v["genes"].split(",")) & genes]
    key, = {v["recovery_family"] for v in picked}
    kinds = {v["evidence"] for v in picked}
    if (len(picked)!=2 or len([v for v in evidence if v["recovery_family"]==key])!=2 or
        kinds!={"hmm_complement"} or set(split)!={frozenset(v["genes"].split(",")) for v in picked}):
        raise ValueError("Not a whole-family join")
    large,small = sorted(split,key=len,reverse=True)
    pairs = {tuple(sorted(p)) for p in product(large,small)}
    return dict(label="RefOG049",source=key,parts=",".join(sorted(v["source_family"] for v in picked)),
                evidence=picked[0]["evidence"],n=len(genes),between=len(pairs)),pairs


def family(path,d,seq,phy):
    previous = read(PRIOR/(FAMILY+".json"))
    checkpt = read(path/"checkpoints"/(FAMILY+".json"))
    genes = set(checkpt["genes"])
    raw = path/"gene_trees"/(FAMILY+".reconciled.nwk")
    root = Phylo.read(raw,"newick").root
    if (genes!=previous["proteins"].keys() or len(genes)!=4 or checkpt["status"]!="complete"
            or digest(raw)!=checkpt["annotated_tree_sha256"]
            or assigned(seq,genes,d)!=[genes] or "|D@" not in root.name or len(root.clades)!=2):
        raise ValueError("Changed source family")
    if any(genes & set(f.read_text().split()) for f in OB.glob("RefOG*.txt")):
        raise ValueError("The illustration contains scored genes")
    groups = set(assigned(phy,genes,d))
    children = {frozenset(t.name for t in cl.get_terminals()) for cl in root.clades if "|S@" in cl.name}
    expected = {frozenset(v["proteins"]) for v in previous["pairs"]}
    hogs = {v["root_hog"]:frozenset(v["genes"].split(",")) for v in rows(path/"orthohmm_root_hogs.tsv")
            if v["source_family"]==FAMILY}
    if not (expected==groups==children==set(hogs.values()) and len(hogs)==len(expected)==2):
        raise ValueError("Different reconciliation or groups")
    sp = {g:int(d.sp[d.ids[g]]) for g in genes}
    pairs = {tuple(sorted(t)) for t in expected}
    cross = {tuple(sorted((a,b))) for a,b in combinations(genes,2) if sp[a]!=sp[b]}
    if len(cross)!=4 or not pairs.issubset(cross):
        raise ValueError("Incorrect cross-species relationship")
    aln = path/"alignments"/(FAMILY+".faa")
    with aln.open() as stream:
        observed = Counter((len(s),tuple(m.span() for m in re.finditer("[^-]+",s)))
                           for _,s in SimpleFastaParser(stream))
    if observed!=Counter((previous["alignment_columns"],tuple(map(tuple,p["aligned_intervals"])))
                         for p in previous["proteins"].values()):
        raise ValueError("Different alignment illustration")
    return dict(label=FAMILY,source=FAMILY,parts=",".join(sorted(hogs)),evidence="two_speciations",
                n=len(genes),between=len(pairs),sequence_cross=len(cross),tree=digest(raw),
                alignment=digest(aln)),pairs,genes


def check_calls(path,expected,example):
    seen = set()
    for v in rows(path/"orthohmm_pairwise_orthologs_confidence.tsv"):
        pair = tuple(sorted((v["gene_a"],v["gene_b"])))
        if pair in expected or example.intersection(pair):
            if pair in seen or expected.get(pair)!=v["confidence"]:
                raise ValueError("Mismatched confidence entry")
            seen.add(pair)
    if seen!=set(expected):
        raise ValueError("Missing expected calls")


def run(label):
    if task_cpus()!=1:
        raise ValueError("Single reader")
    dest = REC/"results"/label
    dest.mkdir()
    d = cli.Dataset("ob")
    ledger, = records("R222_ledger",experiment="R142")
    run = REC/"confirmation/R142-ob-phy"
    path = run/"out"/PHY
    for name,k in (("orthohmm_recovery.tsv","recovery"),("orthohmm_pairwise_orthologs.tsv","pairs")):
        if digest(path/name)!=ledger[k]:
            raise ValueError("Changed production data")
    for x in records("R696_inputs",dataset="ob"):
        if digest(run/"input"/x["filename"])!=x["sha256"]:
            raise ValueError("Different source proteins")
    seq, = records("R222_ledger",experiment="R145")
    current,calls,_ = cli.cli(d,"phy",ledger)
    baseline,_,old = cli.cli(d,"phy",None)
    source, = records("R492_audit",dataset="ob",mode="phy",arm="control")
    if old["membership"]!=source["membership"]:
        raise ValueError("Different canonical partition")
    sequence,_,_ = cli.cli(d,"seq",seq)
    (item,p), = ((v,p) for v,p in cli.arms("ob") if v["configuration"]=="OrthoFinder-Phy")
    peer = labels((list(g) for g in cli.memberships(d,p,item["parser"])),d.n)
    meta = list(anchors(d.refs[0]))
    scores,split = summary(d,dict(control=baseline,recovery=current,peer=peer),meta,run/"input")
    first,added = join(path,split)
    second,native,illustration = family(path,d,sequence,current)
    pair_ids = [sorted([d.ids[a],d.ids[b]]) for a,b in added | native]
    if not np.isin([a*d.n+b for a,b in pair_ids],calls).all():
        raise ValueError("Missing native pair")
    check_calls(path,{**dict.fromkeys(added,"medium"),**dict.fromkeys(native,"high")},illustration)
    table(dest/"roster.tsv",meta)
    table(dest/"examples.tsv",scores)
    table(dest/"events.tsv",[first,second])
    write(dest/"verified.json",dict(dataset="ob",job=os.environ["SLURM_JOB_ID"],driver=digest(__file__),
        inputs=[ledger["execution"],seq["execution"],item["sha256"],digest(PRIOR/(FAMILY+".json")),
                digest(PRIOR/"RefOG049.json"),digest(path/"orthohmm_pairwise_orthologs_confidence.tsv")],
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
