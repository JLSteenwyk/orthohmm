"""Direct read of frozen 2020 QfO relationships, independent of scored prediction files."""
from collections import defaultdict
import csv
import gzip
from itertools import combinations
import json
import re

import numpy as np

from direct_groups import read_groups, group_inventory


CASE = re.compile(r"ReconciledTrees\['([^']+)'\] := RecTreeCase\('\1',")
ROW = re.compile(r"\[\{(\d+),(\d+)\},\['([SD])'\]\]")
ENDS = ("SwissTrees","TreeFam-A")


def key(x,y):
    if x==y or min(x,y)<1 or max(x,y)>=2**31:
        raise ValueError("Unexpected QfO protein number")
    return (x,y) if x<y else (y,x)


def trees(text):
    # Read only the serialized relation hash buckets, not Leaf or Tree strings.
    header,*cases = text.splitlines()
    if header!="ReconciledTrees := table():":
        raise ValueError("Unexpected ReconciledTrees version")
    raw = {}
    for line in cases:
        case = CASE.match(line)
        if not case or case[1] in raw or line.count("table([{")!=1 or not line.endswith(":"):
            raise ValueError("Unexpected reference declaration")
        body,stop,_ = line.split("table([{")[1].partition("}],unassigned)")
        if not stop:
            raise ValueError("Missing relation table boundary")
        relations = {}
        for bucket in body.split("},{"):
            offset = 0
            while offset<len(bucket):
                match = ROW.match(bucket,offset)
                if not match:
                    raise ValueError("Unparsed relation data")
                pair = key(int(match[1]),int(match[2]))
                if pair in relations:
                    raise ValueError("Repeated reference pair")
                relations[pair] = match[3]=="S"
                offset = match.end()
                if offset<len(bucket):
                    if bucket[offset]!="," or offset+1==len(bucket):
                        raise ValueError("Malformed relation separator")
                    offset += 1
        if not relations:
            raise ValueError("No reference relationships")
        raw[case[1]] = relations
    if not raw:
        raise ValueError("No cases")
    return raw


def vgnc(records):
    truth,labels = {},{}
    for x,y,name in records:
        pair = key(int(x),int(y))
        if pair in truth or not name:
            raise ValueError("Repeated or unlabelled VGNC pair")
        truth[pair] = name
        # Native last-label semantics for evaluating eligible negatives.
        for g in pair:
            labels[g] = name
    if not truth:
        raise ValueError("Missing VGNC records")
    return truth,labels


def accession(g):
    return g.split("|")[1] if "|" in g else g


def read_reference(folder):
    with gzip.open(folder/"vgnc-orthologs.txt.gz","rt") as stream:
        truth,labels = vgnc(csv.reader(stream,delimiter="\t"))
    data = {k:trees((folder/f"ReconciledTrees_{k}.drw").read_text()) for k in ENDS}
    return truth,labels,data


def mapping(folder):
    with gzip.open(folder/"mapping.json.gz","rt") as f:
        return json.load(f)["mapping"]


def eligible_errors(candidates,labels,sp):
    within = defaultdict(set)
    for g,family in labels.items():
        within[sp[g]].add(family)
    for x,y in candidates:
        if x in labels and y in labels and sp[x]!=sp[y] and labels[x]!=labels[y]:
            if labels[x] in within[sp[y]] and labels[y] in within[sp[x]]:
                yield x,y


def tree_counts(evidence,called):
    result = []
    for name,links in sorted(evidence.items()):
        tp = fp = fn = 0
        for pair,positive in links.items():
            if called(*pair):
                if positive:
                    tp += 1
                else:
                    fp += 1
            elif positive:
                fn += 1
        result.append((tp,fp,fn,1.))
    return result


def packed(x,y):
    if x==y:
        raise ValueError("Self pair")
    return (x<<32)|y if x<y else (y<<32)|x


def native(stream,ours,index,sp):
    if ours and next(stream).rstrip("\n")!="gene_a\tspecies_a\tgene_b\tspecies_b":
        raise ValueError("Unexpected native pair header")
    for line in stream:
        if ours:
            a,u,b,v = line.rstrip("\r\n").split("\t")
            x,y = index[a],index[b]
            if sp[x]!=u or sp[y]!=v:
                raise ValueError("Mismatched gene/species")
        else:
            a,b = line.rstrip("\r\n").split("\t")
            x,y = index[a],index[b]
        if sp[x]==sp[y]:
            raise ValueError("Not a cross-species prediction")
        yield packed(x,y)


def restrict(keys,subset):
    # Sort once, then retain only the portion that can contribute to an endpoint.
    keys.sort()
    eligible = np.zeros(max(subset)+1,dtype=bool)
    eligible[list(subset)] = True
    found = set()
    for start in range(0,len(keys),500000):
        part = keys[start:start+500000]
        if (np.any(part[1:]==part[:-1]) or (start and keys[start-1]==part[0])):
            raise ValueError("Duplicate prediction")
        x,y = part>>32, part&0xffffffff
        keep = (x<len(eligible)) & (y<len(eligible))
        a,b = x[keep],y[keep]
        inside = eligible[a] & eligible[b]
        found.update(zip(a[inside].tolist(),b[inside].tolist()))
    return found


class Panel:
    def __init__(self,folder,owners):
        self.owners = owners
        self.vg,self.labels,self.sets = read_reference(folder)
        mapping_ = mapping(folder)
        self.genes = {g:mapping_[accession(g)] for g in owners}
        self.accessions = {accession(g):v for g,v in self.genes.items()}
        self.sp = {v:owners[g] for g,v in self.genes.items()}
        if (len(self.sp)!=len(owners) or len(self.accessions)!=len(owners)
                or min(self.sp)<1 or max(self.sp)>=2**31):
            raise ValueError("Protein mapping is not one-to-one")
        self.labelled = set(self.labels)
        self.selected = self.labelled.copy()
        for refs in self.sets.values():
            for relations in refs.values():
                for pair in relations:
                    self.selected.update(pair)
        if not self.selected<=self.sp.keys():
            raise ValueError("Unmapped reference protein")

    def score(self,path,parser):
        if parser=="named":
            groups = group_inventory(read_groups(path,parser),self.owners,complete=True)
            ids,blocks = {},[]
            for i,genes in enumerate(groups):
                selected = {self.genes[g] for g in genes} & self.selected
                block = selected & self.labelled
                if len(block)>1:
                    blocks.append(block)
                ids.update(dict.fromkeys(selected,i))
            def called(x,y):
                return self.sp[x]!=self.sp[y] and ids[x]==ids[y]
            candidates = (pair for part in blocks for pair in combinations(part,2))
            stats = dict(groups=i+1,overlap=0,assigned=len(self.owners))
        elif parser in ("native","pairs"):
            ours = parser=="native"
            with path.open() as f:
                keys = np.fromiter(native(f,ours,self.genes if ours else self.accessions,self.sp),np.int64)
            values = restrict(keys,self.selected)
            candidates = iter(values)
            stats = dict(pairs=len(keys))
            def called(x,y):
                return (x,y) in values
        else:
            raise ValueError("Unknown QfO prediction")
        tp = sum(called(*p) for p in self.vg)
        fp = sum(1 for _ in eligible_errors(candidates,self.labels,self.sp))
        result = {"VGNC":[(tp,fp,len(self.vg)-tp,1.)]}
        for end,cases in self.sets.items():
            result[end] = tree_counts(cases,called)
        return result,stats
