"""Read small-panel predictions independently of the native adapter in J002."""
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from itertools import combinations
import math
from pathlib import Path

import numpy as np

from common import PHY, WORKING, digest, read


def tab(path):
    with path.open() as source:
        yield from csv.DictReader(source, delimiter="\t")


def labels(file, universe, named=False):
    parent = {}
    names = set()
    with file.open() as fp:
        for i,line in enumerate(fp):
            row = line.split()
            if named:
                if not row or not row[0].endswith(":") or row[0] in names:
                    raise ValueError("Malformed group name")
                names.add(row.pop(0))
            if not row:
                raise ValueError("Empty group")
            for gene in row:
                if gene in parent:
                    raise ValueError("Duplicate membership")
                parent[gene] = i
    if parent.keys() != set(universe):
        raise ValueError("Incomplete membership")
    return parent


def invert(assignments):
    groups = defaultdict(list)
    for g,k in assignments.items():
        groups[k].append(g)
    return groups


def grouped(groups, owners):
    return {(a,b) for group in invert(groups).values()
            for a,b in combinations(sorted(group), 2) if owners[a]!=owners[b]}


def pair_table(path, owners):
    pairs = set()
    for row in tab(path):
        a,b = row["gene_a"],row["gene_b"]
        if (a>=b or owners[a]==owners[b] or (a,b) in pairs
                or (owners[a],owners[b])!=(row["species_a"],row["species_b"])):
            raise ValueError("Invalid native call")
        pairs.add((a,b))
    return pairs


def scientific_output(path, owners, mode):
    out = path/"out"
    groups = labels(out/"orthohmm_orthogroups.txt",owners,True)
    working = labels(out/WORKING/"orthohmm_edges_clustered.txt",owners)
    if {frozenset(v) for v in invert(groups).values()}!={frozenset(v) for v in invert(working).values()}:
        raise ValueError("Final partitions differ")
    if mode=="seq":
        return groups, grouped(groups, owners)
    if mode!="phy":
        raise ValueError("Unknown method")
    predicted = pair_table(out/PHY/"orthohmm_pairwise_orthologs.tsv",owners)
    if any(groups[a]!=groups[b] for a,b in predicted):
        raise ValueError("Native call outside reported root")
    return groups,predicted


def subset(pairs, genes):
    return {(a,b) for a,b in pairs if a in genes and b in genes}


def measures(calls, truth, owners):
    if not truth or not owners:
        raise ValueError("Empty scoring universe")
    tp = len(calls & truth)
    fp,fn = len(calls)-tp,len(truth)-tp
    eligible = (len(owners)**2-sum(n*n for n in Counter(owners.values()).values()))//2
    if eligible < tp+fp+fn:
        raise ValueError("Invalid cross-species universe")
    covered = {g for p in calls for g in p}
    return dict(tp=tp,fp=fp,fn=fn,tn=eligible-tp-fp-fn,predicted_pairs=len(calls),
                precision=tp/len(calls) if calls else None,recall=tp/len(truth),
                f1=2*tp/(len(calls)+len(truth)),coverage=len(covered)/len(owners),
                fpr=fp/(eligible-len(truth)) if eligible>len(truth) else None,
                fnr=fn/len(truth))


def changes(before, after, truth):
    extra = after-before
    return dict(kept_tp=len(before & after & truth), kept_fp=len((before & after)-truth),
                added_tp=len(extra & truth), added_fp=len(extra-truth),
                lost_tp=len((before-after) & truth), removed_fp=len((before-after)-truth),
                marginal_p=len(extra & truth)/len(extra) if extra else None)


@dataclass(frozen=True)
class Case:
    """Prediction code must never receive the evaluation record."""
    owners: dict
    origins: dict
    kinds: dict
    truth: set

    def restrict(self, genes):
        return Case(*({k:v for k,v in d.items() if k in genes}
                      for d in (self.owners, self.origins, self.kinds)),
                    subset(self.truth, genes))

    def partition_counts(self, groups):
        by_origin,by_group = defaultdict(set), defaultdict(set)
        for g in self.owners:
            by_origin[self.origins[g]].add(groups[g])
            by_group[groups[g]].add(self.origins[g])
        return dict(roots=len(by_origin),groups=len(by_group),
                    fragmented=sum(len(v)>1 for v in by_origin.values()),
                    mixed=sum(len(v)>1 for v in by_group.values()))

    def fp_type(self, a, b):
        u,v = self.origins[a],self.origins[b]
        if u[0]!=v[0]:
            return "unrelated"
        return "ancestral" if u!=v else "recent"

    def strata(self,calls):
        tp,fp = calls & self.truth,calls-self.truth
        errors = Counter(self.fp_type(a,b) for a,b in fp)
        if sum(errors.values())!=len(fp):
            raise ValueError("False positive accounting")
        rec = {f"fp_{k}":errors[k] for k in ("unrelated","ancestral","recent")}
        def ancient(a,b):
            return self.kinds[a] in ("ancient","mixed") or self.kinds[b] in ("ancient","mixed")
        for flag, key in [(True,"founder"),(False,"other")]:
            correct = sum(ancient(a,b)==flag for a,b in tp)
            wrong = sum(ancient(a,b)==flag for a,b in fp)
            missing = sum(ancient(a,b)==flag for a,b in self.truth-tp)
            rec.update({key+"_tp":correct,key+"_fp":wrong,key+"_fn":missing,
                        key+"_p":correct/(correct+wrong) if correct+wrong else None,
                        key+"_r":correct/(correct+missing) if correct+missing else None})
        return rec


def case_truth(history, path, owners):
    """Recover all reference relations from latent lineages, not gene names."""
    assigned, kinds, truth = {},{},set()
    for loc in history["loci"]:
        tips = loc["tips"]
        available = sorted(tips.keys() & owners.keys())
        for g in available:
            if g in assigned or owners[g]!=tips[g][0]:
                raise ValueError("Mislabeled observed sequence")
            assigned[g] = (loc["index"], tips[g][1])
            kinds[g] = loc["kind"]
        for a,b in combinations(available,2):
            x,i,p = tips[a]
            y,j,q = tips[b]
            if x!=y and i==j and (p==q or p is None or q is None):
                truth.add((a,b))
    direct = read(path)
    if (assigned.keys()!=owners.keys() or len(truth)!=direct["ortholog_pair_count"]
            or sorted(truth)!=list(map(tuple,direct["ortholog_pairs"]))):
        raise ValueError("Truth mismatch")
    return Case(owners,assigned,kinds,truth)


def hits(path, owners):
    cp = path/"out"/WORKING/"high_sensitivity_checkpoint"
    names = (cp/"gene_names.txt").read_text().splitlines()
    if len(names)!=len(owners) or set(names)!=owners.keys():
        raise ValueError("Unexpected hit table universe")
    q,t,scores = (np.load(cp/("hit_"+key+".npy"), allow_pickle=False)
                  for key in ("queries","targets","scores"))
    if not len(q) or np.any(q<0) or np.any(t<0) or not np.all(np.isfinite(scores)):
        raise ValueError("Unusable primary scores")
    strengths = {}
    for i,j,value in zip(q,t,scores,strict=True):
        a,b = names[i],names[j]
        if (a,b) in strengths and value != strengths[a,b]:
            raise ValueError("Inconsistent primary hits")
        strengths[a,b] = float(value)
    return strengths


def connected(edge_path, owners):
    graph = defaultdict(list)
    with edge_path.open() as fp:
        for row in fp:
            a,b,w = row.split()
            if a not in owners or b not in owners or not math.isfinite(float(w)):
                raise ValueError("Edge outside graph")
            graph[a].append(b)
            graph[b].append(a)
    components = {}
    for node in owners:
        if node in components:
            continue
        stack = [node]
        components[node] = node
        while stack:
            for gene in graph[stack.pop()]:
                if gene not in components:
                    components[gene] = node
                    stack.append(gene)
    return components


def paths(truth, called, groups, cohort, seeds, comp, links):
    """Last observed grouping, not a causal assignment to an algorithm stage."""
    counts = Counter()
    for a,b in truth-called:
        if groups[a]==groups[b]:
            counts["same_root"]+=1
        elif cohort is not None and cohort[a]==cohort[b]:
            counts["same_candidate"]+=1
        elif seeds[a]==seeds[b]:
            counts["earlier_group"]+=1
        elif comp[a]==comp[b]:
            counts["connected"]+=1
        elif (a,b) in links or (b,a) in links:
            counts["hit"]+=1
        else:
            counts["no_primary_hit"]+=1
    return {"fn_"+k:counts[k] for k in (
        "same_root","same_candidate","earlier_group","connected","hit","no_primary_hit")}


def production_evidence(folder, mode, arm, owners):
    root = Path(folder)
    status = read(root/"status.json")
    cmd = read(root/"command.json")["cmd"]
    if (status["mode"]!=mode or ("--family_recovery" in cmd)!=(arm=="R138")
            or ("--phylogeny" in cmd)!=(mode=="phy")):
        raise ValueError("Incorrect CLI")
    if status["status"]!="complete":
        if status["status"] not in ("no_connected_markers","no_eligible_markers") or mode!="phy":
            raise ValueError("Unknown failure")
        return None
    audit = read(root/"audit.json")
    base = root/"out"
    scientific = [base/"orthohmm_orthogroups.txt" if mode=="seq" else
                  base/PHY/"orthohmm_pairwise_orthologs.tsv"]
    scientific.extend(base/WORKING/"high_sensitivity_checkpoint"/f"hit_{k}.npy"
                      for k in ("queries","targets","scores"))
    if (audit["metrics"]!=digest(root/"metrics.json") or
            {p.name:digest(p) for p in scientific}!=audit["outputs"]):
        raise ValueError("Changed prediction")
    return scientific_output(root, owners, mode)
