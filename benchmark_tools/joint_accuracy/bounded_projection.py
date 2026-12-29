"""Whole-family batching for J015. Global HMM ranks/anchors, local events and features."""
from collections import defaultdict
import csv
from types import SimpleNamespace

import numpy as np
from Bio import Phylo

import transfer_logic as logic
from transfer_logic import (ancestry,assignment,check,dense,extract,graph,numeric,scopes,
                            search,trees,witness)
from common import read
from joint_effects import member
from joint_evidence import code
from joint_scores import tab


def driver():
    return {**logic.driver(),**code(__file__)}


def batches(partition,sp,limit):
    if limit<=0:
        raise ValueError("No pair capacity")
    batch = []
    size = 0
    for k,m in enumerate(scopes.members(partition.wide)):
        if not partition.wide_ok[k]:
            continue
        counts = np.bincount(sp[m])
        work = (len(m)**2-counts@counts)//2
        if work<1 or len(m)>graph.LIMIT:
            raise ValueError("Invalid scope")
        # Never cut a family. A batch limit below the largest family
        # still allows one complete such family.
        if size+work>limit and batch:
            yield batch
            batch = []
            size = 0
        batch.append(m)
        size+=work
    if batch:
        yield batch


def geometry(sets,sp):
    pairs = graph.blocks(sets,[(i,i) for i in range(len(sets))],sp)
    blocks = []
    for i,m in enumerate(sets):
        idx = np.arange(pairs.start[i],pairs.start[i+1])
        a,b = np.searchsorted(m,pairs.x[idx]),np.searchsorted(m,pairs.y[idx])
        if not np.array_equal(m[a],pairs.x[idx]) or not np.array_equal(m[b],pairs.y[idx]):
            raise ValueError("Changed component indexing")
        blocks.append(assignment.Block(m,idx,a,b))
    return blocks,ancestry.Interactions(pairs.x,pairs.y)


def family_name(i):
    return f"Family{i:07d}"


def native_pairs(directory,ids,groups,sp):
    n = len(groups)
    for row in tab(directory/"orthohmm_pairwise_orthologs.tsv"):
        a,b = sorted((ids[row["gene_a"]],ids[row["gene_b"]]))
        if groups[a]!=groups[b] or sp[a]==sp[b]:
            raise ValueError("Inconsistent native relationship")
        yield a*n+b


class Events:
    """Read reconciliations once, constructing the LCA map only for the current batch."""
    def __init__(self,folder,obs,partition):
        self.dir = trees.phy(folder)
        if read(self.dir/"provenance_manifest.json")["pair_orthology_rule"]!="positive_paralogy":
            raise ValueError("Not the expected reconciliation rule")
        self.guide = trees.guide(folder,obs)
        self.obs = obs
        self.ids = {g:i for i,g in enumerate(obs.names)}
        self.calls = np.fromiter(native_pairs(self.dir,self.ids,obs.group,obs.graph.species),np.int64)
        self.calls.sort()
        if np.any(np.diff(self.calls)<=0):
            raise ValueError("Duplicate native pair")
        allowed = partition.wide_ok[partition.wide]
        self.family = defaultdict(list)
        for i in np.flatnonzero(allowed):
            self.family[family_name(obs.source[i])].append(i)
        self.nodes = defaultdict(dict)
        limit = csv.field_size_limit()
        try:
            csv.field_size_limit(max(limit,128*1024**2))
            for rec in tab(self.dir/"orthohmm_reconciliation_nodes.tsv"):
                label = rec["source_family"]
                if label not in self.family:
                    continue
                node = rec["node_id"]
                if node in self.nodes[label]:
                    raise ValueError("Duplicate node")
                self.nodes[label][node] = rec
        finally:
            csv.field_size_limit(limit)

    def read(self,sets):
        sp = self.obs.graph.species
        events = {}
        source = self.obs.source[np.concatenate(sets)]
        unique,count = np.unique(source,return_counts=True)
        for family,number in zip(unique,count):
            label = family_name(family)
            m = self.family.pop(label)
            if len(m)!=number:
                raise ValueError("Split source tree")
            taxa = np.bincount(sp[m])
            need = 1<np.count_nonzero(taxa)<len(m)
            if (label in self.nodes)!=need:
                raise ValueError("Tree availability differs")
            if not need:
                continue
            with (self.dir/"gene_trees"/(label+".reconciled.nwk")).open() as handle:
                tree = Phylo.read(handle,"newick")
            if sorted(self.ids[x.name] for x in tree.get_terminals())!=m:
                raise ValueError("Incomplete tree")
            previous = len(events)
            for i,j,event in trees.events_for_tree(tree,self.nodes.pop(label),self.ids,sp):
                if (i,j) in events:
                    raise ValueError("Multiple LCAs")
                events[i,j] = event
            if 2*(len(events)-previous)!=len(m)**2-taxa@taxa:
                raise ValueError("Missing events")
        return events

    def complete(self):
        if self.family or self.nodes:
            raise ValueError("Unevaluated family")


def intervention(obs,mode,blocks,pairs,called,guide,p,choice):
    d = SimpleNamespace(mode=mode,tasks=pairs,sp=obs.graph.species,group=obs.group,
                        called=called,guide=guide)
    proposal = assignment.propose(d,blocks,p,choice["t"],choice["b"])
    n = check.verify(d,blocks,proposal.group,proposal.events)
    if n!=proposal.replacements:
        raise ValueError("Inconsistent inferred events")
    return proposal


def apply(folder,settings,threads,limit=150000,verify_batch=None):
    choice,model,fields = settings
    mode = choice["mode"]
    if (choice["stage"]!="J015" or choice["scope"]!="linked" or choice["method"]!="augmented"
            or tuple(fields)!=dense.FIELDS[mode]):
        raise ValueError("Requires the complete linked J015 policy")
    obs = graph.load_observed(folder,mode)
    sp,g = obs.graph.species,obs.group
    part,nomination = logic.new_scopes(folder,obs,scopes.make(obs),threads)
    db = search.database(folder/"input",obs.names)
    full,directed,scores,extra = dense.complete(obs.graph,db,part.wide,part.wide_ok,threads)
    completion = len(extra.pairs)
    del db,extra
    bg = witness.evidence.anchors(obs.graph,g)
    filled = witness.evidence.anchors(full,g)
    bank = Events(folder,obs,part) if mode=="phy" else None
    guide = bank.guide if bank else None
    tree = (guide.left,guide.right) if guide is not None else ()
    n = len(sp)
    group = g.copy()
    added,dropped = [],[]
    metrics = dict(interactions=0,batches=0,edits=0,ambiguous=0,greedy_splits=0,
                   nominations=nomination,completion=completion)
    for sets in batches(part,sp,limit):
        blocks,pairs = geometry(sets,sp)
        x,y = pairs
        codes = x.astype(np.int64)*n+y
        called = member(codes,bank.calls) if bank else g[x]==g[y]
        events = bank.read(sets) if bank else None
        original = extract.evidence.gather(mode,obs,bg,x,y,called,guide,events)
        extra = dense.augment(obs,full,directed,scores,x,y,filled)
        z = np.column_stack((original,extra))
        p = numeric.score(model,z,len(fields))
        alt = intervention(obs,mode,blocks,pairs,called,tree,p,choice)
        if verify_batch:
            verify_batch(codes,called,z,p,alt.events)
        new = alt.called(called)
        added.append(codes[new&~called])
        dropped.append(codes[~new&called])
        changed = alt.group!=g
        if np.any(group[changed]!=g[changed]):
            raise ValueError("Duplicate change")
        group[changed] = alt.group[changed]
        metrics["interactions"]+=len(x)
        metrics["batches"]+=1
        metrics["edits"]+=alt.replacements
        metrics["ambiguous"]+=alt.ambiguous
        metrics["greedy_splits"]+=alt.large
        del original,extra,z,p,events,alt
    if bank:
        bank.complete()
    def collect(data):
        result = np.sort(np.concatenate(data)) if data else np.empty(0,np.int64)
        if (np.diff(result)<=0).any():
            raise ValueError("Duplicate change")
        return result
    return dict(group=group,added=collect(added),dropped=collect(dropped)),metrics
