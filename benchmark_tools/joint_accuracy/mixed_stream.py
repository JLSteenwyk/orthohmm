"""Replay a locked J024 policy on whole-family batches, without labels or reference data."""
from types import SimpleNamespace

import numpy as np

import bounded_projection as batch
import mixed_apply as apply
from joint_evidence import code

logic = apply.logic


def driver():
    return {**batch.driver(),**apply.driver(),**code(__file__)}


def prepare(folder,mode,threads):
    obs = batch.graph.load_observed(folder,mode)
    sp,g = obs.graph.species,obs.group
    partition,count = logic.new_scopes(folder,obs,batch.scopes.make(obs),threads)
    db = batch.search.database(folder/"input",obs.names)
    graph,directed,values,hits = batch.dense.complete(obs.graph,db,partition.wide,partition.wide_ok,threads)
    completion = len(hits.pairs)
    del db,hits
    bg = batch.witness.evidence.anchors(obs.graph,g)
    filled = batch.witness.evidence.anchors(graph,g)
    bank = batch.Events(folder,obs,partition) if mode=="phy" else None
    guide = bank.guide if bank else None
    tree = (guide.left,guide.right) if bank else ()
    return SimpleNamespace(obs=obs,sp=sp,g=g,mode=mode,part=partition,graph=graph,
                directed=directed,values=values,bg=bg,filled=filled,bank=bank,guide=guide,tree=tree,
                nominations=count,completion=completion)


def evidence(state,sets):
    blocks,pairs = batch.geometry(sets,state.sp)
    x,y = pairs
    if state.bank:
        codes = x.astype(np.int64)*len(state.g)+y
        called = batch.member(codes,state.bank.calls)
        events = state.bank.read(sets)
    else:
        called = state.g[x]==state.g[y]
        events = None
    original = batch.extract.evidence.gather(state.mode,state.obs,state.bg,x,y,called,state.guide,events)
    extra = batch.dense.augment(state.obs,state.graph,state.directed,state.values,x,y,state.filled)
    z = np.column_stack((original,extra))
    d = SimpleNamespace(mode=state.mode,tasks=pairs,sp=state.sp,group=state.g,
                        called=called,guide=state.tree)
    return d,blocks,z


def changes(pairs,called,events,n):
    after = np.where(events==-2,called,events>=0)
    def affected(mask):
        ids = pairs.x[mask].astype(np.int64)*n+pairs.y[mask]
        ids.sort()
        if np.any(ids[1:]<=ids[:-1]):
            raise ValueError("Repeated change")
        return ids
    return affected(after&~called),affected(called&~after)


def capacity(part,sp):
    labels = part.wide
    ok = part.wide_ok[labels]
    if not np.any(ok):
        return 0
    sizes = np.bincount(labels[ok])
    per_taxon = np.unique(labels[ok].astype(np.int64)*(int(sp.max())+1)+sp[ok],return_counts=True)[1]
    return int((sizes@sizes-per_taxon@per_taxon)//2)


def predict(state,settings,limit=150000,check=None):
    """Keep linear-size records of all considered pairs, not their feature matrices."""
    g,sp = state.g,state.sp
    if settings[0]["mode"]!=state.mode:
        raise ValueError("Incompatible mode")
    if (state.mode=="phy")!=(state.bank is not None) or len(state.tree)!=(2 if state.mode=="phy" else 0):
        raise ValueError("Incomplete or unexpected phylogenetic source")
    size = capacity(state.part,sp)
    arrays = dict(x=np.empty(size,np.int32),y=np.empty(size,np.int32),events=np.empty(size,np.int32),
                  probability=np.empty(size,float),called=np.empty(size,bool))
    group = g.copy()
    info = dict(interactions=size,batches=0,edits=0,ambiguous=0,greedy_splits=0,
                nominations=state.nominations,completion=state.completion)
    start = nblocks = 0
    for sets in batch.batches(state.part,sp,limit):
        d,blocks,z = evidence(state,sets)
        proposal,p = apply.intervention(d,blocks,z,settings)
        stop = start+len(d.called)
        if stop>size or not len(d.called):
            raise ValueError("Pair capacity mismatch")
        sl = slice(start,stop)
        for name,a in dict(x=d.tasks.x,y=d.tasks.y,events=proposal.events,called=d.called,probability=p).items():
            arrays[name][sl] = a
        if check:
            check(sl,d,z,p,proposal.events)
        active = proposal.group!=g
        if np.any(group[active]!=g[active]):
            raise ValueError("Repeated intervention")
        group[active] = proposal.group[active]
        info["batches"]+=1
        info["edits"]+=proposal.replacements
        info["ambiguous"]+=proposal.ambiguous
        info["greedy_splits"]+=proposal.large
        start = stop
        nblocks+=len(blocks)
        del d,blocks,z,p,proposal
    if start!=size or nblocks!=int(state.part.wide_ok.sum()):
        raise ValueError("Missing eligible block")
    if state.bank:
        state.bank.complete()
        arrays.update(left=state.tree[0],right=state.tree[1])
    pairs = batch.ancestry.Interactions(arrays["x"],arrays["y"])
    add,drop = changes(pairs,arrays["called"],arrays["events"],len(g))
    arrays.update(added=add,dropped=drop,group=group,prior_group=g,sp=sp)
    return arrays,info
