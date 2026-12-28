"""J011. Attribute direct misses, and bound indirect reach without interpreting hits as calls."""
import argparse
import numpy as np

from common import WORKING,timed
from joint_evidence import base,code,finish,sources,verify
from joint_effects import member
from report import table
from witness_extract import MODES
from witness_graph import LIMIT
import ancestry_cases as data
from ancestry_scopes import components
import search_replay as replay


N = len(replay.THRESHOLDS)


def hits_for(obs,cand,sig):
    d = obs.design
    sp = d.sp
    n = len(sp)
    strict = cand&(sig==N)
    baseline = strict|strict.T
    misses = np.setdiff1d(obs.truth,obs.calls,assume_unique=True)
    x,y = divmod(misses,n)
    seen = cand[x,y]|cand[y,x]
    retained = baseline[x,y]
    enough = np.maximum(sig[x,y],sig[y,x])==N
    blocks = d.scopes.wide
    inside = (blocks[x]==blocks[y])&d.scopes.wide_ok[blocks[x]]
    stamp = dict(key=d.key,view=d.view,mode=d.mode,scale=obs.rates["rate"],taxa=obs.rates["taxa"])
    loss = []
    for domain,take in [("all",np.ones(len(x),np.bool_)),("outside",~inside)]:
        categories = dict(significant=int((take&retained).sum()),
                    prefilter=int((take&enough&~retained).sum()),
                    scored_weak=int((take&~enough&seen).sum()),
                    unseen_weak=int((take&~enough&~seen).sum()))
        if sum(categories.values())!=take.sum():
            raise ValueError("Failed direct accounting")
        loss.append(dict(**stamp,scope=domain,fn=int(take.sum()),**categories))
    if len(misses)!=obs.status["fn"]:
        raise ValueError("Mismatch with baseline FN")
    origin = np.array([obs.case.origins[g] for g in obs.names],np.int64)
    universe = np.maximum(sig,sig.T)
    summary = []
    for level,e in enumerate(replay.THRESHOLDS):
        more = (universe>=N-level)&~baseline
        i,j = np.nonzero(np.triu(more,1))
        cross = sp[i]!=sp[j]
        i,j = i[cross],j[cross]
        tick = i.astype(np.int64)*n+j
        positive = member(tick,obs.truth)
        novel = ~member(tick,obs.calls)
        same = origin[i,0]==origin[j,0]
        ancestor = same&(origin[i,1]!=origin[j,1])
        if (positive&(~same|ancestor)).any():
            raise ValueError("Different founders cannot be orthologs")
        # In this theoretical limit a single relaxed edge can connect two
        # whole families. Large components keep their original J008 scope.
        all_labels = components(blocks[i],blocks[j],blocks.max()+1)[blocks]
        sizes = np.bincount(all_labels)
        ok = (all_labels[x]==all_labels[y])
        allowed = ok&(sizes[all_labels[x]]<=LIMIT)
        summary.append(dict(**stamp,threshold=e,new_pairs=len(i),same_locus=int(same.sum()),
                unrelated=int((~same).sum()),ancestral=int(ancestor.sum()),
                recent=int((same&~positive&~ancestor).sum()),true_pairs=int(positive.sum()),
                added_tp=int((positive&novel).sum()),added_fp=int((~positive&novel).sum()),
                across_blocks=int((blocks[i]!=blocks[j]).sum()),largest=int(sizes.max()),
                over_cap=int((sizes>LIMIT).sum()),outside=int((~inside).sum()),
                directly_reachable=int((~inside&(universe[x,y]>=N-level)&~retained).sum()),
                connected=int((ok&~inside).sum()),bounded=int((allowed&~inside).sum())))
    if summary[0]["added_tp"]!=loss[0]["prefilter"]:
        raise ValueError("Inconsistent direct gain")
    return loss,summary


def readout(root,key,mode):
    src = root/f"J011-{key}"
    original = root/f"J002-{key}"
    seal = verify(src)
    if (seal["source"]!=sources([original,root/f"J004-{key}"]) or seal["key"]!=key or
            tuple(seal["thresholds"])!=replay.THRESHOLDS or seal["driver"]!=replay.driver()):
        raise ValueError("Unexpected native audit")
    for obs in data.cases(root,key,mode):
        d = obs.design
        cp = original/f"{d.view}-seq-R138/out"/WORKING/"high_sensitivity_checkpoint"
        ids = {g:i for i,g in enumerate((cp/"gene_names.txt").read_text().splitlines())}
        order = [ids[g] for g in obs.names]
        if sorted(order)!=list(range(len(ids))):
            raise ValueError("Gene universe differs")
        with np.load(src/f"{d.view}.npz",allow_pickle=False) as archive:
            cells = np.ix_(order,order)
            cand,sig = archive["candidate"][cells],archive["significance"][cells]
        yield hits_for(obs,cand,sig)


def run(dest,keys):
    root = base()
    inputs = data.paths(root,keys)+[root/f"J011-{k}" for k in keys]
    source = sources(inputs)
    before = code(__file__,data,replay)
    clock,loss,limits = {},[],[]
    dest.mkdir()
    for key in keys:
        for mode in MODES:
            with timed(clock,f"{key}-{mode}"):
                for a,b in readout(root,key,mode):
                    loss.extend(a)
                    limits.extend(b)
    if before!=code(__file__,data,replay) or sources(inputs)!=source:
        raise ValueError("Changed inputs")
    table(dest/"direct.tsv",loss)
    table(dest/"reach.tsv",limits)
    finish(dest,clock,source,before,keys=keys)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("keys",nargs="+",choices=data.DEV)
    arg = parser.parse_args()
    run(base()/arg.output,arg.keys)
