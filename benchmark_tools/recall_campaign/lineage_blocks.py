"""R453. Cross-lineage matching on split-restricted gene subtrees."""
import os
import sys

import numpy as np
from numba import set_num_threads

import local_reconcile as tree_replay
from common import REC,digest,timed,write,task_cpus
from quartets import chars,alignment_scores
from reference import contains,packed
from report import table
from teacher_data import Input

guide = tree_replay.model


def traversal(tree,ids):
    nodes = list(tree.postorder_node_iter())
    index = {v:i for i,v in enumerate(nodes)}
    return [(ids[v.taxon.label],()) if v.is_leaf() else
            (-1,tuple(index[c] for c in v.child_nodes())) for v in nodes]


def blocks(post,side):
    # 0: outgroup (pruned); 1,2: daughter assignment; 3: mixed.
    mask,desc = [],[]
    result = [[],[]]
    for x,children in post:
        if not children:
            flag = int(side[x])
            genes = [x] if flag else []
        else:
            flag = 0
            for c in children:
                flag |= mask[c]
            if flag==3:
                for c in children:
                    if mask[c] in (1,2):
                        result[mask[c]-1].append(sorted(desc[c]))
                genes = []
            else:
                genes = [x for c in children for x in desc[c]]
        mask.append(flag)
        desc.append(genes)
    if mask[-1]!=3:
        raise ValueError("Split not represented")
    return tuple(sorted(part) for part in result)


def taxon_weights(part,sp):
    ids = np.array([g for block in part for g in block],np.int32)
    labels = np.repeat(np.arange(len(part)),list(map(len,part)))
    width = int(sp.max())+1
    distinct,back,n = np.unique(labels*width+sp[ids],return_inverse=True,return_counts=True)
    taxa = np.bincount(distinct//width,minlength=len(part))
    weights = 1./(taxa[labels]*n[back])
    if not np.allclose(np.bincount(labels,weights),1.):
        raise ValueError("Weights do not sum to one")
    return ids,labels,weights,taxa


def gaps(v):
    # Both directions must have a unique best. Missing competition on a
    # side contributes no advantage relative to untreated zero identity.
    def runners(m):
        if m.shape[1]==1:
            return np.zeros_like(m)
        second = np.partition(m,-2,axis=1)[:,-2]
        top = m.max(axis=1)
        return np.where(m==top[:,None],second[:,None],top[:,None])
    return v-np.maximum(runners(v),runners(v.T).T)


def contrasts(s):
    raw = gaps(s)
    if min(s.shape)<2:
        return raw,np.zeros_like(s)
    centered = s-s.mean(axis=0)-s.mean(axis=1)[:,None]+s.mean()
    return raw,gaps(centered)


def match(post,sp,alignment,side):
    left,right = blocks(post,side)
    a,p,wx,u = taxon_weights(left,sp)
    b,q,wy,v = taxon_weights(right,sp)
    x,y = np.repeat(a,len(b)),np.tile(b,len(a))
    k = (p[:,None]*len(v)+q[None,:]).ravel()
    affinity = alignment[x,y]*(wx[:,None]*wy).ravel()
    pooled = np.bincount(k,affinity).reshape(len(u),len(v))
    raw,centered = contrasts(pooled)
    # Ignore roundoff in ties. Preserve all member pairs of a winning edge.
    ok = (pooled>0)&((raw>1.e-10)|(centered>1.e-10))
    keep = ok.ravel()[k]
    k = k[keep]
    i,j = np.divmod(k,len(v))
    return dict(x=x[keep],y=y[keep],edge=k,raw=raw[i,j],centered=centered[i,j],
                pooled=pooled[i,j],smaller=np.minimum(u[i],v[j]),larger=np.maximum(u[i],v[j]),
                rivals=np.full(len(k),min(len(u),len(v))>1)),len(x)


def extract(post,sp,lca,order,alignment):
    rows = []
    observed,selected = 0,0
    for node,kids in order:
        if len(kids)!=2:
            continue
        side = (lca[sp,kids[0]]==kids[0]).astype(np.uint8)+2*(lca[sp,kids[1]]==kids[1])
        if not (side==1).any() or not (side==2).any():
            continue
        values,n = match(post,sp,alignment,side)
        if n!=int((side==1).sum()*(side==2).sum()):
            raise ValueError("Missing descendants")
        observed += n
        if len(values["edge"]):
            edges,back = np.unique(values["edge"],return_inverse=True)
            values["edge"] = selected + back
            selected += len(edges)
            rows.append(values)
    return rows,observed,selected


def evidence(tree,genes,names,graph,folder,i,order):
    if tree is None:
        return None,dict(observed=0,selected=0,edges=0)
    sp = graph["sp"]
    n = len(sp)
    ids = {names[g]:j for j,g in enumerate(genes)}
    seq = chars(folder,f"Family{i:07d}.faa",genes,names)
    alignment = alignment_scores(seq)
    chunks,num,count = extract(traversal(tree,ids),sp[genes],graph["lca"],order,alignment)
    if not chunks:
        return None,dict(observed=num,selected=0,edges=0)
    data = {k:np.concatenate([v[k] for v in chunks]) for k in chunks[0]}
    x,y = data.pop("x"),data.pop("y")
    keys = packed(np.asarray(genes)[x],np.asarray(genes)[y],n)
    order = np.argsort(keys)
    if np.any(np.diff(keys[order])<=0) or np.any(sp[genes][x]==sp[genes][y]):
        raise ValueError("Invalid claims")
    index = data["edge"]
    for name,source in [("direct","keys"),("rbh","rbh"),("prior","tree")]:
        signal = contains(graph[source],keys)
        data[name] = signal
        data["block_"+name] = np.bincount(index,signal)[index].astype(np.int32)
    data.update(keys=keys,identity=alignment[x,y].astype(np.float32),
                members=np.bincount(index)[index].astype(np.int32))
    return data,dict(observed=num,selected=len(keys),edges=count)


def run(name,dest):
    guide.prior.validate()
    set_num_threads(task_cpus())
    dest.mkdir()
    clock,census,all_values = {},[],[]
    with timed(clock,"prepare"):
        d = Input(name)
        seal,z = guide.inputs(name)
        if not np.array_equal(d.sp,z["sp"]):
            raise ValueError("Changed input")
        names = list(d.ids)
        order = guide.postorder(z["lca"],int(d.sp.max())+1)
        depth = [0]*len(z["lca"])
        for node,kids in reversed(order):
            for k in kids:
                depth[k] = depth[node]+1
    with timed(clock,"match"):
        edges = 0
        for meta,tree,_,genes,prior in tree_replay.forest(name,z,names,depth):
            path = REC/f"results/{meta['tag']}-{name}"
            data,stats = evidence(tree,genes,names,z,path,meta["index"],order)
            census.append(dict(**meta,**stats))
            if data is not None:
                data["edge"] += edges
                edges += stats["edges"]
                all_values.append(data)
            if len(census)%100==0:
                print(len(census),edges,flush=True)
    with timed(clock,"store"):
        table(dest/"inventory.tsv",census)
        keys = np.concatenate([v["keys"] for v in all_values])
        ix = np.argsort(keys)
        merged = {k:np.concatenate([v[k] for v in all_values])[ix] for k in all_values[0]}
        if np.any(np.diff(keys[ix])<=0) or len(np.unique(merged["edge"]))!=edges:
            raise ValueError("Overlap between families")
        np.savez_compressed(dest/"evidence.npz",**merged)
    write(dest/"verified.json",dict(dataset=name,source=seal,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),solver=digest(tree_replay.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
