from io import StringIO

import numpy as np
import pytest
from Bio import Phylo

from graft import ancestral_table
import root_sensitivity as model


def tree(s):
    return Phylo.read(StringIO(s+";"),"newick")


def slow(raw,ids,sp,lca):
    # Independently root on every edge and explicitly label every MRCA.
    n = len(sp)
    adj = {v:set() for v in raw.find_clades()}
    for u in adj:
        for v in u.clades:
            adj[u].add(v)
            adj[v].add(u)
    if len(adj[raw.root])==2:
        a,b = adj.pop(raw.root)
        adj[a].remove(raw.root)
        adj[b].remove(raw.root)
        adj[a].add(b)
        adj[b].add(a)
    depth = [len(set(v))-1 for v in lca]
    grid, costs = [], []
    for left in adj:
        for right in adj[left]:
            if id(left)>=id(right):
                continue
            result = np.zeros((n,n,2),int)
            def walk(u,v):
                if u is None:
                    parts = [walk(left,right),walk(right,left)]
                elif u.is_terminal():
                    return [ids[u.name]],sp[ids[u.name]],0,0
                else:
                    parts = [walk(x,u) for x in adj[u] if x!=v]
                genes = sum((p[0] for p in parts),[])
                taxon = sp[genes[0]]
                for g in genes[1:]:
                    taxon = lca[taxon,sp[g]]
                outside = len(set(sp[genes]))==sum(len(set(sp[p[0]])) for p in parts)
                dup = not outside or any(taxon==p[1] for p in parts)
                if len(parts)==2:
                    for a in parts[0][0]:
                        for b in parts[1][0]:
                            result[a,b] = result[b,a] = (not dup,outside)
                return (genes,taxon,int(dup)+sum(p[2] for p in parts),
                        sum(p[3]+max(0,depth[p[1]]-depth[taxon]-int(not dup)) for p in parts))
            costs.append(walk(None,None)[-2:])
            grid.append(result)
    d,l = min(costs)
    min_combined = min(map(sum,costs))
    use = np.array([[a==d and b==l,a==d and b<=l+2,a==d,a+b<=min_combined+1] for a,b in costs])
    return np.stack([np.sum(np.stack(grid)[i],axis=0) for i in use.T],axis=-1),use.sum(axis=0)


@pytest.mark.parametrize("newick,sp",[
    ("((a,b),(c,d))",[0,1,2,3]), ("((a,b),c,(d,e))",[0,0,1,2,3]),
    ("((a,b),c,(d,e))",[3,2,3,2,3]), ("(a,b,c,d,e)",[0,1,2,3,1]),
    ("((c,d),(a,b),e)",[0,1,1,2,2]), ("(a,b)",[2,2]),
    ("((a,(b,c)),(d,(e,f)),(g,h))",[0,2,0,1,3,0,1,1])])
def test_orientation_counts_equal_exhaustive(newick,sp):
    ids = {chr(97+i):i for i in range(len(sp))}
    lca = ancestral_table(tree("((A,B),(C,D))"),dict(enumerate("ABCD")))
    raw = tree(newick)
    expected,totals = slow(raw,ids,np.array(sp),lca)
    result,denom,audit = model.score(raw,ids,np.array(sp),lca)
    assert np.array_equal(denom,totals)
    assert np.array_equal(result[:,:,:4],expected[:,:,0,:])
    assert np.array_equal(result[:,:,4:],expected[:,:,1,:])
    assert audit["tested"]>=1


def test_suboptimal_original_root_rejected():
    lca = ancestral_table(tree("((A,B),(C,D))"),dict(enumerate("ABCD")))
    with pytest.raises(ValueError,match="not optimal"):
        model.score(tree("(a,(b,(c,d)))"),{x:i for i,x in enumerate("abcd")},np.arange(4),lca)
