"""Local topology and copy-placement evidence; no reference annotations."""
from collections import defaultdict
from itertools import combinations
import numpy as np


def depths(tree,names):
    width=len(names)
    matrix=np.full((width,width),-1,np.int32)
    for node,depth in tree.depths(unit_branch_lengths=True).items():
        taxa=[names[leaf.name] for leaf in node.get_terminals()]
        region=np.ix_(taxa,taxa)
        matrix[region]=np.maximum(matrix[region],int(depth))
    if matrix.min()<0:
        raise ValueError("Missing species")
    return matrix


def fits(left,right,depth):
    if not left or not right or left&right:
        return False
    a,b=sorted(left),sorted(right)
    separation=depth[np.ix_(a,b)].max()
    return min(depth[np.ix_(a,a)].min(),depth[np.ix_(b,b)].min())>separation


def contrast(a,b,k,sp,sim,depth):
    a,b=np.asarray(a),np.asarray(b)
    l,r=a[sp[a]!=k],b[sp[b]!=k]
    u,v=a[sp[a]==k],b[sp[b]==k]
    copies=np.r_[u,v]
    lset,rset=set(sp[l]),set(sp[r])
    prefer_l=fits(lset|{k},rset,depth)
    prefer_r=fits(lset,rset|{k},depth)
    close=sim[np.ix_(u,v)]
    # Every copy must have at least one good counterpart on the other side.
    same=np.r_[close.max(axis=1),close.max(axis=0)]
    lm=sim[np.ix_(copies,l)].max(axis=1,initial=0.)
    rm=sim[np.ix_(copies,r)].max(axis=1,initial=0.)
    lead=(lm-rm if prefer_l else rm-lm) if prefer_l!=prefer_r else np.full(len(copies),-1.)
    # If the improper side is pure k, there is no remaining branch to move it from.
    # Return a separate flag so it cannot receive support by an empty comparison.
    both=bool(len(l) and len(r))
    return (len(copies),both,prefer_l!=prefer_r,fits(lset,rset,depth),
            np.min(same),np.min(same-np.maximum(lm,rm)),
            lead.min() if both else -1.,min(len(lset),len(rset)))


FORMAT=[("keys","i8"),("ncopies","i4"),("both","?"),("placed","?"),("partial","?"),
        ("same","f4"),("recent","f4"),("assignment","f4"),("breadth","i4"),("binary","?")]


def observations(nodes,ids,genes,sp,roots,depth,sim):
    n=len(sp)
    children=defaultdict(list)
    local={int(g):i for i,g in enumerate(genes)}
    species=sp[genes]
    records=[]
    for node in nodes:
        if node.parent_node_id:
            children[node.parent_node_id].append([local[ids[g]] for g in node.genes])
        if node.event=="leaf":
            continue
        groups=children.pop(node.node_id)
        if node.species_overlap_count!=1:
            continue
        for left,right in combinations(groups,2):
            x,y=species[left],species[right]
            z=set(x)&set(y)
            # Polytomies are represented to verify event coverage but are
            # never proposed. Their extra child may hold the repeated taxon.
            if len(z)==1 and len(groups)==2:
                feature=contrast(left,right,next(iter(z)),species,sim,depth)
            else:
                if len(groups)==2:
                    raise ValueError("Missing duplicate")
                feature=(0,False,False,False,0.,-1.,-1.,0)
            for i in genes[left]:
                for j in genes[right]:
                    if sp[i]!=sp[j] and roots[i]==roots[j]:
                        records.append((int(min(i,j))*n+max(i,j),*feature,len(groups)==2))
    return np.array(records,dtype=FORMAT)
