"""R935. Independent verification of two-track context eligibility and assignments."""
from collections import Counter,defaultdict
from itertools import chain

import numpy as np

from family_exchange import fingerprint
from reference import packed


def restore(g,sp,reciprocal,leader):
    n = len(g)
    x,y = np.divmod(reciprocal,n)
    if np.any(x>=y) or np.any(x<0) or np.any(sp[x]==sp[y]):
        raise ValueError("Invalid reciprocal contact")
    top = np.full((n,int(sp.max())+1),-1,np.int32)
    top[x,sp[y]]=y
    top[y,sp[x]]=x
    if np.count_nonzero(top>=0)!=2*len(x) or fingerprint(top)!=leader:
        raise ValueError("Reciprocal fingerprint")
    nominated = np.union1d(packed(g[x],g[y],n),np.unique(g).astype(np.int64)*(n+1))
    return top,nominated


def verify_shapes(g,sp,nominated,contexts):
    """Represent single and double incidence by Python integer sets, including taxa beyond 64."""
    n = len(g)
    flags = [(0,0)]*(int(g.max())+1)
    width = int(sp.max())+1
    cells,sizes = np.unique(g.astype(np.int64)*width+sp,return_counts=True)
    for idx,count in zip(cells.tolist(),sizes.tolist()):
        i,t = divmod(idx,width)
        if flags[i] is None:
            continue
        single,double = flags[i]
        if count>=3:
            flags[i]=None
        elif count==2:
            flags[i]=single,double|(1<<t)
        else:
            flags[i]=single|(1<<t),double
    qualified = []
    for key in nominated.tolist():
        a,b = divmod(key,n)
        if flags[a] is None or flags[b] is None:
            continue
        s,t = flags[a]
        u,v = flags[b] if a!=b else (0,0)
        if not ((t&(u|v)) or (v&(s|t))) and (t|v|(s&u)).bit_count()>=3:
            qualified.append(key)
    if not np.array_equal(qualified,contexts):
        raise ValueError("Context disagreement")


def strong_graph(adjacency,vertices):
    """Exhaustively check connectivity after loss of any one duplicated taxon."""
    for omit in vertices:
        pending = vertices-{omit}
        reached = {pending.pop()}
        while pending:
            keep = {x for x in pending if adjacency[x]&reached}
            if not keep:
                return False
            reached.update(keep)
            pending.difference_update(keep)
    return True


def certify(genes,side,sp,group,leaders):
    signs = {i:int(i in side) for i in genes}
    taxa = defaultdict(list)
    for x in genes:
        taxa[int(sp[x])].append(x)
    if (not side or not side<=signs.keys() or min(signs.values())!=0 or
            any(len(set(signs[x] for x in bucket))!=len(bucket) for bucket in taxa.values())):
        raise ValueError("Invalid assignment")
    replicated = {t for t,v in taxa.items() if len(v)==2}
    partners = defaultdict(Counter)
    votes = 0
    for a in genes:
        for b in leaders[a].tolist():
            if b not in signs:
                continue
            if signs[a]!=signs[b]:
                raise ValueError("Contradicted track")
            partners[int(sp[a])][int(sp[b])]+=1
            votes+=int(a<b and group[a]!=group[b])
    singles = taxa.keys()-replicated
    lowest = min((len(set(partners[t])&replicated) for t in singles),default=2)
    if lowest==0 or len(replicated)<3:
        raise ValueError("Unverified placement")
    one = {t:set(partners[t])&replicated for t in replicated}
    root = {min(replicated)}
    while len(root)<len(replicated):
        extra = set(chain.from_iterable(one[i] for i in root))-root
        if not extra:
            raise ValueError("Disconnected")
        root.update(extra)
    if lowest==1 or not strong_graph(one,replicated):
        return 1,votes
    two = {t:{s for s in one[t] if partners[t][s]==2} for t in replicated}
    return 2+int(strong_graph(two,replicated)),votes


def inspect(g,sp,top,data):
    n=len(g)
    index = np.argsort(g,kind="stable")
    offsets = np.r_[0,np.bincount(g).cumsum()]
    def members(k):
        return index[offsets[k]:offsets[k+1]].tolist()
    cases = data["context"]
    start = data["offsets"]
    if (len(start)!=len(cases)+1 or start[0]!=0 or start[-1]!=len(data["first"])
            or (np.diff(start)<0).any() or len(data["decisions"])!=len(cases)):
        raise ValueError("Track offsets")
    cells = {}
    for j,(k,(strength,cross)) in enumerate(zip(cases.tolist(),data["decisions"].tolist())):
        l,r = start[j:j+2]
        if not strength:
            if l!=r:
                raise ValueError("Rejected track retained")
            continue
        a,b = divmod(k,n)
        genes = members(a)+(members(b) if a!=b else [])
        left = set(data["first"][l:r].tolist())
        if len(left)!=r-l or certify(genes,left,sp,g,top)!=(strength,cross):
            raise ValueError("Different track support")
        cells[j]=(a,b,strength,cross,left,genes)
    return cells


def reconstruct(g,admitted,rule):
    eligible = defaultdict(list)
    threshold = {"exchange":3,"both":3,"one":2,"connected":1,"split":4}[rule]
    for j,(a,b,strength,w,_,_) in admitted.items():
        if a!=b and strength>=threshold:
            eligible[a].append((w,j))
            eligible[b].append((w,j))
    top = {}
    for i,rows in eligible.items():
        rows.sort(reverse=True)
        if len(rows)==1 or rows[0][0]>rows[1][0]:
            top[i]=rows[0][1]
    used = set()
    chosen = set()
    for j,(a,b,_,_,_,_) in admitted.items():
        if a!=b and top.get(a)==j and top.get(b)==j:
            chosen.add(j)
            used.update((a,b))
    if rule in ("both","split"):
        chosen.update(j for j,(a,b,k,_,_,_) in admitted.items() if a==b and k==3 and a not in used)
    out = g.astype(np.int64)
    for j in chosen:
        a,b,_,_,left,genes = admitted[j]
        out[genes]=a
        out[list(left)]=a+len(g)
    return np.array(sorted(chosen),np.int64),np.searchsorted(np.unique(out),out)
