"""R311. Restricted nominations and exact local HMM path evidence for unequal-length matches."""
import numpy as np
from numba import njit,get_thread_id,get_num_threads,prange

import profile_nominate as library
from orthohmm.search import profile_spans as span
from common import timed
from scope import composition

pe = library.bank.pe
WORD = np.array([0,1,3,4,6,7],np.int32)
CAP = 192
BEST = 4
MINIMUM = 24


@njit(cache=True)
def eligible(q,t):
    a,b = min(q,t),max(q,t)
    return a>=MINIMUM and 3*a>=b and 10*a<=9*b


def representatives(g,sp,lengths):
    sizes,rich,_,_ = composition(g,sp)
    keep = (sizes[g]<=200)&(rich[g]<=sp.max(initial=0))
    q = np.flatnonzero(keep)
    q = q[np.lexsort((q,lengths[q],g[q]))]
    _,start,count = np.unique(g[q],return_index=True,return_counts=True)
    middle = np.repeat(lengths[q[start+count//2]],count)
    ordered = q[np.lexsort((q,np.abs(lengths[q]-middle),g[q]))]
    return ordered[np.arange(len(q))-np.repeat(start,count)<2].astype(np.int32)


@njit(cache=True,parallel=True)
def proposals(query,seq,off,length,models,src,g,mask,starts,owner,pos):
    """Frequent keys were dropped in indexing. Rank collinearity, then total support."""
    indices = np.full((len(query),BEST),-1,np.int32)
    weights = np.zeros((len(query),BEST),np.int64)
    state = np.zeros((get_num_threads(),len(models),6),np.int32)
    for i in prange(len(query)):
        q = query[i]
        st = state[get_thread_id()]
        used = 0
        for j in range(length[q]-mask[-1]):
            k = library.word(seq,off[q]+j,mask)
            if k<0:
                continue
            for p in range(starts[k],starts[k+1]):
                t = owner[p]
                if g[q]==src[t] or not eligible(length[q],models[t]):
                    continue
                if not st[t,0]:
                    st[used,5] = t
                    used += 1
                elif j==st[t,1]:
                    continue
                elif pos[p]>st[t,2] and abs(j-st[t,1]-pos[p]+st[t,2])<=8:
                    st[t,3] += 1
                    st[t,4] = max(st[t,4],st[t,3])
                else:
                    st[t,3] = 0
                st[t,0] += 1
                st[t,1],st[t,2] = j,pos[p]
        for j in range(used):
            t = st[j,5]
            value = np.int64(st[t,4])*2147483648+st[t,0]
            for h in range(5):
                st[t,h] = 0
            for r in range(BEST):
                if value>weights[i,r] or (value==weights[i,r] and t<indices[i,r]):
                    for col in range(BEST-1,r,-1):
                        indices[i,col] = indices[i,col-1]
                        weights[i,col] = weights[i,col-1]
                    indices[i,r],weights[i,r] = t,value
                    break
    return indices,weights


def word_candidates(g,db,profiles,query):
    encode = library.prefilter
    def reduce(seq):
        return encode._remap_flat(seq,encode.REDUCED_ALPHA,len(seq))
    length = profiles["length"]
    tok,starts,owner,pos,removed = library.index(reduce(profiles["seq"]),profiles["offset"],length,WORD,CAP)
    del tok
    idx,vote = proposals(query,reduce(db.flat_sequences),db.offsets,db.lengths,length,profiles["source"],
                         g,WORD,starts,owner,pos)
    i,j = np.nonzero(idx>=0)
    return query[i],idx[i,j],vote[i,j]


def leader_candidates(g,db,profiles,h,query):
    n = len(g)
    idx = np.full(int(g.max())+1,-1,np.int32)
    idx[profiles["source"]] = np.arange(len(profiles["length"]),dtype=np.int32)
    selected = np.zeros(n,bool)
    selected[query] = True
    x = np.repeat(np.arange(n,dtype=np.int32),np.diff(h.offsets))
    y = h.target
    chunks = []
    for a,b in ((x,y),(y,x)):
        chosen = np.flatnonzero(selected[a]&(g[a]!=g[b])&(idx[g[b]]>=0))
        q,t = a[chosen],idx[g[b[chosen]]]
        first,second = db.lengths[q],profiles["length"][t]
        small,large = np.minimum(first,second),np.maximum(first,second)
        use = (small>=MINIMUM)&(3*small>=large)&(10*small<=9*large)
        chunks.append((q[use].astype(np.int64)*n+t[use],h.score[chosen[use]]))
    k,w = [np.concatenate(z) for z in zip(*chunks)]
    key,start = np.unique(k,return_inverse=True)
    strength = np.zeros(len(key),float)
    np.maximum.at(strength,start,w)
    a,b = np.divmod(key,n)
    order = np.lexsort((b,-strength,a))
    _,first,count = np.unique(a[order],return_index=True,return_counts=True)
    keep = order[np.arange(len(a))-np.repeat(first,count)<BEST]
    return a[keep].astype(np.int32),b[keep].astype(np.int32),strength[keep]


def candidates(g,sp,db,profiles,h):
    n = len(sp)
    q = representatives(g,sp,db.lengths)
    a,b,w = word_candidates(g,db,profiles,q)
    x,y,z = leader_candidates(g,db,profiles,h,q)
    key,ix = np.unique(np.r_[a,x].astype(np.int64)*n+np.r_[b,y],return_inverse=True)
    genes,models = np.divmod(key,n)
    support = np.zeros(len(key),float)
    support[ix[len(a):]] = z
    votes = np.zeros(len(key),np.int64)
    votes[ix[:len(a)]] = w
    return dict(q=genes.astype(np.int32),p=models.astype(np.int32),leader=support,words=votes)


@njit(cache=True,parallel=True)
def paths(emissions,off,length,seq,insert,transition,flat,qoff,qlen,q,p,matrix):
    direct = np.zeros((len(q),6),np.int64)
    reverse = np.zeros_like(direct)
    for i in prange(len(q)):
        a,b = q[i],p[i]
        gene = flat[qoff[a]:qoff[a]+qlen[a]]
        start,stop = off[b],off[b]+length[b]
        direct[i] = span._span_one(emissions[start:stop],insert,transition,gene,0)
        # For a single-sequence model use the same BLOSUM62 emissions and
        # unknown-residue treatment as build_profiles_batch, without a whole-DB PSSM.
        profile = np.zeros((len(gene),20),np.int8)
        for j in range(len(gene)):
            if gene[j]<20:
                profile[j] = matrix[gene[j]]
        reverse[i] = span._span_one(profile,insert,transition,seq[start:stop],0)
    return direct,reverse


def heuristic(raw,length,space):
    lam,k = pe.get_ka_params("BLOSUM62")
    return k*length.astype(float)*space*np.exp(-lam*raw.astype(float))


def score(z,profiles,emissions,db,g,sp,cpu,clock):
    p,q = z["p"],z["q"]
    offs,lengths = profiles["offset"],profiles["length"]
    trans = profiles["transition"]
    insert = np.full(20,-1,np.int8)
    args = (emissions,insert,trans,offs,lengths,db,np.column_stack((p,q)))
    with timed(clock,"band"):
        band = pe._score_profile_pairs(*args,64,cpu) if len(q) else np.zeros(0,np.int32)
    with timed(clock,"local"):
        raw = pe._score_profile_pairs(*args,0,cpu) if len(q) else np.zeros(0,np.int32)
        if np.any(raw<band):
            raise ValueError("Local alignment weaker than its subset")
        spaces = np.bincount(sp,weights=db.lengths)
        e = heuristic(raw,lengths[p],spaces[sp[q]])
        take = e<.05
        counts = dict(tested=len(q),changed=int((raw!=band).sum()),traced=int(take.sum()),
                      standard=int((heuristic(band,lengths[p],spaces[sp[q]])<1e-4).sum()),
                      relaxed=int((e<1e-4).sum()))
    z = {k:v[take] for k,v in z.items()}
    p,q = z["p"],z["q"]
    with timed(clock,"span"):
        a,b = paths(emissions,offs,lengths,profiles["seq"],insert,trans,
                    db.flat_sequences,db.offsets,db.lengths,q,p,pe.get_matrix("BLOSUM62"))
        if not np.array_equal(a[:,0],raw[take]):
            raise ValueError("Path inconsistent with native score")
        size,taxa,_,masks = composition(g,sp)
        u,v = g[q],profiles["source"][p]
        if np.any(u==v):
            raise ValueError("Self nomination")
        overlap = np.any(masks[u]&masks[v],axis=1)
        z.update(src=u,target=v,full=a,reverse=b,ordinary=band[take],ql=db.lengths[q],pl=lengths[p],
                 e=e[take],all_e=heuristic(a[:,0],lengths[p],spaces.sum()),
                 reverse_e=heuristic(b[:,0],db.lengths[q],spaces[sp[q]]),
                 overlap=overlap,copy_free=(size[u]==taxa[u])&(size[v]==taxa[v]))
    return z,counts


def profile_data(g,sp,db):
    bank = library.bank
    source,clusters,_ = bank.select(g,sp)
    models = pe.build_cluster_profiles(clusters,db.ids,db,"BLOSUM62",1,min_cluster_size=2,
        gene_to_species=sp,min_species_count=2,sequence_weighting=bank.WEIGHT)
    ids,packed = pe._pack_profiles(models)
    if packed is None:
        raise ValueError("No profile eligible")
    length,offset,emissions,consensus,insert,trans = packed
    if not np.all(insert==-1):
        raise ValueError("Unexpected insertion model")
    return dict(offset=offset,length=length,source=source[ids],seq=consensus,transition=trans),emissions
