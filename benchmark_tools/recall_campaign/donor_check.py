"""R939. Verify donor proposals, recompute partitions and check retained graph properties."""
import os
import sys

import numpy as np
from numba import njit
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from bridge_check import rates
from common import digest, timed, write
import donor_trial as src
from endpoint_tables import keyed, values
from family_exchange import fingerprint
from relation_paths import modules
from report import table
from second_opportunities import verified
from validation_register import records


def verify_seeds(a,b,sp,data):
    # Identify changed donor sets via cardinalities of the full contingency, not extrema.
    n = len(sp)
    ac,bc = (g.astype(np.int64) for g in (a.candidate,b.candidate))
    _,idx,sizes = np.unique(ac*n+bc,return_inverse=True,return_counts=True)
    same = sizes[idx.reshape(-1)]
    changed = (same!=np.bincount(ac)[ac]) | (same!=np.bincount(bc)[bc])
    raw = np.setdiff1d(b.pairs[changed[b.pairs//n]],a.pairs)
    m = int(sp.max())+1
    x,y = np.divmod(raw,n)
    taken = np.zeros((n,m),bool)
    u,v = np.divmod(a.pairs,n)
    taken[u,sp[v]] = taken[v,sp[u]] = True
    vacant = ~(taken[x,sp[y]]|taken[y,sp[x]])
    multiple = np.zeros((n,m),np.int32)
    np.add.at(multiple,(x,sp[y]),1)
    np.add.at(multiple,(y,sp[x]),1)
    single = (multiple[x,sp[y]]==1)&(multiple[y,sp[x]]==1)
    starts = dict(raw=raw,slots=raw[vacant],unique=raw[vacant & single])
    if set(data)!={"raw","slots","unique","vacant","open","path_only"}:
        raise ValueError("Incomplete alternatives")
    for label,extra in data.items():
        key = {"open":"raw","path_only":"slots","vacant":"slots"}.get(label,label)
        if (extra.dtype!=np.int64 or extra.ndim!=1 or
                not np.array_equal(np.intersect1d(starts[key],extra),extra) or
                (label in ("raw","slots") and not np.array_equal(starts[key],extra))):
            raise ValueError("Invalid eligibility")
    return {k:len(v) for k,v in starts.items()}


@njit
def union(groups,add):
    """Canonical class order by smallest A group, including isolated members."""
    n = len(groups)
    label = np.arange(n,dtype=np.int64)
    for code in add:
        a,b = groups[code//n],groups[code%n]
        while label[a]!=a:
            a = label[a]
        while label[b]!=b:
            b = label[b]
        label[max(a,b)] = min(a,b)
    for i in range(n):
        label[i] = label[label[i]]
    return label[groups]


@njit
def triple_check(link,sp,lca,changes):
    # Directly inspect every wedge at both endpoints. A triple with two
    # new edges is counted twice here, once per directed edge incidence.
    visits,bad = 0,0
    for m in range(len(changes)):
        for j in (0,1):
            x,y = changes[m,j],changes[m,1-j]
            for z in range(len(sp)):
                if y==z or not link[x,z] or link[y,z]:
                    continue
                visits += 1
                root = lca[sp[x],sp[y]]
                inner = lca[sp[y],sp[z]]
                if root==inner or lca[root,inner]!=root:
                    bad += 1
    return visits,bad


def topology(sp,keys,extra,lca,check_triples):
    """Connected components at gene level, irrespective of A or B memberships."""
    n = len(sp)
    graph = coo_matrix((np.ones(len(keys),np.uint8),np.divmod(keys,n)),shape=(n,n)).tocsr()
    nblocks,component = connected_components(graph,directed=False)
    graph = graph+graph.T
    order = np.argsort(component,kind="stable")
    limits = np.r_[0,np.cumsum(np.bincount(component,minlength=nblocks))]
    blocks = component[extra//n]
    changed = np.argsort(blocks,kind="stable")
    cuts = np.r_[0,np.cumsum(np.bincount(blocks,minlength=nblocks))]
    high,visits,violations,verified_edges = 0,0,0,0
    for i in np.unique(blocks):
        genes = order[limits[i]:limits[i+1]]
        high = max(high,len(genes))
        if high>32768:
            raise ValueError("Oversize block")
        sub = graph[genes].tocoo()
        local = np.zeros((len(genes),len(genes)),bool)
        local[sub.row,np.searchsorted(genes,sub.col)] = True
        bitmap = [int.from_bytes(r.tobytes(),"little") for r in np.packbits(local,axis=1,bitorder="little")]
        if next(modules(bitmap),None) is not None:
            raise ValueError("Not an orthology graph")
        ids = extra[changed[cuts[i]:cuts[i+1]]]
        ij = np.searchsorted(genes,np.divmod(ids,n)).T
        if not local[ij[:,0],ij[:,1]].all():
            raise ValueError("Missing additions")
        verified_edges += len(ij)
        seen,wrong = triple_check(local,sp[genes],lca,ij)
        visits += seen
        violations += wrong
    if verified_edges!=len(extra) or check_triples and violations:
        raise ValueError("Invalid triple or addition")
    return dict(components=len(np.unique(blocks)),largest=high,checked=verified_edges,
                incidences=visits,incompatible=violations)


def incidence(r,keys):
    hit = r.eligible & np.isin(r.keys,keys)
    if r.name=="VGNC":
        allowed = np.zeros(r.n,bool)
        allowed[list(r.vgnc)] = True
        a,b = np.divmod(keys,r.n)
        negative = set()
        for i in np.flatnonzero(allowed[a]&allowed[b]):
            x,y = a[i],b[i]
            if (r.vgnc[x]!=r.vgnc[y] and r.vgnc[x] in r.species_labels[r.sp[y]]
                    and r.vgnc[y] in r.species_labels[r.sp[x]]):
                negative.add(int(keys[i]))
        rows = [(int(hit.sum()),len(negative),int((~hit).sum()))]
        unique = len(negative|set(r.keys[hit]))
    else:
        rows = []
        for i in range(len(r.families)):
            f = r.fi==i
            rows.append(tuple(np.count_nonzero(f&m) for m in
                              (hit&r.positive,hit&~r.positive,~hit&r.positive)))
        unique = len(np.unique(r.keys[hit]))
    return rows,unique


def run(label):
    dest = src.budget(label,"R939")
    clock,checks = {},[]
    with timed(clock,"read"):
        d,a,b,lca,source = src.origin()
        path,ticket,receipt = verified("R938",d.name)
        if (ticket["sources"]!=source or ticket["lock"]!=src.op.LOCK or
                ticket["code"]!=digest(src.__file__) or ticket["algorithm"]!=digest(src.op.__file__)):
            raise ValueError("Different inputs or procedure")
        with np.load(path/"sets.npz") as f:
            data = {k:f[k] for k in f.files}
        initial = verify_seeds(a,b,d.sp,data)
        audit = keyed(records("R938_audit"),"rule")
        scores = keyed(records("R938_scores"),"rule","endpoint")
        units = keyed(records("R938_units"),"rule","endpoint","unit")
        if len(audit)!=6 or len(scores)!=18 or len(units)!=120:
            raise ValueError("Incomplete score grid")
    with timed(clock,"check"):
        references = src.src.response.dataset("qfo")
        if references.ids!=d.ids or not np.array_equal(d.sp,references.sp):
            raise ValueError("Wrong references")
        original = {r.name:incidence(r,a.pairs) for r in references.refs}
        for rule,extra in data.items():
            row = audit[rule,]
            groups = np.unique(union(a.groups,extra),return_inverse=True)[1].reshape(-1)
            calls = np.union1d(a.pairs,extra)
            fact = dict(proposals=initial["raw"],occupied=initial["raw"]-initial["slots"],
                        multi=initial["slots"]-initial["unique"],added=len(extra),additions=fingerprint(extra),
                        membership=fingerprint(groups),pair_hash=fingerprint(calls))
            if any(row[k]!=str(v) for k,v in {**fact,**src.design(groups,calls,d.sp)}.items()):
                raise ValueError("Different derived product")
            info = {} if rule in ("raw","slots") else topology(d.sp,calls,extra,lca,rule!="path_only")
            for r in references.refs:
                old,n = original[r.name]
                new,m = incidence(r,calls)
                delta = m-n
                after = rates(r.name,new)
                result = scores[rule,r.name]
                if (values(result)!=after or int(result["added_scored_keys"])!=delta
                        or int(result["unscored"])!=len(calls)-m):
                    raise ValueError("Different scores or exposures")
                for i,pair in enumerate(zip(old,new,strict=True)):
                    cell = units[rule,r.name,str(i)]
                    for key,counts in zip(("old_",""),pair):
                        if tuple(int(cell[key+k]) for k in ("tp","fp","fn"))!=counts:
                            raise ValueError("Different family contributions")
                checks.append(dict(rule=rule,endpoint=r.name,**fact,**info,scored=delta,
                              precision=after[0],recall=after[1],f1=after[2]))
    table(dest/"checks.tsv",checks)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],code=digest(__file__),
          clock=clock,prior=receipt,files={"checks.tsv":digest(dest/"checks.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
