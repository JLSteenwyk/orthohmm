"""R626. Certify the completion with independent per-split induced graphs."""
import os
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

import speciation_closure as model
from common import REC, HERE, PHY, read, digest, timed, write
from panel import rows
from reference import Dataset, contains
from relay_capacity import prior
from report import table
from scores import Outcome
from screen_inparalogs import addition


def connected(sp,guide,required,full,skeleton):
    n = len(sp)
    if not (contains(full,required).all() and contains(required,skeleton).all()
            and np.all(np.diff(full)>0) and np.all(np.diff(np.sort(skeleton))>0)):
        raise ValueError("Not an extension by a subforest")
    x,y = np.divmod(full,n)
    if np.any(x<0) or np.any(x>=y) or np.any(sp[x]==sp[y]):
        raise ValueError("Invalid product")
    branches = guide[sp[x],sp[y]]
    vertices = [np.divmod(a,n) for a in (required,skeleton)]
    # At each split require every emitted contact to be forced even by
    # the skeleton. Count every possible forced contact from the full graph.
    for node,children in reversed(model.check_guide(guide,int(sp.max())+1)):
        a,b = children
        membership = guide[node,sp]==node
        left,right = guide[a,sp]==a,guide[b,sp]==b
        if np.any(left&right) or not np.array_equal(left|right,membership):
            raise ValueError("Invalid partition of taxa")
        mask = branches==node
        count = int(mask.sum())
        if not (left[x[mask]]!=left[y[mask]]).all():
            raise ValueError("Not the assigned split")
        stats = []
        for u,v in vertices:
            take = membership[u]&membership[v]
            edges = csr_matrix((np.ones(take.sum(),np.int8),(u[take],v[take])),shape=(n,n))
            m,lab = connected_components(edges,directed=False)
            expected = np.bincount(lab[left],minlength=m) @ np.bincount(lab[right],minlength=m)
            if expected!=count or np.any(lab[x[mask]]!=lab[y[mask]]):
                raise ValueError("Missing or invented contact")
            stats.append((int(take.sum()),m-n+int(membership.sum())))
        if stats[0][1]!=stats[1][1] or stats[1][0]+stats[1][1]!=membership.sum():
            raise ValueError("Not spanning the restricted reference")
        yield dict(node=node,genes=int(membership.sum()),components=stats[1][1],
                   edges=stats[0][0],basis=stats[1][0],cross=count)


def layer(d):
    directory,proof = prior("R625",d.name)
    meta = read(directory/"verified.json")
    if (meta["code"]!=digest(model.__file__) or
        meta["inputs"]["guide"]!=digest(d.out/PHY/"species_tree.rooted.nwk") or
        meta["inputs"]["native"]!=digest(REC/f"results/R135-{d.name}/phy.npz")):
        raise ValueError("Unverified receipt")
    return model.cache(d,"R625","relation"),proof


def run(ds,dest):
    model.validate()
    clock = {}
    dest.mkdir()
    with timed(clock,"inputs"):
        d = model.Input(ds)
        guide = model.mapping(d)
        old = model.cache(d,"R135","phy")
        proposed,ticket = layer(d)
        extra = proposed["extra"]
        full = np.sort(np.r_[old["keys"],extra])
    with timed(clock,"independent"):
        census = list(connected(d.sp,guide,old["keys"],full,proposed["tree"]))
        table(dest/"check.tsv",census)
    with timed(clock,"triples"):
        earlier,parent = prior("R550",ds)
        q = model.cache(d,"R550","roles")["missing"]
        triplets = q[q[:,6]+q[:,7]>0,0]
        # Equality with the local incompatible triple rule applies to this
        # frozen family graph; it need not hold for an arbitrary proposed graph.
        if (not np.array_equal(extra,triplets) or
                read(earlier/"verified.json")["tree"]!=digest(d.out/PHY/"species_tree.rooted.nwk")):
            raise ValueError("Different R550 conflict inventory")
        del q
    with timed(clock,"score"):
        data = Dataset(ds)
        if d.ids!=data.ids or not np.array_equal(d.sp,data.sp):
            raise ValueError("Changed gene order")
        scores = []
        for ref in data.refs:
            if ref.qfo:
                base = Outcome(ref,pairs=old["keys"])
                result = addition(ref,base,extra)
                direct = Outcome(ref,pairs=full)
                if direct.fp!=result.fp or not np.array_equal(direct.pred,result.pred):
                    raise ValueError("Addition did not reproduce")
                control, = (v for v in rows(HERE/"R551_capacity.tsv")
                              if v["scope"]=="conflict" and v["endpoint"]==ref.name)
                if any(result.summary[k]!=float(control[k]) for k in ("tp","fp","fn","precision","recall","f1")):
                    raise ValueError("Earlier score mismatch")
            else:
                base = result = Outcome(ref,groups=old["groups"])
            scores.append(dict(endpoint=ref.name,native=ref.qfo,matched_triples=True,
                    added_calls=len(extra),**result.summary,**result.change(base)))
        table(dest/"effects.tsv",scores)
    model.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
        code=digest(__file__),computed=ticket,triples=parent,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2])
