"""R548. Whole-relation induced four-vertex paths, not paths across one guide split."""
import os
import sys

import numpy as np

from teacher_data import Input, validate
from common import HERE, REC, digest, read, write, timed, equivalent
from endpoint_audit import parse
from panel import rows
from report import table
from screen_combine import cache


def vertices(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length()-1
        bits ^= bit


def modules(graph):
    """An induced P4 and its complement are connected. Split on either disconnection."""
    n = len(graph)
    all_bits = (1 << n)-1
    other = [all_bits ^ (v | (1 << i)) for i,v in enumerate(graph)]
    pending = [all_bits]
    while pending:
        block = pending.pop()
        if block.bit_count() < 4:
            continue
        for links in (graph, other):
            component = front = block & -block
            while front and component != block:
                bit = front & -front
                new = links[bit.bit_length()-1] & block & ~component
                component |= new
                front = (front ^ bit) | new
            if block != component:
                pending.extend((block ^ component, component))
                break
        else:
            yield block, other


def roles(graph, block, central, side):
    """For each oriented center b-c count non-adjacent exclusive neighbors a,d."""
    for b in vertices(block):
        vb = graph[b] & block
        for c in vertices(vb):
            vc = graph[c] & block
            left = vb & ~(vc | (1 << c))
            right = vc & ~(vb | (1 << b))
            if not left or not right:
                continue
            count = 0
            for a in vertices(left):
                ways = (right & ~graph[a]).bit_count()
                side[a,b] += ways
                count += ways
            central[b,c] = count


def paths(graph):
    # P4 is self-complementary: its endpoints are central in the complement.
    n = len(graph)
    main, side, far, near = np.zeros((4,n,n), np.int64)
    for block, complement in modules(graph):
        roles(graph, block, main, side)
        roles(complement, block, far, near)
    for center, ends in [(main,side),(far,near)]:
        if not np.array_equal(center, center.T) or center.sum() != ends.sum():
            raise ValueError("Incorrect central or side counts")
    if main.sum() != far.sum():
        raise ValueError("Path counts differ under complementation")
    return main, side+side.T, far, near+near.T


def scan(groups, keys, species):
    n = len(groups)
    a,b = np.divmod(keys,n)
    if (np.any(np.diff(keys) <= 0) or np.any(a >= b) or np.any(a < 0) or np.any(b >= n)
            or np.any(groups[a] != groups[b]) or np.any(species[a] == species[b])):
        raise ValueError("Bad relation or cross-root pairs")
    size = np.bincount(groups)
    if size.max() > 2048:
        raise ValueError("Unexpected input, do not silently skip large roots")
    order = np.argsort(groups, kind="stable")
    offsets = np.r_[0,size.cumsum()]
    pos = np.empty(n, np.int64)
    pos[order] = np.arange(n)-offsets[groups[order]]
    home = groups[a]
    edges = np.argsort(home, kind="stable")
    starts = np.r_[0,np.bincount(home,minlength=len(size)).cumsum()]
    eligible = np.flatnonzero((size >= 4) & (np.diff(starts) >= 3))
    cases = nonempty = 0
    records = []
    for group in eligible:
        members = order[offsets[group]:offsets[group+1]]
        rows_ = edges[starts[group]:starts[group+1]]
        graph = [0]*len(members)
        for u,v in zip(pos[a[rows_]].tolist(),pos[b[rows_]].tolist(),strict=True):
            graph[u] |= 1 << v
            graph[v] |= 1 << u
        main, side, far, near = paths(graph)
        if not main.any():
            continue
        cases += int(main.sum())//2
        nonempty += 1
        x,y = np.nonzero(np.triu(main+side+far+near,1))
        key = members[x].astype(np.int64)*n+members[y]
        records.append(np.stack([key, main[x,y],side[x,y],far[x,y],near[x,y]],axis=1))
    data = np.concatenate(records+[np.empty((0,5),np.int64)])
    data = data[np.argsort(data[:,0])]
    pair, main, side, far, near = data.T
    assigned = (main+side) > 0
    i,j = np.divmod(pair,n)
    same = species[i] == species[j]
    if (np.any(np.diff(pair) <= 0) or np.any(assigned & same) or np.any(assigned & ((far+near)>0))
            or main.sum() != cases or far.sum() != cases or side.sum() != 2*cases or near.sum() != 2*cases
            or not np.array_equal(np.isin(pair,keys), assigned)):
        raise ValueError("Role census does not match original assignments")
    summary = dict(groups=int(np.count_nonzero(size)), largest=int(size.max()), eligible=len(eligible),
                   native=len(keys), genes=n, paths=cases, involved_roots=nonempty,
                   existing=int(assigned.sum()), same_species=int(same.sum()),
                   possible=int((~same & ~assigned).sum()))
    return summary, data

def run(ds,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock, "inputs"):
        d = Input(ds)
        stamp, = (r for r in rows(HERE/"R222_ledger.tsv") if r["dataset"] == ds and r["mode"] == "phy")
        g, pairs, receipts = parse(d,"phy",stamp)
        source = cache(d,"R135","phy")
        if not equivalent(g,source["groups"]) or not np.array_equal(pairs,source["keys"]):
            raise ValueError("Current native set differs from R135")
    with timed(clock, "census"):
        summary, data = scan(g, pairs, d.sp)
        print(summary, flush=True)
        table(dest/"counts.tsv",[summary])
        np.savez_compressed(dest/"paths.npz",data=data)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,clock=clock,
          code=digest(__file__),products=receipts,source=digest(REC/f"results/R135-{ds}/phy.npz"),
          files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
