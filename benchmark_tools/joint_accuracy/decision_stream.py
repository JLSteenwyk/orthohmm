"""J060. Bound feature memory while keeping every family and all global background intact."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from common import digest
from joint_evidence import code, base
import product_replay as earlier
from product_replay import audit, products

stream = audit.stream
batch = stream.batch


def driver():
    return {**earlier.driver(), **code(__file__)}


def predict(state, settings, intervention, limit=150000, compare=None):
    mode = settings[0]["mode"]
    if (mode not in ("seq","phy") or mode!=state.mode or (state.bank is not None)!=(mode=="phy")
            or len(state.tree)!=(2 if mode=="phy" else 0)):
        raise ValueError("Mismatched intervention and source")
    g = state.g
    size = stream.capacity(state.part,state.sp)
    data = {k:np.empty(size,t) for k,t in (("x",np.int32),("y",np.int32),("called",bool),
                                          ("events",np.int32),("probability",float))}
    result = g.copy()
    costs = dict(batches=0,interactions=size,nominations=state.nominations,completion=state.completion)
    diagnostics = {}
    start = total = 0
    for sets in batch.batches(state.part,state.sp,limit):
        d,blocks,z = stream.evidence(state,sets)
        assignment,raw,stats = intervention(d,blocks,z,settings)
        stop = start + len(d.called)
        if not start<stop<=size or stats["edits"]!=assignment.replacements:
            raise ValueError("Invalid interaction or edit count")
        where = slice(start,stop)
        for k,values in (("x",d.tasks.x),("y",d.tasks.y),("called",d.called),
                         ("events",assignment.events),("probability",raw)):
            if values.shape!=d.called.shape:
                raise ValueError("Missing interaction records")
            data[k][where] = values
        if compare is not None and not np.array_equal(z,compare.z[where]):
            raise ValueError("Batch features differ")
        selected = assignment.group!=g
        if (result[selected]!=g[selected]).any():
            raise ValueError("Scope repeated")
        result[selected] = assignment.group[selected]
        if costs["batches"] and set(stats)!=set(diagnostics):
            raise ValueError("Inconsistent assignment reports")
        for field,v in stats.items():
            if field in costs or int(v)!=v or v<0:
                raise ValueError("Unrecognized cost")
            diagnostics[field] = diagnostics.get(field,0)+int(v)
        costs["batches"]+=1
        start = stop
        total+=len(blocks)
        del d,blocks,z,assignment,raw
    if start!=size or total!=int(state.part.wide_ok.sum()):
        raise ValueError("Missing eligible comparison")
    if state.bank is not None:
        state.bank.complete()
        data.update(left=state.tree[0],right=state.tree[1])
    pairs = batch.ancestry.Interactions(data["x"],data["y"])
    up,down = stream.changes(pairs,data["called"],data["events"],len(g))
    data.update(added=up,dropped=down,group=result,prior_group=g,sp=state.sp)
    return data,dict(edits=0,initial=0,ambiguous=0,greedy_splits=0,**costs) | diagnostics


def write_products(dest, before, data, stats):
    group,pairs,counts = products.verify.result(before.source,data)
    if (counts["replaced"]!=stats["edits"] or counts["interactions"]!=stats["interactions"]):
        raise ValueError("Different replacement counts")
    products.save(dest,before,group,pairs)
    products.double_check(dest,before,group,pairs)
    return dict(counts, groups_sha=digest(dest/"groups.txt"),
                pairs_sha=digest(dest/"pairs.tsv") if pairs is not None else "NA")


def compare(folder, d, data, stats, settings, intervention, limit, threads=1):
    state = stream.prepare(folder,d.mode,threads)
    audit.identical(vars(d.scopes),vars(state.part))
    audit.identical({"source":d.source},{"source":state.obs.source})
    alternate,cost = predict(state,settings,intervention,limit,d)
    audit.identical(data,alternate)
    if any(cost.get(k,0)!=v for k,v in stats.items()):
        raise ValueError("Different batch statistics")
    before = products.load(folder,d.mode)
    summaries = []
    for arrays in (data,alternate):
        with TemporaryDirectory(dir=base()/"tmp") as temp:
            complete = dict(arrays,scope=d.scopes.wide,eligible=d.scopes.wide_ok)
            summaries.append(write_products(Path(temp),before,complete,cost))
    if summaries[0]!=summaries[1]:
        raise ValueError("Product identity mismatch")
    return dict(summaries[0],limit=limit,**{k:v for k,v in cost.items() if k not in summaries[0]})
