"""R922. Read archived trees on a shared guide; open labels after forming all products."""
import os
import sys
from types import SimpleNamespace

import numpy as np

import ancestral_bridges as alg
from common import HERE, REC, WORKING, PHY, PIN, SPEED, digest, frozen, labels, read, read_groups, task_cpus, timed, write
import copy_demand as demand
import copy_guides
import copy_responses as response
from exchange_qfo import design, scope
from family_exchange import Product, fingerprint
from panel import rows
from report import table
from scores import Outcome
from search_contrast import checkpoint
import second_opportunities as evidence
from validation_register import records


def validate_build():
    # Imports here include the frozen recovery reader, not the pre-recovery control.
    response.runner.setup()
    panel = digest(SPEED/"head35/panel/freeze.json")
    transfer = digest(SPEED/"head35/verify36/transfer.json")
    if (panel,transfer)!=(PIN["panel_sha256"],PIN["transfer_sha256"]):
        raise ValueError("Changed control or transfer freeze")
    return dict(recovery=digest(HERE/"R138_frozen.json"),panel=panel,transfer=transfer)


def sources():
    path = frozen("qfo")/"out"/WORKING/"high_sensitivity_checkpoint"
    raw = path/"gene_names.txt"
    names = raw.read_text().splitlines()
    idx = {g:i for i,g in enumerate(names)}
    species = np.load(path/"gene_to_species.npy", allow_pickle=False)
    d = SimpleNamespace(name="qfo",ids=idx,n=len(idx),sp=species)
    if len(idx)!=len(names) or len(species)!=len(idx) or min(species)<0:
        raise ValueError("Invalid input index")
    fp = evidence.artifact("R003","qfo","trace.npz")
    sha = read(fp.parent/"verified.json")["checkpoint"]
    primary = checkpoint(path, sha)
    catalog = demand.checked("R789")
    products = []
    signature = {"primary":sha,"genes":digest(raw),"species":fingerprint(species)}
    for tag, policy, module in (("R812","observed",response.runner), ("R822","no_large",copy_guides)):
        folder = catalog/policy/WORKING
        meta, = records("R795_plans",policy=policy)
        clusters = folder/demand.original.CANDIDATES
        target = demand.checked(tag)
        if digest(clusters)!=meta["partition"]:
            raise ValueError("Donor or anchor input changed")
        candidate = labels(read_groups(clusters,d.ids),d.n)
        membership, pairs, receipt = response.read_phy(d, tag, policy, module.__file__)
        if tag=="R812":
            guide = digest(target/"out"/PHY/response.runner.tree.FILES[0])
            if response.protocol.reference()["full"]!=(len(pairs),response.signature(pairs)):
                raise ValueError("Altered R138")
        else:
            description, = records("R822_guides")
            if (digest(target/"out"/PHY/response.runner.tree.FILES[0])!=guide
                    or description["result_guide"]!=guide or meta["partition"]!=description["partition"]
                    or description["donor"]!="observed" or len(pairs)!=int(description["ortholog_pairs"])):
                raise ValueError("Different guide or donor")
        signature[tag] = receipt
        products.append(Product(candidate, membership, pairs))
    signature["guide"] = guide
    nodes = target/"out"/PHY/response.runner.tree.FILES[3]
    return d, products, primary, nodes, signature, int(description["trees"])


def assess(ref, anchor, state, count):
    old = Outcome(ref,pairs=anchor.pairs)
    row, = records("R668_scores",configuration="OrthoHMM2-Phy",arm="recovery",endpoint=ref.name)
    for k in ("precision","recall","f1","tp","fp","fn"):
        if old.summary[k]!=float(row[k]):
            raise ValueError("Original scores")
    result = Outcome(ref,pairs=state.pairs)
    movement = result.change(old)
    previous, current = scope(old),scope(result)
    unknown = count-len(current-previous)
    if unknown<0 or not previous<=current or movement["removed_fp"] or movement["lost_tp"]:
        raise ValueError("Not an additive change")
    units = []
    for i,(before,after) in enumerate(zip(old.counts,result.counts,strict=True)):
        units.append(dict(unit=i,tp=int(after[0]),fp=int(after[1]),fn=int(after[2]),
                          old_tp=int(before[0]),old_fp=int(before[1]),old_fn=int(before[2])))
    return dict(**result.summary,**movement,unscored=len(state.pairs)-len(current),
                added_unscored=unknown,added_scored_keys=len(current-previous)), units


def run(label):
    if (label.split("-")[1]!="qfo" or task_cpus()!=1 or digest(HERE/"ANCESTRAL_BRIDGES.md")!=alg.LOCK):
        raise ValueError("Protocol or allocation")
    pins = validate_build()
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d,(a,b),primary,nodes,signature,expected = sources()
    products, audit, scores, units = {}, [], [], []
    with timed(clock,"events"):
        items = list(alg.build(rows(nodes),d.ids,a,b,d.sp,primary))
    with timed(clock,"products"):
        initial = design(a.groups,a.pairs,d.sp)
        for label, added, stats in items:
            if stats["trees"]!=expected:
                raise ValueError("Unexpected tree census")
            state = alg.combine(a,b,added,d.sp)
            products[label] = state
            final = design(state.groups,state.pairs,d.sp)
            if (final["groups"]>initial["groups"] or final["singletons"]>initial["singletons"]
                    or final["calls"]-initial["calls"]!=stats["added"]):
                raise ValueError("Broken group or pair census")
            audit.append(dict(rule=label, **stats, **final, **{"old_"+k:v for k,v in initial.items()},
                              membership=fingerprint(state.groups), pair_hash=response.signature(state.pairs)))
        if tuple(products)!=alg.RULES:
            raise ValueError("Incomplete grid")
    with timed(clock,"scoring"):
        view = response.dataset("qfo")
        if d.ids!=view.ids or not np.array_equal(d.sp,view.sp):
            raise ValueError("Different label projection")
        for label, state in products.items():
            for r in view.refs:
                summary, families = assess(r,a,state,len(state.pairs)-len(a.pairs))
                scores.append(dict(rule=label,endpoint=r.name,**summary))
                units.extend(dict(rule=label,endpoint=r.name,**unit) for unit in families)
    for name,data in (("audit",audit),("scores",scores),("units",units)):
        table(dest/(name+".tsv"),data)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          routing=digest(alg.__file__),protocol=alg.LOCK,clock=clock,pins=pins,inputs=signature,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
