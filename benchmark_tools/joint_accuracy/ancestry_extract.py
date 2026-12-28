"""J007/J008. Export visible interactions, original calls, guide and event covariates."""
import argparse
import numpy as np

from common import PHY,digest,read,timed
from joint_evidence import base,code,finish,sources,verify
import joint_scores as scoring
from report import table
import witness_extract as prior
import witness_graph as graph
import witness_features as witness
import ancestry_features as evidence
import ancestry_scopes as scope
import ancestry_trees as genealogy


def driver():
    return code(__file__,prior,graph,witness,scoring,evidence,scope,genealogy)


def tree_products(root):
    directory = root/"out"/PHY
    files = [directory/s for s in ("provenance_manifest.json","orthohmm_reconciliation_nodes.tsv",
            "orthohmm_pairwise_orthologs.tsv","species_tree.rooted.nwk")]
    files.extend(sorted((directory/"gene_trees").glob("*.reconciled.nwk")))
    return {str(p.relative_to(root)):digest(p) for p in files}


def prior_calls(root,obs,x,y):
    lookup = {g:i for i,g in enumerate(obs.names)}
    n = len(lookup)
    previous = []
    for r in scoring.tab(root/"out"/PHY/"orthohmm_pairwise_orthologs.tsv"):
        a,b = sorted([lookup[r["gene_a"]],lookup[r["gene_b"]]])
        if a==b or obs.group[a]!=obs.group[b]:
            raise ValueError("Pair outside original root")
        previous.append(a*n+b)
    return np.isin(x.astype(np.int64)*n+y,np.array(previous,np.int64))


def compute(root,mode):
    obs = graph.load_observed(root,mode)
    g,h = obs.group,obs.graph
    scope_map = scope.make(obs)
    stats = scope.counts(scope_map)
    tasks = scope_map.pairs(h.species)
    x,y = tasks.x,tasks.y
    bg = witness.anchors(h,g)
    if mode=="seq":
        original = g[x]==g[y]
        guide = events = None
        saved = {}
    else:
        original = prior_calls(root,obs,x,y)
        guide = genealogy.guide(root,obs)
        valid = scope_map.wide_ok[scope_map.wide]
        events = genealogy.read_events(root,obs,set(obs.source[valid]))
        saved = dict(left=guide.left,right=guide.right)
    values = evidence.gather(mode,obs,bg,x,y,original,guide,events)
    reverse = evidence.gather(mode,obs,bg,y,x,original,guide,events)
    if not np.array_equal(values,reverse):
        raise ValueError("Non-symmetric inputs")
    stats.update(interactions=len(x),called=int(original.sum()),lcas=len(events or {}))
    arrays = dict(group=g,source=obs.source,sp=h.species,x=x,y=y,called=original,z=values,
                  **vars(scope_map),**saved)
    return arrays,stats


def run(dest,root,key):
    src = root/("J002-"+key)
    prior_folder = root/("J004-"+key)
    inputs = [src,prior_folder]
    source = sources(inputs)
    seal,previous = verify(src),verify(prior_folder)
    if (seal["spec"]["key"]!=key or not key.startswith("D") or previous["key"]!=key
            or previous["source"]!=sources([src])):
        raise ValueError("Development only")
    before = driver()
    clock,rows,observed = {},[],{}
    dest.mkdir()
    for view in prior.VIEWS:
        for mode in prior.MODES:
            stem = f"{view}-{mode}"
            path = src/f"{stem}-R138"
            files = prior.observed_inputs(path,mode)
            if files!=previous["observed"][stem]:
                raise ValueError("Different original input")
            if mode=="phy":
                files.update(tree_products(path))
            observed[stem] = files
            with timed(clock,stem):
                data,report = compute(path,mode)
                np.savez_compressed(dest/f"{stem}.npz",**data)
                rows.append(dict(key=key,view=view,mode=mode,**report))
    if before!=driver() or source!=sources(inputs):
        raise ValueError("Changed code or inputs")
    table(dest/"availability.tsv",rows)
    finish(dest,clock,source,before,observed=observed,columns=evidence.FIELDS,key=key)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("key")
    args = parser.parse_args()
    run(base()/args.output,base(),args.key)
