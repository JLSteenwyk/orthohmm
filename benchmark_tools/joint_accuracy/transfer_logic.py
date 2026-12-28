"""Generate choices and authenticated edit lists from CLI products, without labels."""
import numpy as np

import joint_runs as jr
from joint_evidence import code

import ancestry_cases as ancestry
import ancestry_check as check
import ancestry_extract as extract
import ancestry_propose as assignment
import ancestry_scopes as scopes
import ancestry_trees as trees
import numeric_trees as numeric
import remote_dense as dense
import remote_screen as search
import witness_cases as boundary
import witness_extract as witness
import witness_graph as graph
import witness_project as cuts


def driver():
    return code(__file__,ancestry,check,extract,extract.evidence,assignment,assignment.opt,
                scopes,trees,numeric,dense,search,search.engine,boundary,witness,witness.evidence,graph,cuts)


def inputs(folder,mode):
    files = witness.observed_inputs(folder,mode)
    if mode=="phy":
        files.update(extract.tree_products(folder))
    return files


def new_scopes(folder,obs,scope,threads):
    db = search.database(folder/"input",obs.names)
    if not np.array_equal(db.lengths,obs.lengths):
        raise ValueError("Database differs from original")
    h = obs.graph
    # The D screen requested 24 before retaining only the first eight.
    # Keep that shortlist for an exact application of the D policy.
    recipes = tuple(r for r in search.RECIPES if r[:2]==search.PRIMARY[:2])
    keys,_ = search.screen(db,h,scope.wide,threads,recipes)
    codes = keys[search.name(search.PRIMARY)]
    n = len(obs.names)
    hits = search.score(db,h.species,search.both_directions(codes,n),threads)
    accepted = search.nominate(hits,codes,n)
    expanded,ok,overflow = search.expand(scope.wide,accepted,h.species)
    return (scopes.Scopes(scope.wide,expanded,scope.wide_ok,ok,len(accepted),overflow),
            len(hits.pairs))


def primary(folder,mode,obs,scope):
    h,g = obs.graph,obs.group
    pairs = scope.pairs(h.species)
    x,y = pairs.x,pairs.y
    if mode=="phy":
        prior = extract.prior_calls(folder,obs,x,y)
        guide = trees.guide(folder,obs)
        active = scope.wide_ok[scope.wide]
        events = trees.read_events(folder,obs,set(obs.source[active]))
        extra = dict(left=guide.left,right=guide.right)
    else:
        prior = g[x]==g[y]
        events = guide = None
        extra = {}
    z = extract.evidence.gather(mode,obs,witness.evidence.anchors(h,g),x,y,prior,guide,events)
    return dict(group=g,source=obs.source,sp=h.species,x=x,y=y,called=prior,z=z,**extra)


def design(folder,key,view,choice,threads=1):
    mode,stage = choice["mode"],choice["stage"]
    obs = graph.load_observed(folder,mode)
    count = complete = 0
    if stage=="J006":
        a,_ = witness.from_output(obs)
        pairs = graph.Candidates(*(a[k] for k in ("left","right","start","x","y")))
        d = boundary.Design(key,view,mode,a["sp"],a["group"],a["atom"],pairs,a["z"])
        d.validate()
    else:
        if stage not in ("J010","J015"):
            raise ValueError("Unregistered scope")
        scope = scopes.make(obs)
        if stage=="J015":
            scope,count = new_scopes(folder,obs,scope,threads)
        if stage=="J015" and choice["method"]=="augmented":
            a,report = dense.compute(folder,mode,obs,scope,threads)
            complete = report["additional"]
        else:
            a = primary(folder,mode,obs,scope)
        guide = (a["left"],a["right"]) if mode=="phy" else ()
        d = ancestry.Observed(key,view,mode,a["sp"],a["group"],a["source"],scope,
                             ancestry.Interactions(a["x"],a["y"]),a["called"],
                             a["z"][:,:len(ancestry.FIELDS[mode])],guide)
        d.validate()
        d.z = a["z"]
    info = dict(genes=len(d.group),interactions=len(d.z),nominations=count,completion=complete)
    return d,info


def replay(d,previous,width):
    if d.mode!=previous.mode or d.key!=previous.key or d.view!=previous.view:
        raise ValueError("Wrong replay target")
    def same(a,b):
        if not np.array_equal(a,b):
            raise ValueError("Different application-time inputs")
    same(d.group,previous.group)
    same(d.sp,previous.sp)
    same(d.z[:,:width],previous.z[:,:width])
    same(d.code(),previous.code())
    if hasattr(d,"called"):
        same(d.called,previous.called)
        same(d.source,previous.source)
        for field in vars(d.scopes):
            same(getattr(d.scopes,field),getattr(previous.scopes,field))
        for a,b in zip(d.guide,previous.guide,strict=True):
            same(a,b)
    else:
        same(d.atom,previous.atom)
        for name,value in vars(d.tasks).items():
            same(value,getattr(previous.tasks,name))


def apply(d,choice,probability):
    if d.mode!=choice["mode"]:
        raise ValueError("Cannot transfer between modes")
    if choice["stage"]=="J006":
        result, = cuts.project(d,probability,[(choice["cut"],choice["join"])])
        # Reconciled atoms are never altered internally. The readback
        # derives removals from the original complete list of native calls.
        return (dict(group=result.groups,added=np.sort(d.code()[result.added])),
                dict(edits=len(result.splits)+len(result.edges),ambiguous=0,greedy_splits=0))
    if choice["stage"] not in ("J010","J015"):
        raise ValueError("Unregistered intervention")
    geometry = assignment.prepare(d,choice["scope"])
    proposal = assignment.propose(d,geometry,probability,choice["t"],choice["b"])
    n = check.verify(d,geometry,proposal.group,proposal.events)
    if n!=proposal.replacements:
        raise ValueError("Inaccurate history tally")
    new = proposal.called(d.called)
    codes = d.code()
    return (dict(group=proposal.group,events=proposal.events,
                 added=np.sort(codes[new&~d.called]),dropped=np.sort(codes[d.called&~new])),
            dict(edits=n,ambiguous=proposal.ambiguous,greedy_splits=proposal.large))


def evaluate(d,choice,model,fields):
    p = numeric.score(model,d.z,len(fields))
    products,stats = apply(d,choice,p)
    products.update(prior_group=d.group,sp=d.sp,x=d.tasks.x,y=d.tasks.y,probability=p)
    if hasattr(d,"called"):
        products.update(called=d.called)
        if d.mode=="phy":
            products.update(left=d.guide[0],right=d.guide[1])
    else:
        products.update(atom=d.atom)
    return products,stats
