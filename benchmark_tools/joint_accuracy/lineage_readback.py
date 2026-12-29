"""J052. Reconstruct the lineage tests from dictionaries and check paired movements."""
from collections import Counter, defaultdict
from itertools import combinations, product

import numpy as np

import lineage_project as study
from lineage_project import rules, ex, gate
from scope_review import reg, review
from joint_scores import tab


def split_support(taxa, before, after, direct, distance):
    result = 4
    for group in set(before):
        parent = [i for i, g in enumerate(before) if g == group]
        children = defaultdict(lambda: defaultdict(list))
        for i in parent:
            children[after[i]][taxa[i]].append(i)
        if len(children) <= 1:
            continue
        rates = {}
        for i, j in combinations(parent, 2):
            if taxa[i] != taxa[j]:
                key = tuple(sorted((taxa[i], taxa[j])))
                rate = distance[tuple(sorted((i,j)))]
                if rates.setdefault(key, rate) != rate:
                    raise ValueError("Conflicting species background")
        valid = [d for d in rates.values() if d >= 0]
        cuts = np.percentile(valid, (50,75)) if len(valid) >= 3 else [np.inf]*2
        for a, b in combinations(children.values(), 2):
            def strongest(x, y):
                return max(0., max(direct[tuple(sorted(p))] for p in product(x,y)))
            support = 0
            for s, t in combinations(sorted(set(a).intersection(b)), 2):
                level = 1
                cross = max(strongest(a[s], b[t]), strongest(b[s], a[t]))
                if min(strongest(a[s], a[t]), strongest(b[s], b[t])) > cross:
                    level = 2 + sum(rates[s,t] >= c for c in cuts)
                support = max(support, level)
            result = min(result, support)
    return result


def independently(d, block, group, events, audit):
    """Use J050's separate full solves, observed calls, and explicit taxon/copy lists."""
    m, idx = block.members, block.index
    old, proposed, taxa = d.group[m], group[m], d.sp[m]
    up = down = 0
    a, b = block.x, block.y
    changed = (events[idx] >= 0) != d.called[idx]
    if audit["direction"] == "add" and audit["structure"] == "join" and audit["overlap"] == "separate":
        up = 1
        if np.array_equal(changed, (old[a] != old[b]) & (proposed[a] == proposed[b])):
            up = 2
            joined = {proposed[i] for i in a[changed]}
            if all(max(Counter(taxa[proposed == g]).values()) == 1 for g in joined):
                up = 3
    if (audit["direction"] == "drop" and audit["structure"] == "split"
            and (proposed[a[changed]] != proposed[b[changed]]).all()):
        def lookup(key):
            col = rules.evidence.dense.FIELDS[d.mode].index(key)
            return {tuple(sorted((x,y))):float(v) for x,y,v in zip(a,b,d.z[idx,col],strict=True)}
        down = split_support(taxa, old, proposed, lookup("self_relative"), lookup("filled_background"))
    exact = int(audit["profile_exact"] == audit["second_exact"] == "1")
    if exact != int(audit["concur"] == "both") or changed.sum() != int(audit["edits"]):
        raise ValueError("J050 comparison changed")
    return up, down, exact


def allowed(levels, policy):
    up, down, concur = levels
    join = policy["add"] in tuple("CPS"[:up]) and (concur or not policy["agree_add"])
    split = policy["drop"] in tuple("RHWQ"[:down]) and (concur or not policy["agree_drop"])
    return bool(join or split)


def records(root, mode, meta, folder):
    refs = {"R138", meta["base"]["policy"], meta["reference"]["policy"]}
    return dict(decisions=reg.unique(tab(folder/"decisions.tsv"), ("key","view","policy")),
                audits=reg.unique(tab(root/f"J050-{mode}/evidence.tsv"), ("key","view","block")),
                previous=reg.unique((r for r in tab(root/f"J047-{mode}/R138_histories.tsv")
                                     if r["policy"] in refs), ("policy","key","view")))


def check_case(root, d, folder, route, meta, ledger):
    plan, decision = meta["base"], meta["reference"]
    pair, prior, _ = route
    mode, key, view = d.mode, d.key, d.view
    with np.load(ex.filename(folder,key,view), allow_pickle=False) as f:
        names = f["names"].tolist()
        groups, events, keep, levels, ids = (f[k] for k in ("groups","events","accept","levels","blocks"))
    ev, parent, original = ex.sample(prior,key,view,mode)
    if (names != list(meta["decisions"]) or not np.array_equal(ids,ev.blocks)
            or levels.shape != (len(ids),3) or levels.dtype != np.int8
            or keep.shape != (len(names),len(ids)) or keep.dtype != bool
            or groups.shape != (len(names),len(d.group)) or events.shape != (len(names),len(d.called))):
        raise ValueError("Incomplete held decisions")
    blocks = gate.assignment.prepare(d, "linked")
    method = ex.selected.app.method(plan)
    scores = {k:ex.nest.read(ex.mix.score_file(q,key,view,k), len(d.called))
              for k,q in zip(("profile",method),pair,strict=True)}
    p = ex.project.method_scores(scores,plan["method"],len(d.called))
    w = gate.assignment.opt.affinity(p,d.called,plan["t"],plan["b"])
    labels = np.load(prior/f"{key}-{view}-counts.npy", allow_pickle=False)
    with np.load(ex.filename(root/f"J046-{mode}",key,view), allow_pickle=False) as f:
        i, = np.flatnonzero(f["names"] == decision["policy"])
        previous = f["groups"][i], f["events"][i]
        retained = f["accept"][i]
    for j, i in enumerate(ids):
        entry = ledger["audits"].pop((key,view,str(i)))
        value = independently(d, blocks[i], parent, original, entry)
        if not np.array_equal(levels[j],value) or int(entry["retained"]) != retained[j]:
            raise ValueError("Support levels or J047 veto differ")
    def gain(e):
        call = np.where(e == -2,d.called,e >= 0)
        return (int(w[call].sum())-int(w[d.called].sum()))/gate.assignment.opt.SCALE
    assigned = {plan["policy"]:(parent,original), decision["policy"]:previous}
    refs = {k:plan[k] for k in ("method","scope","t","b")}
    profile = {name:dict(key=key,view=view,mode=mode,**refs,replaced=int(n),gain=gain(e))
               for (name,(_,e)),n in zip(assigned.items(),(len(ids),retained.sum()),strict=True)}
    movements = {}
    for j,name in enumerate(names):
        spec = meta["decisions"][name]
        selected = np.array([bool(allowed(a,spec)) for a in levels], bool)
        if not np.array_equal(keep[j],selected):
            raise ValueError("Different veto")
        g, e = d.group.copy(), np.full_like(original,-2)
        for i in ids[selected]:
            block = blocks[i]
            g[block.members] = parent[block.members]
            e[block.index] = original[block.index]
        if not np.array_equal(e,events[j]) or not np.array_equal(g,groups[j]):
            raise ValueError("Substituted or incomplete edit")
        assigned[name] = g,e
        profile[name] = ledger["decisions"].pop((key,view,name))
        movements[name] = (labels[selected].sum(0), labels[selected & ~retained].sum(0)
                         + labels[retained & ~selected].sum(0)[[2,3,0,1]])
        added = int(np.sum(selected & (levels[:,0] > 0)))
        reg.exact(profile[name], dict(initial=len(ids),replaced=int(selected.sum()),joins=added,
                  splits=int(selected.sum())-added,rejected=int((~selected).sum()),gain=gain(e),
                  changed=int(movements[name][0].sum())))
    return assigned, profile, p, movements


def evaluate(root, obs, folder, route, meta, ledger):
    d, plan = obs.design, meta["base"]
    assigned, profile, p, movements = check_case(root,d,folder,route,meta,ledger)
    policies = dict(R138=dict(method="none",b=0.,t=.5), **dict.fromkeys(assigned,plan))
    rows = list(review.earlier.evaluate(obs,policies,assigned,profile,{plan["method"]:p}))
    for r in rows[:3]:
        old = ledger["previous"].pop((r["policy"],d.key,d.view))
        if any(str(v)!=old[k] for k,v in r.items()):
            raise ValueError("Control changed")
    def calls(row):
        e = assigned[row["policy"]][1]
        return np.where(e == -2,d.called,e >= 0)
    truth = ex.changes.member(d.code(),obs.truth)
    prior = calls(rows[2])
    relative = []
    for row in rows[3:]:
        diff = review.delta(row, rows[2], calls(row), prior, truth)
        for obj, counts in zip((row,diff),movements[row["policy"]],strict=True):
            if any(obj[k] != v for k,v in zip(ex.ACTIONS,counts,strict=True)):
                raise ValueError("Changes disagree with individually labeled scopes")
        relative.append(diff)
    return rows, relative
