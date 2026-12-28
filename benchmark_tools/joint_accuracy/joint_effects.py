"""Paired quantitative simulation readback. Scores never feed into predictions."""
from dataclasses import dataclass
import numpy as np

from joint_scores import grouped
from witness_cases import encode_pairs


def metrics(tp,fp,fn):
    tp,fp,fn = int(tp),int(fp),int(fn)
    if min(tp,fp,fn)<0 or not tp+fp or not tp+fn:
        raise ValueError("Inadmissible or undefined endpoint")
    return dict(tp=tp,fp=fp,fn=fn,precision=tp/(tp+fp),recall=tp/(tp+fn),
                f1=2*tp/(2*tp+fp+fn))


def member(items,universe):
    """Require a sorted lookup universe. Empty arrays are valid."""
    if not len(universe):
        return np.zeros(len(items),np.bool_)
    idx = np.searchsorted(universe,items)
    return universe[np.minimum(idx,len(universe)-1)]==items


@dataclass
class Scope:
    name: str
    tp: int
    fp: int
    fn: int


def verify_projection(obs,groups,added,dropped):
    d = obs.design
    retained = np.setdiff1d(obs.calls,dropped,assume_unique=True)
    updated = np.sort(np.r_[retained,added])
    a,b = divmod(updated,len(groups))
    if (len(np.unique(updated))!=len(updated) or
            (groups[a]!=groups[b]).any() or (d.sp[a]==d.sp[b]).any()):
        raise ValueError("Inconsistent projected pair")
    table = dict(zip(obs.names,groups))
    if d.mode=="seq":
        implied = encode_pairs(grouped(table,obs.case.owners),obs.names)
        if not np.array_equal(implied,updated):
            raise ValueError("Sequence output is not the implied partition")
    elif d.mode=="phy":
        # Never invent a relationship inside an old root, or drop a
        # retained branch call inside a surviving group.
        i,j = divmod(added,len(groups))
        if (d.group[i]==d.group[j]).any():
            raise ValueError("Novel within-tree relationship")
        i,j = divmod(dropped,len(groups))
        if (groups[i]==groups[j]).any() or (d.atom[i]==d.atom[j]).any():
            raise ValueError("Removed protected relationship")
    else:
        raise ValueError("Unexpected prediction mode")
    return updated


class Counter:
    def __init__(self,obs):
        self.obs = obs
        self.n = len(obs.names)
        self.scopes = []
        for v in (obs.calls,obs.truth):
            if (v.ndim!=1 or (np.diff(v)<=0).any() or v.min()<0 or v.max()>=self.n**2 or
                    (v//self.n>=v%self.n).any()):
                raise ValueError("Invalid simulation universe")
        called = self.masks(obs.calls)
        known = self.masks(obs.truth)
        hits = member(obs.calls,obs.truth)
        for tag,w in called.items():
            tp = int(np.count_nonzero(w&hits))
            fp = int(w.sum())-tp
            fn = int(known[tag].sum())-tp
            self.scopes.append(Scope(tag,tp,fp,fn))
        overall = self.scopes[0]
        expected = metrics(overall.tp,overall.fp,overall.fn)
        if any(obs.status[k]!=v for k,v in expected.items()):
            raise ValueError("Control scores do not reproduce")
        self.base = expected
        self.i,self.j = divmod(obs.calls,self.n)

    def masks(self,pairs):
        a,b = divmod(pairs,self.n)
        common,ancient = self.obs.common,self.obs.ancient
        h = ancient[a]|ancient[b]
        return dict(observed=np.ones(len(a),np.bool_),shared=common[a]&common[b],
                    founder=h,other=~h)

    def compare(self,added,dropped):
        obs = self.obs
        for part in (added,dropped):
            a,b = divmod(part,self.n)
            if (part.ndim!=1 or (a>=b).any() or (a<0).any() or (obs.design.sp[a]==obs.design.sp[b]).any()
                    or len(np.unique(part))!=len(part)):
                raise ValueError("Inconsistent updates")
        if member(added,obs.calls).any() or not member(dropped,obs.calls).all():
            raise ValueError("Updates do not match source")
        addtrue = member(added,obs.truth)
        losttrue = member(dropped,obs.truth)
        ad,dr = self.masks(added),self.masks(dropped)
        summary = {}
        for row in self.scopes:
            key = row.name
            correct = int(np.count_nonzero(addtrue&ad[key]))
            wrong = int(ad[key].sum())-correct
            lost = int(np.count_nonzero(losttrue&dr[key]))
            removed = int(dr[key].sum())-lost
            result = metrics(row.tp+correct-lost,row.fp+wrong-removed,row.fn-correct+lost)
            before = metrics(row.tp,row.fp,row.fn)
            prefix = "" if key=="observed" else key+"_"
            for k,v in result.items():
                summary[prefix+k] = v
                if k in ("precision","recall","f1"):
                    summary[prefix+"d_"+k] = v-before[k]
            if key=="observed":
                summary.update(added_tp=correct,added_fp=wrong,lost_tp=lost,removed_fp=removed)
        return summary

    def score(self,action,check=False):
        d = self.obs.design
        t = d.tasks
        h = action.groups
        take = action.added
        added = t.x[take].astype(np.int64)*self.n+t.y[take]
        dropped = self.obs.calls[h[self.i]!=h[self.j]]
        if check:
            verify_projection(self.obs,h,added,dropped)
        return self.compare(added,dropped)

    def scope_limits(self):
        """Deliberately optimistic: ignores every consistency/one-to-one constraint."""
        obs = self.obs
        d = obs.design
        a,b = self.i,self.j
        eligible = d.code()
        across = d.cross()
        within = np.sort(eligible[~across])
        removable = (d.atom[a]!=d.atom[b])&member(obs.calls,within)
        fp = ~member(obs.calls,obs.truth)
        possible = member(eligible[across],obs.truth)
        add = int(possible.sum())
        cut = int((fp&removable).sum())
        caps = metrics(self.base["tp"]+add,self.base["fp"]-cut,self.base["fn"]-add)
        return dict(**self.base,cross=int(across.sum()),possible_add_tp=add,possible_cut_fp=cut,
                    atom_fp=int(((d.atom[a]==d.atom[b])&fp).sum()),
                    outside_fp=self.base["fp"]-cut,outside_fn=self.base["fn"]-add,
                    founder_same_within=int(obs.founder[~across].sum()),
                    founder_diff_within=int((~obs.founder[~across]).sum()),
                    founder_same_across=int(obs.founder[across].sum()),
                    founder_diff_across=int((~obs.founder[across]).sum()),
                    ceiling_p=caps["precision"],ceiling_r=caps["recall"],ceiling_f1=caps["f1"])
