"""J044. Observed evidence for each whole, changed scope. No reference inputs."""
from dataclasses import dataclass

import numpy as np

import ancestry_check as check
import remote_dense as dense


LEVELS = ((.5,.5),(.8,.2),(.95,.05))
BASE = ("copies_per_taxon","taxon_coverage","fraction_repeated","peak_copy_fraction",
        "old_groups","new_groups","largest_old","largest_new","old_overlap","new_overlap",
        "old_positive","new_positive","unchanged_positive","fraction_changed","incident","peak_degree")
STAT = ("min","lower","mean","sd","opposes","extreme")
SIGNAL = ("self_relative","filled_rivals","rescored_max_gap","filled_same","filled_weaker",
          "filled_two_copies","filled_both_seen","filled_excess","filled_max_rival_gap",
          "filled_missing_weight","filled_residual")
TREE = ("gene_tree","speciation","duplication","uncertain","multiple_overlap","mapping_conflict",
        "support","guide_distance","relative_guide_distance","same_source","tree_relative")


def signals(mode):
    if mode not in ("seq","phy"):
        raise ValueError("Unregistered mode")
    return SIGNAL+(TREE if mode=="phy" else ())


def columns(mode):
    side = ("fraction","incident","peak","inside","mean_difference","peak_difference",
            "disagree","single_exposure","both_repeated")
    side+=tuple(f"{k}_{c}" for k in ("profile","second","weaker") for c in STAT)
    side+=tuple(f"{k}_{c}" for k in signals(mode) for c in ("mean","min","max"))
    if mode=="phy":
        side+=("new_event_diversity","largest_new_event")
    return tuple(prefix+"_"+c for prefix in ("add","drop") for c in side)


FIELDS = {mode:BASE+columns(mode) for mode in ("seq","phy")}


@dataclass
class Evidence:
    features: np.ndarray
    blocks: np.ndarray
    counts: np.ndarray
    unopposed: np.ndarray
    consensus: np.ndarray

    def validate(self,mode):
        n = len(self.blocks)
        if (self.features.shape!=(n,len(FIELDS[mode])) or not np.isfinite(self.features).all()
                or self.blocks.shape!=(n,) or self.blocks.dtype.kind!="i" or np.any(self.blocks<0)
                or np.any(np.diff(self.blocks)<=0) or self.counts.shape!=(n,) or self.counts.dtype.kind!="i"
                or np.any(self.counts<1) or self.unopposed.dtype.kind!="b" or self.unopposed.shape!=(n,)
                or self.consensus.dtype.kind!="b" or self.consensus.shape!=(n,len(LEVELS))
                or np.any(self.consensus[:,1:]&~self.consensus[:,:-1])):
            raise ValueError("Invalid scope evidence")
        return self


def directions(old,p,q):
    if len(old)==0 or old.dtype.kind!="b" or old.shape!=p.shape or p.shape!=q.shape:
        raise ValueError("Empty or unmatched changed links")
    # Compare drop probabilities directly: 1 - .95 is not exactly .05.
    yes = not np.where(old,(p>=.95)|(q>=.95),(p<=.05)|(q<=.05)).any()
    agree = [np.where(old,(p<=lo)&(q<=lo),(p>=hi)&(q>=hi)).all() for hi,lo in LEVELS]
    return yes,agree


def layout(group,sp):
    # How many groups, and how many distinct groups cover a species?
    codes,copy = np.unique(group,return_inverse=True)
    sizes = np.bincount(copy)
    membership = copy.astype(np.int64)*(int(sp.max())+1)+sp
    shared = len(np.unique(membership))-len(np.unique(sp))
    return len(codes),sizes.max()/len(sp),shared/len(sp)


def degree(x,y,n):
    c = np.bincount(np.concatenate((x,y)),minlength=n)
    return np.count_nonzero(c)/n,c.max()/(n-1)


def support(a):
    return (a.min(),np.quantile(a,.1),a.mean(),a.std(),(a<.5).mean(),(a<.1).mean())


def side(mode,sel,b,z,p,q,code,prior,copies,add):
    if not sel.any():
        return [0.]*(len(columns(mode))//2)
    idx,x,y = b.index[sel],b.x[sel],b.y[sel]
    u,v = (p[idx],q[idx]) if add else (1-p[idx],1-q[idx])
    diff = np.abs(u-v)
    out = [sel.mean(),*degree(x,y,len(b.members)),(prior[x]==prior[y]).mean(),
           diff.mean(),diff.max(),((u>=.5)!=(v>=.5)).mean(),((copies[x]==1)|(copies[y]==1)).mean(),
           ((copies[x]>1)&(copies[y]>1)).mean(),*support(u),*support(v),*support(np.minimum(u,v))]
    values = z[idx]
    out.extend(np.stack((values.mean(axis=0),values.min(axis=0),values.max(axis=0)),axis=1).ravel())
    if mode=="phy":
        if add:
            _,n = np.unique(code[idx],return_counts=True)
            out.extend([len(n)/len(idx),n.max()/len(idx)])
        else:
            out.extend([0.,0.])
    return out


def collect(d,blocks,proposed,p,q,z=None):
    mode = d.mode
    n = check.verify(d,blocks,proposed.group,proposed.events)
    matrix = d.z if z is None else z
    expected = dense.FIELDS[mode]
    if (n!=proposed.replacements or matrix.shape!=(len(d.called),len(expected))
            or not np.isfinite(matrix).all() or any(x.shape!=d.called.shape
            or not ((x>=0.)&(x<=1.)).all() for x in (p,q))):
        raise ValueError("Mismatched scores or features")
    z = matrix[:,[expected.index(k) for k in signals(mode)]].astype(np.float64,copy=False)
    taxa = int(d.sp.max())+1
    edit,counts,guard,agree,features = [],[],[],[],[]
    for j,b in enumerate(blocks):
        idx,m = b.index,b.members
        if not len(idx) or proposed.events[idx[0]]==-2:
            continue
        old,new = d.called[idx],proposed.events[idx]>=0
        changed = old!=new
        links = idx[changed]
        keep,levels = directions(old[changed],p[links],q[links])
        edit.append(j)
        counts.append(len(links))
        guard.append(keep)
        agree.append(levels)
        sp = d.sp[m]
        size = np.bincount(sp)
        u = np.count_nonzero(size)
        left,lpeak,lshared = layout(d.group[m],sp)
        right,rpeak,rshared = layout(proposed.group[m],sp)
        row = [len(m)/u,u/taxa,np.count_nonzero(size>1)/u,size.max()/len(m),left,right,
               lpeak,rpeak,lshared,rshared,old.mean(),new.mean(),(old&new).mean(),changed.mean(),
               *degree(b.x[changed],b.y[changed],len(m))]
        for added in (True,False):
            sel = (new&~old) if added else (old&~new)
            row.extend(side(mode,sel,b,z,p,q,proposed.events,d.group[m],size[sp],added))
        features.append(row)
    if len(edit)!=n:
        raise ValueError("Missing scope")
    return Evidence(np.array(features,float).reshape(n,len(FIELDS[mode])),np.array(edit,np.int32),
            np.array(counts,np.int32),np.array(guard,bool),np.array(agree,bool).reshape(n,len(LEVELS))
            ).validate(mode)
