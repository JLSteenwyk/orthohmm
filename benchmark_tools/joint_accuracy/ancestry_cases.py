"""J007/J008. Associate simulation labels only after scope, features and calls are sealed."""
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from common import WORKING,read
from joint_audit import input_audit
from joint_effects import member
from joint_evidence import sources,verify
from joint_scores import scientific_output
from witness_cases import DEV,Scored,encode_pairs,pair_code,pair_label
from witness_extract import VIEWS,observed_inputs
from ancestry_extract import tree_products
from ancestry_features import FIELDS
from ancestry_scopes import Scopes


class Interactions(NamedTuple):
    x: np.ndarray
    y: np.ndarray


@dataclass
class Observed:
    key: str
    view: str
    mode: str
    sp: np.ndarray
    group: np.ndarray
    source: np.ndarray
    scopes: Scopes
    tasks: Interactions
    called: np.ndarray
    z: np.ndarray
    guide: tuple

    def code(self):
        return pair_code(self.tasks.x,self.tasks.y,len(self.sp))

    def domain(self,scope):
        g,ok = self.scopes.choose(scope)
        x,y = self.tasks
        return ok[g[x]]&(g[x]==g[y])

    def validate(self):
        x,y = self.tasks
        n = len(self.sp)
        if (self.sp.ndim!=1 or self.group.shape!=(n,) or self.source.shape!=(n,) or
                len(x)!=len(y) or (x>=y).any() or (x<0).any() or (y>=n).any() or
                self.called.shape!=x.shape or self.called.dtype!=np.bool_ or
                self.z.shape!=(len(x),len(FIELDS[self.mode])) or not np.isfinite(self.z).all() or
                np.any(self.sp[x]==self.sp[y]) or len(np.unique(self.code()))!=len(x) or
                not self.domain("linked").all() or
                np.any(self.called&(self.group[x]!=self.group[y]))):
            raise ValueError("Invalid observed interactions")
        if self.mode=="phy":
            if (len(self.guide)!=2 or len(self.guide[0])!=self.sp.max() or
                    not np.array_equal(self.called,self.z[:,FIELDS["phy"].index("original_pair")])):
                raise ValueError("Phy inputs disagree")
        elif self.guide or not np.array_equal(self.called,self.group[x]==self.group[y]):
            raise ValueError("Seq inputs disagree")
        for k in (self.group,self.source):
            lut = np.empty(k.max()+1,dtype=np.int32)
            lut[k] = self.scopes.local
            if not np.array_equal(lut[k],self.scopes.local):
                raise ValueError("Split input source")


def load_design(folder,key,view,mode):
    with np.load(folder/f"{view}-{mode}.npz",allow_pickle=False) as a:
        guide = (a["left"],a["right"]) if mode=="phy" else ()
        s = Scopes(a["local"],a["wide"],a["local_ok"],a["wide_ok"],int(a["links"]),int(a["overflow"]))
        d = Observed(key,view,mode,a["sp"],a["group"],a["source"],s,Interactions(a["x"],a["y"]),
                     a["called"],a["z"],guide)
    d.validate()
    return d


def paths(root,keys):
    return [root/f"{prefix}-{key}" for key in keys for prefix in ("J002","J004","J008b")]


def cases(root,key,mode):
    src,prev,folder = paths(root,[key])
    seal = verify(folder)
    if (seal["source"]!=sources([src,prev]) or key not in DEV or seal["key"]!=key or
            tuple(seal["columns"][mode])!=FIELDS[mode]):
        raise ValueError("Unexpected scope products")
    seen = []
    for test,item,_,case,common,history in input_audit(src):
        view = item["condition"]
        stem = f"{view}-{mode}"
        source = src/f"{stem}-R138"
        files = observed_inputs(source,mode)
        if mode=="phy":
            files.update(tree_products(source))
        if test!=key or files!=seal["observed"][stem]:
            raise ValueError("Prediction source changed")
        d = load_design(folder,key,view,mode)
        groups,calls = scientific_output(source,case.owners,mode)
        cp = source/"out"/WORKING/"high_sensitivity_checkpoint"
        names = (cp/"gene_names.txt").read_text().splitlines()
        n = len(names)
        if set(names)!=case.owners.keys() or n!=len(d.sp):
            raise ValueError("Unexpected observation set")
        owners = {case.owners[g]:s for g,s in zip(names,d.sp)}
        if (len(owners)!=len(set(owners.values())) or
                any(owners[case.owners[g]]!=s or groups[g]!=v for g,s,v in zip(names,d.sp,d.group))):
            raise ValueError("Different species or group")
        predicted = encode_pairs(calls,names)
        encoded = d.code()
        covered = d.scopes.wide_ok[d.scopes.wide[predicted//n]]
        if (not np.array_equal(np.sort(encoded[d.called]),predicted[covered])
                or not np.array_equal(d.called,member(encoded,predicted))):
            raise ValueError("Prior call mismatch")
        seen.append(view)
        yield Scored(d,pair_label(names,case.origins,*d.tasks),names,encode_pairs(case.truth,names),
                 predicted,np.array([case.kinds[g] in ("ancient","mixed") for g in names]),
                 np.array([g in common for g in names]),history["spec"],
                 read(source/"status.json"),case)
    if tuple(seen)!=VIEWS:
        raise ValueError("Missing view")


def strata(d):
    """Assignment made without inspecting true labels."""
    x,y = d.tasks
    prior = d.group[x]==d.group[y]
    if d.mode=="seq":
        return np.where(prior,"reported","new_link")
    same = d.source[x]==d.source[y]
    def flag(name):
        return d.z[:,FIELDS["phy"].index(name)]>0
    return np.select([~same&~prior,~same,~flag("gene_tree"),flag("multiple_overlap"),
                      flag("duplication"),flag("uncertain")],
                     ["new_link","recovery","bypass","multiple_overlap",
                      "single_overlap","uncertain"],default="speciation")


def target(obs):
    if obs.design.mode=="seq":
        return obs.founder
    return member(obs.design.code(),obs.truth)
