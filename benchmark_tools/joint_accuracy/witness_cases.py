"""J004-J006. Rejoin labeled D records only after label-free extraction."""
from dataclasses import dataclass
import numpy as np

from common import WORKING, read
from joint_audit import input_audit
from joint_evidence import sources,verify
from joint_scores import scientific_output
from witness_extract import VIEWS, observed_inputs
from witness_features import FIELDS
from witness_graph import Candidates


FOLDS = (("D0","D7"), ("D1","D6"), ("D2","D5"), ("D3","D4"))
DEV = tuple(f"D{i}" for i in range(8))


def fold_keys(index):
    if not 0<=index<len(FOLDS):
        raise ValueError("Invalid development fold")
    test = FOLDS[index]
    train = tuple(k for k in DEV if k not in test)
    if len(train)!=6 or len(set(test))!=2 or set(test)&set(train):
        raise ValueError("Fold overlap")
    return train,test


def encode_pairs(pairs,names):
    ids = {g:i for i,g in enumerate(names)}
    n = len(ids)
    result = np.fromiter((min(ids[a],ids[b])*n+max(ids[a],ids[b]) for a,b in pairs),
                         np.int64,count=len(pairs))
    if len(np.unique(result))!=len(pairs):
        raise ValueError("Repeated relationship")
    return np.sort(result)


def pair_code(x,y,n):
    return np.asarray(x,np.int64)*n+y


def pair_label(names,origins,x,y):
    lookup = {}
    ids = np.array([lookup.setdefault(origins[g],len(lookup)) for g in names],np.int32)
    return ids[x]==ids[y]


@dataclass
class Design:
    key: str
    view: str
    mode: str
    sp: np.ndarray
    group: np.ndarray
    atom: np.ndarray
    tasks: Candidates
    z: np.ndarray

    def code(self):
        return pair_code(self.tasks.x,self.tasks.y,len(self.group))

    def cross(self):
        return self.group[self.tasks.x]!=self.group[self.tasks.y]

    def validate(self):
        t = self.tasks
        if (self.sp.shape!=self.group.shape or self.atom.shape!=self.sp.shape or
                self.z.shape!=(len(t.x),len(FIELDS)) or not np.isfinite(self.z).all() or
                t.y.shape!=t.x.shape or t.left.shape!=t.right.shape or
                t.start.shape!=(len(t.left)+1,) or t.start[0]!=0 or
                t.start[-1]!=len(t.x) or (np.diff(t.start)<=0).any() or
                (t.x<0).any() or (t.y>=len(self.group)).any() or (t.x>=t.y).any() or
                (self.sp[t.x]==self.sp[t.y]).any() or
                len(np.unique(self.code()))!=len(t.x)):
            raise ValueError("Malformed interactions")
        a,b = self.group[t.x],self.group[t.y]
        sizes = np.diff(t.start)
        if (not np.array_equal(np.minimum(a,b),np.repeat(t.left,sizes)) or
                not np.array_equal(np.maximum(a,b),np.repeat(t.right,sizes))):
            raise ValueError("Incorrect interaction boundaries")


@dataclass
class Scored:
    design: Design
    founder: np.ndarray
    names: list
    truth: np.ndarray
    calls: np.ndarray
    ancient: np.ndarray
    common: np.ndarray
    rates: dict
    status: dict
    case: object


def design(root,key,view,mode):
    with np.load(root/f"{view}-{mode}.npz",allow_pickle=False) as data:
        t = Candidates(*(data[k] for k in ("left","right","start","x","y")))
        d = Design(key,view,mode,data["sp"],data["group"],data["atom"],t,data["z"])
    d.validate()
    return d


def paths(base,keys):
    return [base/(stage+"-"+key) for key in keys for stage in ("J002","J004")]


def cases(base,expected,mode,full=False):
    src,root = paths(base,[expected])
    seal = verify(root)
    if (seal["source"]!=sources([src]) or seal["key"]!=expected or
            tuple(seal["columns"])!=FIELDS or expected not in DEV):
        raise ValueError("Unregistered record")
    views = []
    for key,item,_,case,common,history in input_audit(src):
        view = item["condition"]
        views.append(view)
        stem = f"{view}-{mode}"
        folder = src/f"{stem}-R138"
        if key!=expected or observed_inputs(folder,mode)!=seal["observed"][stem]:
            raise ValueError("Observed inputs changed")
        d = design(root,key,view,mode)
        names = (folder/"out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
        if set(names)!=case.owners.keys() or len(names)!=len(d.group):
            raise ValueError("Different evaluation universe")
        target = pair_label(names,case.origins,d.tasks.x,d.tasks.y)
        if not full:
            yield d,target
            continue
        groups,relationships = scientific_output(folder,case.owners,mode)
        owners = {case.owners[g]:s for g,s in zip(names,d.sp)}
        if (len(set(owners.values()))!=len(owners) or any(
                owners[case.owners[g]]!=s or groups[g]!=v for g,s,v in zip(names,d.sp,d.group))):
            raise ValueError("Changed partition or taxon")
        yield Scored(d,target,names,encode_pairs(case.truth,names),
                encode_pairs(relationships,names),
                np.array([case.kinds[g] in ("ancient","mixed") for g in names]),
                np.array([g in common for g in names]),history["spec"],
                read(folder/"status.json"),case)
    if tuple(views)!=VIEWS:
        raise ValueError("Missing view")
