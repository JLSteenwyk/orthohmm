"""R787. Descriptive comparisons of group containment, never native pair scores."""
from itertools import combinations,product

import numpy as np

from broad_report import SEEDS,SIZES
from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records,check


POLICIES = ("ordinary","broad","no_large")
STAGES = ("refined","candidates")
METRICS = ("present","other","retained","fraction","groups","singletons","fragmented","merged")
SOURCES = ("observed","branch","sampling","large_copy","other_branch")


def validate(row):
    p,n,t = [int(row[k]) for k in ("present","other","positive")]
    if not (0<=p<=t and n>=0 and t>0 and p+n>0 and int(row["groups"])>=1):
        raise ValueError("Invalid containment counts")
    check(row["retained"],p/t,"retained")
    check(row["fraction"],p/(p+n),"fraction")
    if (row["policy"]!="broad" and int(row["large"])) or bool(int(row["large"]))!=bool(int(row["large_genes"])):
        raise ValueError("Inconsistent large-copy tally")


def balance(a,b,move):
    total = 0
    for first,kind in (("positive","present"),("other","other")):
        lost,new = [int(move[first+"_"+k]) for k in ("lost","new")]
        retained = int(a[kind])-lost
        if min(retained,new,lost)<0 or retained+new!=int(b[kind]):
            raise ValueError("Incorrect transition")
        total += lost+new
    if bool(total)==(a["pairs_sha"]==b["pairs_sha"]):
        raise ValueError("Identical hash but nonempty change or vice versa")


def population():
    source = keyed(records("R786_bindings"),"seed","taxa")
    data = keyed(records("R786_layers"),"seed","taxa","stage","policy")
    moved = keyed(records("R786_moves"),"seed","taxa","stage","before","after")
    n = len(SEEDS)*len(SIZES)
    if len(source)!=n or len(data)!=n*6 or len(moved)!=n*6:
        raise ValueError("Incomplete matrix")
    for seed in map(str,SEEDS):
        ref, = records("R703_studies",seed=seed,taxa="48")
        for size in SIZES:
            tag = (seed,str(size))
            if source[tag]["default"]!=("broad" if size>=50 else "ordinary"):
                raise ValueError("Wrong natural branch")
            for policy in POLICIES:
                a,b = [data[(*tag,k,policy)] for k in STAGES]
                for row in (a,b):
                    validate(row)
                    if row["positive"]!=ref["pairs"]:
                        raise ValueError("Changed shared denominator")
                if (any(int(a[k])>int(b[k]) for k in ("present","other")) or
                        int(a["groups"])<int(b["groups"])):
                    raise ValueError("Expansion did not conserve source membership")
            for stage in STAGES:
                for first,last in combinations(POLICIES,2):
                    balance(data[(*tag,stage,first)],data[(*tag,stage,last)],
                            moved[(*tag,stage,first,last)])
    return data


def split(small,broad,deleted):
    a,b,c = (np.asarray(v,float) for v in (small,broad,deleted))
    if a.shape!=b.shape or b.shape!=c.shape or a.shape[-1]!=2:
        raise ValueError("Expected matched 49 and 50 rows")
    observed = b[...,1]-a[...,0]
    across = (b-a).mean(axis=-1)
    sampling = ((a[...,1]-a[...,0])+(b[...,1]-b[...,0]))/2
    copy = (b-c).mean(axis=-1)
    other = (c-a).mean(axis=-1)
    if (not np.allclose(observed,across+sampling,atol=1.e-12,rtol=0)
            or not np.allclose(across,copy+other,atol=1.e-12,rtol=0)):
        raise ValueError("Does not decompose")
    return dict(zip(SOURCES,(observed,across,sampling,copy,other),strict=True))


def summary(values,draw):
    low,high = np.quantile(values[draw].mean(axis=1),[.025,.975])
    return dict(n=len(values),mean=values.mean(),low=low,high=high,
                negative=int((values<0).sum()),positive=int((values>0).sum()))


def decompose(data):
    draw = np.random.default_rng(61785).integers(len(SEEDS),size=(20_000,len(SEEDS)))
    for stage,field in product(STAGES,METRICS):
        key = dict(stage=stage,field=field)
        values = {p:np.array([[float(data[str(seed),str(n),stage,p][field]) for n in SIZES]
                              for seed in SEEDS]) for p in POLICIES}
        terms = split(*(values[p][:,1:3] for p in POLICIES))
        for part,column in terms.items():
            yield dict(**key,comparison="49_to_50",term=part,**summary(column,draw))
        for j,n in enumerate(SIZES):
            for part,(before,after) in zip(("branch","large_copy","other_branch"),
                        (("ordinary","broad"),("no_large","broad"),("ordinary","no_large")),strict=True):
                delta = values[after][:,j]-values[before][:,j]
                yield dict(**key,comparison=str(n),term=part,**summary(delta,draw))


def confirm(data):
    old = keyed(records("R706_scores",scope="shared48",mode="seq",arm="control"),"seed","taxa")
    if len(old)!=32:
        raise ValueError("Missing original score")
    for seed,n in product(SEEDS,SIZES):
        before = old[str(seed),str(n)]
        row = data[str(seed),str(n),"refined","ordinary" if n<50 else "broad"]
        for field,source in (("positive","positives"),("present","tp"),("other","fp"),("groups","groups"),
                             ("singletons","singletons"),("merged","merged"),("fragmented","fragmented"),
                             ("fraction","precision"),("retained","recall")):
            check(row[field],before[source],field)


def run():
    data = population()
    confirm(data)
    table(HERE/"R787_effects.tsv",list(decompose(data)))


if __name__=="__main__":
    run()
