"""R1007. Run this file in an OrthoHMM environment; no benchmark datasets required."""
from pathlib import Path
from types import SimpleNamespace
from math import isclose, sqrt
import json

import numpy as np

from orthohmm import family_recovery as fr, recovery_evidence as evidence
from orthohmm.reciprocal_cores import separate_cores
from orthohmm.recovery_output import PhylogenyRecovery
from orthohmm.search import prefilter, secondary
from orthohmm.search.sequences import SpeciesSequences, encode_sequence


def check(value, label):
    if not value:
        raise ValueError(label)


def ids(x):
    return np.array(x, dtype=np.int32)


def proteins(rows):
    lengths = ids(list(map(len, rows)))
    return SpeciesSequences("example", list(map(str, range(len(rows)))),
                            encode_sequence("".join(rows)), np.cumsum(lengths, dtype=np.int64)-lengths, lengths)


def nominate(query, targets):
    q = proteins([query])
    reduced = prefilter._remap_flat(q.flat_sequences, prefilter.REDUCED_ALPHA, len(q.flat_sequences))
    return int(secondary.coherent_targets(q, proteins(targets), 1, reduced_codes=reduced)[0])


def representatives():
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    mapping = prefilter.REDUCED_ALPHA[encode_sequence(alphabet)]
    codes = ["".join(x for x, j in zip(alphabet, mapping) if j==k) for k in range(9)]
    check(codes == "AG C DENQ FWY H ILMV KR P ST".split(), "Reduced alphabet")
    selected, _ = fr.representatives(ids([0,0,0,0,1]), ids(range(5)), ids([10,20,30,50,60]))
    check(selected.tolist() == [2,1,0], "Representative choice")
    word = "ACDFHIK"
    check(nominate(word,[word+"X",word])==1, "Length penalty")
    check(nominate("ACDXHIK",[word])==-1, "Ambiguous letter")
    check(nominate(word,[word]*32)==0 and nominate(word,[word]*33)==-1, "Frequency cutoff")
    return dict(classes=" ".join(codes),representatives=",".join(map(str,selected)),
                illustration_score=(4*1+2)**2/(len(word)+40))


def plan(species, previous, groups, lengths, matches, phy):
    q,t,s = zip(*matches)
    leaders = evidence.leaders(species,(ids(q),ids(t),np.array(s,dtype=float)))
    link = fr.RecoveryPlan.prepare(species,previous,groups,lengths,leaders,phylogenetic=phy)
    return leaders,link


def intact(phy, *, rival=False, shorter=100, split=False):
    species = ids([0,1,2,3,2,0])
    labels = ids([0,0,1,1,2,3])
    lengths = ids([shorter,100,100,100,100,100])
    matches = [(0,2,2.),(2,0,2.),(0,4,1.2),(2,5,1.)]
    if rival:
        matches.append((0,5,2.5))
    h,link = plan(species,labels,labels,lengths,matches,phy)
    edges = link.links
    check(edges.left.tolist()==[0] and edges.right.tolist()==[2] and bool(edges.reciprocal[0]),"Link")
    gap = float(edges.gap[0])
    check(edges.score[0]==2 and isclose(gap,.4),"Direction and margin")
    # Expose the calculation, not an extra measurement returned by the program.
    weight = float(edges.score[0])*(1+gap)*2
    result = dict(margin=gap,illustration_weight=weight,illustration_strength=weight/sqrt(2*2))
    if phy:
        roots = [(("a","b"),), (("c",),("d",)) if split else (("c","d"),), (("e",),), (("f",),)]
        families = [SimpleNamespace(family_id=str(i),root_groups=g) for i,g in enumerate(roots)]
        projected = PhylogenyRecovery(link,dict(zip("abcdef",range(6)))).project(families)
        pairs = sorted(projected.added_pairs)
        expected = [(x,y,"medium") for x in "ab" for y in "cd"] if not split and shorter>=75 else []
        check(pairs==expected, "Additional pairs")
        check(len(projected.roots)==len(families)+split-bool(expected), "Reconciled groups")
        return result | dict(join=int(bool(pairs)),medium=len(pairs))
    new,_ = link.recover(labels)
    final = separate_cores(new,species,h)
    joined = not rival and shorter>=50
    expected = [[0,1,2,3],[4],[5]] if joined else [[0,1],[2,3],[4],[5]]
    check(sorted(sorted(v) for v in fr.members(final))==expected, "Sequence groups")
    return result | dict(join=int(joined))


def isolated(phy):
    sp = ids(range(4))
    matches = []
    for i,s in enumerate((3.,2.,1.5)):
        matches.extend([(i,i+1,s),(i+1,i,s)])
    h,link = plan(sp,ids([0]*4),sp,ids([100]*4),matches,phy)
    new,active = link.recover(sp)
    final = new if phy else separate_cores(new,sp,h)
    expected = [[0,1,2],[3]] if phy else [[0,1,2,3]]
    check(sorted(sorted(v) for v in fr.members(final))==expected, "Copy density")
    check(active.sum()==len(expected[0]), "Active copies")
    return int(active.sum())


def examples():
    baseline = intact(True)
    check(isclose(baseline["illustration_weight"],5.6) and
          isclose(baseline["illustration_strength"],2.8), "Numerical example")
    return dict(**representatives(),**baseline,seq_join=intact(False)["join"],
                split_medium=intact(True,split=True)["medium"],
                seq_rival=intact(False,rival=True)["join"],phy_rival=intact(True,rival=True)["join"],
                seq_short=intact(False,shorter=60)["join"],phy_short=intact(True,shorter=60)["join"],
                seq_copies=isolated(False),phy_copies=isolated(True))


def run():
    """Check each archived build in a fresh interpreter, one core, no search result reuse."""
    import subprocess
    import sys
    from common import HERE, REC, digest
    from report import table

    rows = []
    for run_id in ("R138","R540","R961"):
        receipt = json.loads((HERE/(run_id+"_frozen.json")).read_text())
        path = REC/receipt["build"]
        files = {n:h for n,h in receipt["files"].items() if "cuda.so" not in n}
        check(len(files)==45 and not receipt["dirty"],"Build inventory")
        for name,sha in files.items():
            check(digest(path/"orthohmm"/name)==sha,name)
        code = ("import sys, json; sys.path.insert(0,sys.argv[1]); "
                "import recovery_examples as x; "
                "x.check(x.Path(x.fr.__file__).parent==x.Path(sys.argv[1])/'orthohmm','path'); "
                "print(json.dumps(x.examples()))")
        body = subprocess.check_output([sys.executable,"-B","-c",code,str(path)],cwd=HERE,text=True)
        result = json.loads(body)
        if rows:
            check(all(rows[0][k]==v for k,v in result.items()), "Release difference")
        rows.append(dict(run=run_id,app=receipt["app"],**result))
    table(HERE/"R1007_examples.tsv",rows)


if __name__=="__main__":
    print(json.dumps(examples(),indent=2))
