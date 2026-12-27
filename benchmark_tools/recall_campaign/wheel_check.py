"""Cross-check independent CPU installations from committed, small receipts."""
import re
from common import HERE,read
from panel import rows


PROFILES = dict(avx4=("native",4,True), avx1=("native",1,True),
                scalar4=("baseline",4,True), scalar1nojit=("baseline",1,False))
CASES = {"divergent_73261201":"R150","turnover_73261201":"R150","turnover_73261301":"R152"}
SHAS = ("original","input_digest","fingerprint","products","groups","edges","pairs","reconciliation")
NUMERIC = ("scores","n_groups","precision","recall","f1","tp","fp","fn")


def check(builds, observations, pin):
    if (len(builds)!=2 or {r["target"] for r in builds}!={"baseline","native"}
            or len({r["hmm_viterbi"] for r in builds})!=2
            or len({r["archive"] for r in builds})!=1):
        raise ValueError("Missing build contrast")
    for b in builds:
        if (pin["app"]!=b["commit"] or str(b["target"]=="native")!=b["avx2"]
                or sum(x.endswith(".py") for x in pin["files"])!=int(b["python_files"])):
            raise ValueError("Wrong application")
        for kernel in ("hmm_viterbi","pair_align","kmer_prefilter"):
            sha = b[kernel]
            if not re.fullmatch("[0-9a-f]{64}",sha):
                raise ValueError("Kernel digest")
            if b["target"]=="native" and pin["files"][f"search/csrc/{kernel}.so"]!=sha:
                raise ValueError("Native CPU build differs from release")
    results = {}
    cells = set()
    expected = {(p,k,m) for p in PROFILES for k in CASES for m in ("seq","phy")}
    for r in observations:
        p,case,mode = cell = (r["dataset"],r["case"],r["mode"])
        if cell not in expected or cell in cells:
            raise ValueError("Unexpected or duplicate observation")
        cells.add(cell)
        if ((r["target"],r["threads"],r["jit"])!=tuple(map(str,PROFILES[p]))
                or r["reference"]!=CASES[case]):
            raise ValueError("Wrong comparator or execution")
        for name in SHAS:
            if mode=="seq" and name in ("pairs","reconciliation"):
                if r[name]!="NA":
                    raise ValueError("Phy products present in Seq")
            elif not re.fullmatch("[0-9a-f]{64}",r[name]):
                raise ValueError("Missing evidence")
        tp,fp,fn = [int(r[x]) for x in ("tp","fp","fn")]
        if (min(tp,fp,fn)<0 or not tp or not all(int(r[x])>0 for x in ("n_groups","scores"))
                or any(abs(float(r[k])-v)>1e-13 or not 0<=float(r[k])<=1 for k,v in
                    (("precision",tp/(tp+fp)),("recall",tp/(tp+fn)),("f1",2*tp/(2*tp+fp+fn))))):
            raise ValueError("Invalid scores")
        signature = tuple(r[k] for k in (*SHAS,*NUMERIC))
        if results.setdefault((case,mode),signature)!=signature:
            raise ValueError("Scientific result differs")
    if cells!=expected:
        raise ValueError("Incomplete validation")
    return len(cells)


def run():
    return check(list(rows(HERE/"R657b_builds.tsv")),rows(HERE/"R658_replay.tsv"),
                 read(HERE/"R540_frozen.json"))


if __name__=="__main__":
    print("Equivalent CLI runs:",run())
