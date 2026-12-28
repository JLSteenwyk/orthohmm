"""R961. Match the cost decision and test suites to the immutable pushed application build."""
from common import HERE,REC,digest,read,write
from endpoint_tables import keyed
import guard_types as guard
import package_coverage
from report import table
from second_opportunities import verified
from validation_register import records


def agreement(rows):
    data = keyed(rows,"dataset","origin","route","case")
    if len(data)!=36:
        raise ValueError("Number of contract checks")
    for name in ("none","both","single","primary","secondary"):
        for route in ("compact","sparse"):
            for outcome in (("agree",) if name=="none" else ("agree","conflict")):
                modes = [data[k,name,route,outcome] for k in ("jit","fallback")]
                if name=="none":
                    n = 12 if route=="compact" else 24
                else:
                    n = 48 if route=="compact" else 60
                if (any(int(v["comparisons"])!=n for v in modes) or modes[0]["proof"]!=modes[1]["proof"]
                        or len(modes[0]["proof"])!=64):
                    raise ValueError(("Different numerical checks",name,route,outcome))


def same(first,second):
    if (first["status"]!="validation" or second["status"]!="frozen"
            or set(first["files"])!=set(second["files"]) or
            any(first[k]!=second[k] for k in ("sources","app","driver","script","leiden","python"))):
        raise ValueError("Unrelated releases")
    for k,v in sorted(first["files"].items()):
        y = second["files"][k]
        if k!=guard.CUDA and y!=v:
            raise ValueError("Different checked code")
        yield dict(file=k,tested=v,released=y,exercised_cpu=int(k!=guard.CUDA),
                   rank_check=int(k in guard.GUARD),app=first["app"])


def register(name,stamp,release,final,performance):
    trial = guard.build(name,stamp)
    pushed = guard.build(release,final)
    if performance not in ("R946","R957","R986"):
        raise ValueError("Unrecognized cost comparison")
    _,log,_ = verified(performance,"all")
    candidate = {k.removesuffix(".py"):pushed["files"][k] for k in guard.GUARD}
    if log["candidate"]!=candidate:
        raise ValueError("Not the package measured")
    proofs = list(same(trial,pushed))
    for label in ("jit","fallback"):
        _,sign,_ = verified("R959",label)
        if (sign["source"]!=digest(HERE/"guard_contract.py") or sign["check"]!=digest(guard.__file__)
                or sign["app"]!=trial["app"] or sign["build"]!=stamp):
            raise ValueError("Different ranking tests")
    agreement(records("R959_contract"))
    cases = records("R960_jobs")
    if (len(cases)!=3 or {k["dataset"] for k in cases}!={"unit","int","py"}
            or any(k["build"]!=stamp or k["status"]!="0" or
                   k["receipt"]!=digest(REC/("r960"+k["dataset"]+".proof.json")) for k in cases)):
        raise ValueError("Different tests")
    file = HERE/"R961_frozen.json"
    write(file,pushed)
    if digest(file)!=final:
        raise ValueError("Not the same freeze receipt")
    tests = package_coverage.verify("R960","R961")
    table(HERE/"R961_tests.tsv",tests)
    table(HERE/"R961_sources.tsv",proofs)
