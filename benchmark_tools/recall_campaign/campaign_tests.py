"""Run the research tests, without adding them to application coverage."""
from collections import Counter
from hashlib import sha256
import os
from pathlib import Path
import shutil
import sys
from xml.etree import ElementTree

import pytest

from common import HERE, REC, digest, read, task_cpus, write
from report import table


def installed():
    import orthohmm.orthohmm as app
    import leidenalg._c_leiden as leiden

    proof = HERE/"R138_frozen.json"
    build = read(proof)
    root = REC/build["build"]/"orthohmm"
    if (Path(app.__file__).resolve().parent!=root or digest(leiden.__file__)!=build["leiden"]
            or not build["files"] or any(digest(root/p)!=v for p,v in build["files"].items())):
        raise ValueError("Expected the R138 research installation")
    return build["app"],digest(proof)


class Warnings:
    def __init__(self):
        self.counts = Counter()

    def pytest_warning_recorded(self,warning_message):
        self.counts[warning_message.category.__name__]+=1


def summary(path):
    tag, = ElementTree.parse(path).getroot().findall("testsuite")
    stats = {f:int(tag.attrib[f]) for f in ("tests","errors","failures","skipped")}
    stats["passed"] = stats["tests"]-sum(stats[k] for k in ("errors","failures","skipped"))
    if (stats["passed"]<=0 or stats["errors"] or stats["failures"]
            or stats["tests"]!=len(tag.findall("testcase"))):
        raise ValueError(("Failed or incomplete suite",stats))
    return stats


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Resource budget")
    app,proof = installed()
    out = REC/"results"/label
    out.mkdir()
    sources = {p:digest(p) for p in sorted(HERE.glob("*.py"))}
    tests = [str(p) for p in sources if p.name.startswith("test_") or p.name.endswith("_test.py")]
    if set(tests)!={str(p) for p in HERE.rglob("*.py")
                    if p.name.startswith("test_") or p.name.endswith("_test.py")}:
        raise ValueError("Review nested suites")
    inventory = sha256("".join(f"{p.name}\t{v}\n" for p,v in sources.items()).encode()).hexdigest()
    write(out/"sources.json",{p.name:v for p,v in sources.items()})
    junit = out/"research.xml"
    monitor = Warnings()
    status = pytest.main(["-q","-rs","--tb=short","-p","no:cacheprovider","--junitxml",str(junit),
                          *tests],plugins=[monitor])
    if status:
        raise SystemExit(status)
    if installed()!=(app,proof) or any(digest(p)!=h for p,h in sources.items()):
        raise ValueError("Tested code changed during execution")
    result = dict(app=app,freeze=proof,source_files=len(sources),source_sha=inventory,
                  modules=len(tests),pytest=pytest.__version__,**summary(junit),
                  warnings=sum(monitor.counts.values()),junit=digest(junit))
    table(out/"results.tsv",[result])
    write(out/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          categories=dict(monitor.counts),files={p.name:digest(p) for p in out.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
