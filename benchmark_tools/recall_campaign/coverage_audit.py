"""Union line hits only after confirming the frozen build and source really coincide."""
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET

from common import REC, HERE, digest, read
from report import table


def merge(observations):
    statements = {}
    hits = defaultdict(set)
    for name, info in observations:
        executed, missing, excluded = (set(info[k+"_lines"]) for k in ("executed","missing","excluded"))
        if executed & missing:
            raise ValueError("Conflicting recorded execution")
        present = (executed | missing)-excluded
        if name in statements and statements[name] != present:
            raise ValueError(("Source definition differs",name))
        if len(present) != info["summary"]["num_statements"]:
            raise ValueError(("Unreconciled statements", name))
        statements[name] = present
        hits[name] |= executed & present
    return {file:(len(hits[file]),len(statements[file])) for file in statements}


def checked(doc, source, build, expected):
    seen = set()
    for alias, info in doc["files"].items():
        file = (REC/alias).resolve()
        roots = [r for r in (source,build) if file.is_relative_to(r)]
        if len(roots)!=1:
            raise ValueError(("Unexpected root",alias))
        name = file.relative_to(roots[0]).as_posix()
        if digest(file)!=expected[name]:
            raise ValueError(("Source changed",alias))
        seen.add(name)
        yield name,info
    if seen != set(expected):
        raise ValueError(("File coverage",set(expected)-seen))


def audit(receipt, label, runs):
    build = REC/receipt["build"]/"orthohmm"
    source = HERE.parents[2]/"orthohmm-application/orthohmm"
    expected = {name:v for name,v in receipt["files"].items() if name.endswith(".py")}
    for f,v in expected.items():
        if digest(source/f)!=v or digest(build/f)!=v:
            raise ValueError(("Checkout must match the specified test build",f))
    accumulated, cases, files = [], [], []
    for run, job, scope in runs:
        xml = REC/f"{run}.xml"
        src = REC/f"{run}.coverage.json"
        doc = read(src)
        suite, = ET.parse(xml).getroot().findall("testsuite")
        if int(suite.get("failures")) or int(suite.get("errors")):
            raise ValueError("Failing stage")
        skip = int(suite.get("skipped"))
        if skip != len(suite.findall(".//skipped")):
            raise ValueError("Unknown skip")
        layer = list(checked(doc, source, build, expected))
        accumulated.extend(layer)
        data = merge(accumulated)
        for name,(covered, lines) in sorted(data.items()):
            files.append(dict(scope=scope, file=name, covered=covered, statements=lines,
                    fraction=covered/lines if lines else None, sha256=expected[name]))
        hit = sum(v[0] for v in data.values())
        lines = sum(v[1] for v in data.values())
        cases.append(dict(stage=run,job=job,passed=int(suite.get("tests"))-skip,skipped=skip,
                elapsed_pytest_s=suite.get("time"),coverage_scope=scope,files=len(data),
                covered=hit,statements=lines,fraction=hit/lines,coverage_version=doc["meta"]["version"],
                raw_alias_count=len(doc["files"]),report_sha=digest(src),junit_sha=digest(xml)))
        if scope=="unit_integration" and hit/lines < .85:
            raise ValueError("Combined coverage below CI threshold")
    table(HERE/f"{label}_tests.tsv",cases)
    table(HERE/f"{label}_coverage.tsv",files)


def main():
    audit(read(HERE/"R138_frozen.json"), "R163",
          (("r163unit",107332,"unit"),("r163int",107336,"unit_integration"),
           ("r163py",107341,"unit_integration_plus_nojit")))


if __name__ == "__main__":
    main()
