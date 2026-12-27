"""R745. Bind Python statement coverage to each frozen source tree, by test scope."""
from re import fullmatch

from common import HERE, read
from endpoint_tables import keyed
from report import table
from validation_register import check, records


SCOPES = (("unit","unit"), ("int","unit_integration"), ("py","unit_integration_plus_nojit"))
RECOVERY = {"family_recovery.py", "compact_recovery.py", "recovery_output.py",
            "recovery_pipeline.py", "recovery_evidence.py"}


def total(filenames, counts):
    h, n = (sum(counts[k][i] for k in filenames) for i in range(2))
    return h,n,h/n


def verify(run, freeze):
    receipt = read(HERE/(freeze+"_frozen.json"))
    files = {k:v for k,v in receipt["files"].items() if k.endswith(".py")}
    if receipt["dirty"] or not RECOVERY.issubset(files):
        raise ValueError("Unknown sources")
    jobs = keyed(records(run+"_tests"), "stage")
    lines = keyed(records(run+"_coverage"), "scope", "file")
    if len(jobs)!=len(SCOPES) or len(lines)!=len(files)*len(SCOPES):
        raise ValueError("Incomplete coverage")
    before = {}
    reports = []
    for stage, scope in SCOPES:
        job = jobs[run.lower()+stage,]
        if (job["coverage_scope"]!=scope or int(job["files"])!=len(files) or
                not all(fullmatch("[0-9a-f]{64}",job[k]) for k in ("report_sha","junit_sha"))
                or int(job["passed"])<=0 or int(job["skipped"])<0):
            raise ValueError("Unexpected suite")
        counts = {}
        for name, digest in sorted(files.items()):
            row = lines[scope,name]
            hit, n = int(row["covered"]),int(row["statements"])
            prev, size = before.get(name,(0,n))
            if (row["sha256"]!=digest or not prev<=hit<=n or n!=size
                    or (not n and row["fraction"]!="NA")):
                raise ValueError(("Different or non-cumulative source",scope,name))
            if n:
                check(hit/n,row["fraction"],name)
            counts[name] = hit,n
        h,n,f = total(files, counts)
        if h!=int(job["covered"]) or n!=int(job["statements"]) or (stage=="int" and f<.85):
            raise ValueError("Incorrect test totals or coverage below minimum")
        check(f,job["fraction"],scope)
        rh,rn,rf = total(RECOVERY, counts)
        eh,en = counts["recovery_evidence.py"]
        reports.append(dict(freeze=freeze,app=receipt["app"],suite=job["stage"],job=job["job"],
            passed=int(job["passed"]),skipped=int(job["skipped"]),cumulative_scope=scope,
            files=len(files),covered=h,statements=n,fraction=f,
            added_lines=h-sum(q[0] for q in before.values()),recovery_covered=rh,
            recovery_statements=rn,recovery_fraction=rf,evidence_covered=eh,evidence_statements=en))
        before = counts
    return reports


def run():
    table(HERE/"R745_tests.tsv",verify("R163","R138")+verify("R539","R540"))


if __name__=="__main__":
    run()
