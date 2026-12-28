"""R960. Run suites outside the checkout. Bind source, JUnit, CPU and coverage to a tested receipt."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
from xml.etree import ElementTree

from common import ARCHIVE,BUILD,HERE,REC,digest,read,task_cpus,write
import guard_types as guard


APP = HERE.parents[2]/"orthohmm-application"
TESTS = ("unit","integration","unit")
LABELS = ("unit","int","py")
NOJIT = ("family_recovery or secondary_search or recovery_evidence or recovery_pipeline"
         " or get_singletons or test_pssm_columns or test_sequence_weights or missing_taxa")
OLD = "tests/unit/test_hmmer_stockholm_annotation.py"
SELECT = "test_retained_twenty_profile_failure_is_format_only_not_changed_residues"


def test_hashes():
    return {str(file.relative_to(APP)):digest(file) for file in sorted((APP/"tests").rglob("*.py"))}


def command(run,tag):
    key = run.lower()+tag
    tests = APP/"tests"/TESTS[LABELS.index(tag)]
    args = [sys.executable,"-u","-m","pytest","--import-mode=importlib","--disable-warnings",
            "-p","no:cacheprovider","-q","--tb=short","-rs"]
    flags = [f"--junitxml={REC}/{key}.xml",str(tests),"--cov",f"--cov-config={APP}/.coveragerc",
             f"--cov-report=json:{REC}/{key}.coverage.json","--cov-report=term:skip-covered"]
    extra = ["-k",NOJIT] if tag=="py" else []
    return args,flags+extra


def check_xml(path,expected=None):
    test, = ElementTree.parse(path).getroot().findall("testsuite")
    fields = tuple(int(test.get(k)) for k in ("tests","skipped","failures","errors"))
    if (fields[2:]!=(0,0) or fields[0]<=fields[1] or (expected is not None and fields!=(expected,0,0,0))):
        raise ValueError(("Unsuccessful test",fields))
    return fields[:2]


def execute(run,tag,name,stamp):
    if tag not in LABELS or not 2<=task_cpus()<=6 or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Test allocation")
    trial = guard.build(name,stamp)
    key = run.lower()+tag
    if any((REC/(key+ext)).exists() for ext in (".coverage",".coverage.json",".xml",".proof.json",".archive.xml")):
        raise ValueError("Run already exists")
    test_files = test_hashes()
    for f,v in trial["sources"].items():
        if digest(APP/f)!=v:
            raise ValueError("Unexpected source")
    paths = [REC/name,REC/"testdeps",BUILD,APP]
    env = dict(os.environ,PYTHONPATH=os.pathsep.join(map(str,paths)),COVERAGE_FILE=str(REC/(key+".coverage")),
               NUMBA_DISABLE_JIT=str(int(tag=="py")),CUDA_VISIBLE_DEVICES="",PYTHONDONTWRITEBYTECODE="1")
    probe = """import sys,pathlib,coverage,pytest_cov,orthohmm,tests.support
from orthohmm.search import engine
root = pathlib.Path(sys.argv[1])
assert pathlib.Path(orthohmm.__file__).parent==root/'orthohmm'
assert engine.is_c_available()
assert coverage.__version__=='7.16.2'
assert pathlib.Path(tests.support.__file__)==pathlib.Path(sys.argv[2])/'tests'/'support.py'
print(root,coverage.__version__,pytest_cov.__version__)"""
    subprocess.run([sys.executable,"-c",probe,str(REC/name),str(APP)],env=env,cwd=REC,check=True)
    args,opts = command(run,tag)
    subprocess.run(args+opts,env=env,cwd=REC,check=True)
    report = REC/(key+".xml")
    numbers = check_xml(report)
    files = {path.name:digest(path) for path in (report,REC/(key+".coverage.json"))}
    if tag=="unit":
        if digest(ARCHIVE/OLD)!=digest(APP/OLD):
            raise ValueError("Archived test differs")
        result = REC/(key+".archive.xml")
        subprocess.run(args+[f"--junitxml={result}",str(ARCHIVE/OLD)+"::"+SELECT],env=env,cwd=REC,check=True)
        check_xml(result,1)
        files[result.name] = digest(result)
    guard.build(name,stamp)
    if test_files!=test_hashes():
        raise ValueError("Tests changed")
    write(REC/(key+".proof.json"),dict(job=os.environ["SLURM_JOB_ID"],build=stamp,app=trial["app"],
          test_files=test_files,source=digest(__file__),check=digest(guard.__file__),
          files=files,tests=numbers[0],skipped=numbers[1],tag=tag))


def collect(run,name,stamp,jobs):
    from coverage_audit import audit
    from report import table
    from tree_qa import resources
    trial = guard.build(name,stamp)
    cases,raw = [],[]
    targets = ("unit","unit_integration","unit_integration_plus_nojit")
    if len(set(jobs))!=3:
        raise ValueError("Repeated test job")
    for tag,stage,job in zip(LABELS,targets,jobs,strict=True):
        key = run.lower()+tag
        proof = REC/(key+".proof.json")
        ok = read(proof)
        log = REC/"logs"/f"{key}-{job}.log"
        cost = resources(log.read_text())
        if (cost["status"]!=0 or ok["job"]!=str(job) or ok["tag"]!=tag or ok["app"]!=trial["app"]
                or ok["source"]!=digest(__file__) or ok["check"]!=digest(guard.__file__)
                or ok["build"]!=stamp or ok["test_files"]!=test_hashes()
                or any(digest(REC/f)!=v for f,v in ok["files"].items())
                or check_xml(REC/(key+".xml"))!=(ok["tests"],ok["skipped"])):
            raise ValueError("Unverified suite")
        if tag=="unit":
            check_xml(REC/(key+".archive.xml"),1)
        cases.append((key,job,stage))
        raw.append(dict(run=run,dataset=tag,job=job,**cost,sha256=digest(log),
                        receipt=digest(proof),archive=ok["files"].get(key+".archive.xml"),build=stamp))
    audit(trial,run,cases)
    table(HERE/(run+"_jobs.tsv"),raw)


if __name__=="__main__":
    if sys.argv[1]=="execute":
        execute(*sys.argv[2:])
    elif sys.argv[1]=="collect":
        collect(*sys.argv[2:5],sys.argv[5:])
    else:
        raise ValueError("Unknown action")
