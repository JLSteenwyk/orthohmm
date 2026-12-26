"""R221. Check corrected build identity, coverage and the corrected CLI receipt."""
from common import HERE,REC,read,digest
from coverage_audit import audit
from other_reports import collect
from singleton_check import versions


def check():
    before,after=versions()
    folder=REC/"results/R221b-fixture"
    evidence=read(folder/"verified.json")
    if (evidence["control"]!=before["helpers.py"] or evidence["corrected"]!=after["helpers.py"]
            or evidence["source"]!=digest(HERE/"singleton_check.py")):
        raise ValueError("Different implementation")
    jobs=(("r221unit",107483,"unit"),("r221int",107482,"unit_integration"),
          ("r221py",107484,"unit_integration_plus_nojit"))
    with_monitor=(("r221cunit",107500,"unit"),*jobs[1:])
    for label,runs in (("R221",jobs),("R221c",with_monitor)):
        for name,job,scope in runs:
            log=(REC/f"logs/{name}-{job}.log").read_text()
            if "Exit status: 0\n" not in log:
                raise ValueError("Test process incomplete")
        audit({"build":"report01","files":after},label,runs)
    collect("R221b",["fixture"],["verification"])


if __name__=="__main__":
    check()
