"""R880. Reconcile all child statuses (not just successes) to archived-score arm totals."""
from collections import Counter
import re

import archived_profiles as t
from common import HERE, REC, digest, read
from panel import rows
from report import table
from validation_register import records


def verify_brackets(items):
    expected = [(str(rep),str(part),phase,point) for rep in range(2) for part in range(52)
                for phase,point in (("block","begin"),("profile","begin"),("take","begin"),
                    ("take","end"),("profile","end"),("score","begin"),("score","end"),("block","end"))]
    fields = ("repeat","part","phase","point")
    if [tuple(r[k] for k in fields) for r in items]!=expected or len({
            tuple(r[k] for k in ("choice","norm","values","pending","scale","expected"))
            for r in items})!=1:
        raise ValueError("Changed or incomplete stage evidence")


def summarize(attempts):
    plan = t.order()
    if (len(attempts)!=12 or tuple(r["builder"] for r in attempts)!=plan or
            len({r["log"] for r in attempts})!=12):
        raise ValueError("Wrong order or duplicate log")
    for arm in ("stock","direct","sentinel"):
        data = [x for x in attempts if x["builder"]==arm]
        count = Counter(x["classification"] for x in data)
        if (sum(count.values())!=4 or count.keys()-{"verified","error","signal","changed"}
                or [int(x["block"]) for x in data]!=list(range(4))):
            raise ValueError("Incomplete treatment blocks")
        yield dict(builder=arm,scheduled=len(data),verified=count["verified"],
                   changed=count["changed"],signals=count["signal"],errors=count["error"],
                   entered=sum(int(x["entered"]) for x in data),
                   complete_comparisons=104*count["verified"])


def run():
    folder = REC/"results"/"R879-qfo"
    job, = records("R879_jobs")
    plan = read(folder/"plan.json")
    receipt = read(folder/"verified.json")
    if (plan!={"order":list(t.order()),"files":t.signature()}
            or digest(folder/"verified.json")!=job["sha256"] or receipt["job"]!=job["job"]
            or receipt["inputs"]!=plan["files"] or receipt["files"]!={k:digest(folder/k)
                                  for k in ("attempts.tsv","plan.json")}):
        raise ValueError("Unknown execution records")
    saved = records("R879_attempts")
    for i,(r,want) in enumerate(zip(saved,t.order(),strict=True)):
        part = folder/f"part{i}"
        log = (part/"attempt.log").read_text(errors="replace")
        signal = re.findall(r"Command terminated by signal (\d+)",log)
        status, = re.findall(r"Exit status: (\d+)",log)
        code = int(signal[0] if signal else status)
        raw = dict(process=i,block=i//3,position=i%3,**t.outcome(part,want,code))
        if ({"dataset":"qfo",**{k:"NA" if v is None else str(v) for k,v in raw.items()}}!=r):
            raise ValueError("Child log and table disagree")
        if not code:
            verify_brackets(list(rows(part/"stages.tsv")))
    data = list(summarize(saved))
    table(HERE/"R880_outcomes.tsv",data)
    print(data)


if __name__=="__main__":
    run()
