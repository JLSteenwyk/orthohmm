"""R802-R805. Independent, offline official evaluation of full QfO sensitivity diagnostics."""
import shutil
import sys
from unittest.mock import patch

import official_recall as official
import copy_calls as panel
from common import HERE, REC, PHY, digest, read
import expansion_receipt as audit
from panel import rows
from report import table
from screen_report import cost
from validation_register import check, records


CELLS = {"R802":"R797", "R803":"R798", "R804":"R799"}


def target(code, source="R800"):
    policy = panel.KEYS[code]
    path = REC/"results"/f"{source}-{policy}"
    proof = read(path/"verified.json")
    if (proof["dataset"]!=policy or proof["cell"]!=code or proof["script"]!=digest(panel.__file__)
            or digest(official.__file__)!=audit.PIN
            or any(digest(path/k)!=v for k,v in proof["files"].items())):
        raise ValueError("Unverified local scoring")
    summary, = rows(path/"audit.tsv")
    job = summary["job_id"]
    root = REC/"results"/(job+"-qfo")
    if (job!=proof["source"] or summary["policy"]!=policy or proof["receipt"]!=summary["sha"]
            or digest(root/"verified.json")!=summary["sha"]
            or digest(root/"out"/PHY/panel.study.phy.FILES[1])!=summary["pairs_sha"]
            or int(summary["outside_delivered_roots"])):
        raise ValueError("Not a native expanded product")
    estimates = [r for r in rows(path/"scores.tsv") if r["layer"]=="delivered"]
    if (len(estimates)!=3 or {r["endpoint"] for r in estimates}!=set(audit.ENDPOINTS)
            or any(r["policy"]!=policy for r in estimates)):
        raise ValueError("Not the delivered QfO panel")
    return summary, {r["endpoint"]:r for r in estimates}, digest(path/"verified.json")


def projection(mode,arm,sha,*,code,source):
    summary, expected, score_sha = target(code,source)
    if mode!="phy" or panel.KEYS[code]!=arm or sha!=summary["sha"]:
        raise ValueError("Changed comparator")
    d = panel.study.dataset("qfo")
    _, _, _, _, final, calls, receipt = panel.readback(d,summary["job_id"],code)
    if len(calls)!=int(summary["delivered_pairs"]) or receipt!=sha:
        raise ValueError("Native pair source differs")
    return d, final, calls, expected, score_sha


def evaluate(name, key, source="R800"):
    if shutil.disk_usage(REC).free < 220*2**30:
        raise ValueError("Storage reserve")
    code = CELLS[key]
    summary,_,_ = target(code,source)
    path = REC/"official"/name
    path.mkdir()
    def projected(mode,arm,sha):
        return projection(mode,arm,sha,code=code,source=source)

    with patch.object(official,"projected",projected):
        official.evaluate(path,"phy",panel.KEYS[code],summary["sha"],{})


def verify(summary, expected, score_sha, stage, scores, controls, reference):
    policy = summary["policy"]
    if (stage["freeze"]!=summary["sha"] or stage["source"]!=score_sha or controls!=reference
            or int(summary["delivered_pairs"])!=stage["total"] or stage["total"]!=stage["retained"]):
        raise ValueError("Inputs, pair retention or official scoring changed")
    for name in audit.ENDPOINTS:
        ep = scores[name+" F"]
        for k in ("precision","recall","f1"):
            check(expected[name][k],ep[k],k)
        yield dict(policy=policy,endpoint=name,source=stage["freeze"],local=score_sha,submitted=stage["total"],
                   retained=stage["retained"],pair_sha=stage["pair_sha"],**ep)


def collect(names=None, source="R800"):
    result = []
    reference = audit.reference()
    for key,name in (names or {k:k for k in CELLS}).items():
        code = CELLS[key]
        summary, expected, sha = target(code,source)
        policy = summary["policy"]
        stage, scores, controls = audit.unpack(name,policy)
        receipt = cost(REC/"official"/name/"verified.json")
        trace, = records(source+"_audit",policy=policy)
        if any(trace[k]!=v for k,v in summary.items()):
            raise ValueError("Different readback")
        data = list(verify(summary,expected,sha,stage,scores,controls,reference))
        result.extend(dict(run=name,job=receipt["job"],assessment=receipt["sha256"],**r) for r in data)
        table(HERE/(name+"_jobs.tsv"),[dict(run=name,dataset="qfo",**receipt)])
    table(HERE/"R805_native.tsv",result)


if __name__=="__main__":
    evaluate(*sys.argv[1:])
