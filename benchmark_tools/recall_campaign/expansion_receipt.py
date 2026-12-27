"""R747. Bind the no-expansion control to the official QfO assessment and its native files."""
from math import isclose
from pathlib import Path
import sys

from common import HERE, REC, digest, read
from panel import rows
from publication_receipts import eligible_files
from report import table
from screen_report import cost
from validation_register import records


ENDPOINTS = ("VGNC","SwissTrees","TreeFam-A")
PIN = "8405c85224ef9dbf41d4baf8d72c1a2b4a1854e7f0af2d3d83f303a898b31df0"
ORIGINAL = "R666b"


def unpack(run,arm):
    folder = REC/"official"/run
    receipt = folder/"verified.json"
    proof = read(receipt)
    names = {f.name for f in eligible_files(receipt,proof,None)}
    required = {"inputs.json","pairs.tsv","pairs.qfo.tsv","native.json","scoring.log"}
    if (not required<=names or proof["code"]!=PIN or digest(HERE/"official_recall.py")!=PIN
            or (proof["dataset"],proof["mode"],proof["arm"])!=("qfo","phy",arm)):
        raise ValueError("Changed assessment")
    stage = read(folder/"inputs.json")
    payload = read(folder/"native.json")
    ev = payload["evidence"]
    status = proof["files"]
    sent = stage["stage"]["filtered_pairs"]
    if (stage["mode"]!="phy" or stage["arm"]!=arm or stage["modeled_by"]!="native"
            or stage["stage"]["participant"]!="ohmm2_recall_"+run
            or sent["sha256"]!=status["pairs.qfo.tsv"] or status["pairs.tsv"]!=status["pairs.qfo.tsv"]
            or stage["total"]!=stage["retained"] or stage["total"]!=ev["submitted"]):
        raise ValueError("Pair mapping mismatch")
    files = {Path(k):h for k,h in ev["files"].items()}
    external = {f:h for f,h in files.items() if not f.is_relative_to(folder)}
    if len(files)!=14 or len(external)!=7 or any(digest(f)!=h for f,h in files.items()):
        raise ValueError("Missing assessment outputs or references")
    local = folder/"qfo_scoring"/"results"
    scores = payload["endpoints"]
    if set(scores)!={ep+" F" for ep in ENDPOINTS}:
        raise ValueError("Wrong F1 panel")
    for ep in ENDPOINTS:
        if scores[ep+" F"]["sha256"]!=files[local/ep/(ep+".json")]:
            raise ValueError("Wrong endpoint file")
    return stage, scores, dict(references=external,swiss=ev["swiss_families"],
            **{k:stage[k] for k in ("environment","identities","checkpoint")})


def reference():
    stage, scores, cross = unpack("R155","candidate")
    pin, = records("R175_identity",mode="phy")
    stamp = digest(REC/"official/R155/verified.json")
    if (pin["scoring_sha256"]!=digest(REC/"results/R175-phy/scores.tsv")
            or pin["audit_sha256"]!=digest(REC/"results/R160-qfo/audit.json")
            or pin["pair_sha"]!=stage["pair_sha"] or int(pin["pairs"])!=stage["total"]):
        raise ValueError("Wrong historical assessment")
    for ep in ENDPOINTS:
        expected, = records("R175_scores",mode="phy",arm="candidate",endpoint=ep)
        r = scores[ep+" F"]
        if expected["assessment"]!=stamp or expected["sha256"]!=r["sha256"] or any(
                float(expected[k])!=r[k] for k in ("precision","recall","f1")):
            raise ValueError("Historical scores changed")
    return cross


def audit(cells,stage,scores,job):
    targets = [r for r in cells if r["cell"]=="original_phy"]
    if len(targets)!=3 or {r["endpoint"] for r in targets}!=set(ENDPOINTS):
        raise ValueError("Missing original cells")
    outside = int(targets[0]["pairs_outside_final_groups"])
    for row in targets:
        name = row["endpoint"]
        r = scores[name+" F"]
        if (row["unit"]!="native" or row["source_sha"]!=stage["freeze"]
                or stage["total"]!=int(row["predicted_cross_species_pairs"])
                or not 0<=outside<=stage["total"] or int(row["pairs_outside_final_groups"])!=outside or any(
                    not (0<=r[k]<=1 and isclose(float(row[k]),r[k],rel_tol=0,abs_tol=1e-14))
                    for k in ("precision","recall","f1"))):
            raise ValueError("Incompatible R662 result")
        yield dict(endpoint=name,job=job["job"],assessment=job["sha256"],
                source=stage["freeze"],cells=stage["source"],pair_sha=stage["pair_sha"],
                submitted=stage["total"],retained=stage["retained"],outside_roots=outside,**r)


def run():
    stage, scores, controls = unpack(ORIGINAL,"original")
    root = REC/"results/R662-qfo"
    proof = root/"verified.json"
    if (reference()!=controls or stage["freeze"]!=digest(REC/"results/R660-qfo/verified.json")
            or stage["source"]!=digest(proof) or digest(root/"cells.tsv")!=read(proof)["files"]["cells.tsv"]):
        raise ValueError("Non-equivalent source or references")
    job = cost(REC/"official"/ORIGINAL/"verified.json")
    results = list(audit(rows(root/"cells.tsv"),stage,scores,job))
    table(HERE/(ORIGINAL+"_jobs.tsv"),[dict(run=ORIGINAL,dataset="qfo",**job)])
    table(HERE/"R747_native.tsv",results)


if __name__=="__main__":
    if sys.argv[1:]==["--reference"]:
        verified = reference()
        print(verified["identities"],len(verified["references"]),len(verified["swiss"]))
    elif not sys.argv[1:]:
        run()
    else:
        raise ValueError("Unknown option")
