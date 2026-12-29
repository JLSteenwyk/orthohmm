"""Post-H research authorization. No reference access or empirical parameter choice."""
from pathlib import Path

import mixed_confirmation as review
import mixed_panel as panels
import product_replay as technical
from common import REC,digest,read
from joint_evidence import base,sources,verify
from joint_scores import tab


ORDER = ("ob","ygob","three","qfo")
HERE = Path(__file__).resolve().parent
PRIOR = "J027-review"


def approve(permit,receipt,identity,allowed):
    names = tuple(permit.get("approved",()))
    if (permit.get("stage")!="E" or permit.get("training")!="D+U" or not names
            or not permit.get("review","").strip() or permit.get("readback")!=PRIOR
            or permit.get("digest")!=identity or len(names)!=len(set(names))
            or not set(names)<=set(allowed) or receipt["stage"]!="H"):
        raise ValueError("Invalid empirical review")
    eligible = {r["mode"] for r in receipt["decisions"] if r["status"]=="review"}
    if not set(names)<=eligible:
        raise ValueError("Unapproved empirical mode")
    return names


def authorize():
    root = base()
    permission = HERE/"DU_E_permit.json"
    if not permission.is_file():
        raise ValueError("Empirical tests closed")
    final = root/PRIOR
    granted,settings,_,_ = panels.authorize("H")
    chosen = approve(read(permission),verify(final),digest(final/"verified.json"),granted)
    directories = [root/"J029-seal"]
    frozen = verify(directories[0])
    if (digest(HERE/"J029_inventory.tsv")!=frozen["files"]["inventory.tsv"] or
            digest(HERE/"J029_controls.tsv")!=frozen["files"]["controls.tsv"]):
        raise ValueError("Unmatched controls")
    for stage in ("T","V","H"):
        job = panels.STAGES[stage]
        folder = root/(job+"-review")
        directories.append(folder)
        modes,models,meta,consent = panels.authorize(stage)
        seal = verify(folder)
        keys = panels.KEYS[stage]
        evidence = sources([root/(job+"-"+k) for k in keys])
        decisions = {r["mode"]:r for r in seal["decisions"]}
        if (seal["stage"]!=stage or tuple(seal["keys"])!=keys or seal["driver"]!=review.driver()
                or set(decisions)!=set(modes) or len(decisions)!=len(seal["decisions"])
                or seal["permission"]!=consent or seal["source"]!={**evidence,**meta}
                or not all(m in modes and decisions[m]["status"]=="review" and
                    decisions[m]["policy"]==settings[m][0]["policy"] and
                    models[m][0]==settings[m][0] for m in chosen)):
            raise ValueError("Changed or incomplete confirmation chain")
    for m in chosen:
        source = root/f"J031-{m}"
        proof = verify(source)
        if (proof["choice"]!=settings[m][0] or proof["driver"]!=technical.driver()
                or proof["source"]!=sources(technical.paths(root,m))):
            raise ValueError("Incorrect product replay")
        directories.extend((source,root/f"J024-lock-{m}"))
    return chosen,{m:settings[m] for m in chosen},sources(directories),digest(permission)


def original(ds,mode):
    """Bind to R138 using input and product hashes from J028, not any scores."""
    if ds not in ORDER or mode not in panels.lock.cases.MODES:
        raise ValueError("Unregistered dataset or mode")
    entry, = [r for r in tab(HERE/"J029_inventory.tsv") if
            r["dataset"]==ds and r["mode"]==mode and r["arm"]=="recovery"]
    record = entry["source"]
    if record not in {f"R{k}" for k in range(139,147)}:
        raise ValueError("Not the confirmation archive")
    folder = REC/("production" if record=="R139" else "confirmation")/f"{record}-{ds}-{mode}"
    verification = base()/f"J028-audit-{ORDER.index(ds)*2+('seq','phy').index(mode)}"
    if digest(verification/"verified.json")!=entry["receipt"]:
        raise ValueError("Changed verification")
    prior = verify(verification)["upstream"]
    if (prior["mode"]!=mode or prior["dataset"]!=ds
            or digest(folder/"verified.json")!=prior["receipt"]):
        raise ValueError("Unrecognized CLI result")
    return folder,entry
