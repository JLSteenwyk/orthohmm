"""R951. Account for opportunities, simultaneous withdrawals and changes from R938."""
from common import HERE
from donor_effects import evaluate,transitions
from endpoint_tables import keyed
from report import table
from validation_register import records


ORDER = ("direct","clear","one","quartet","pruned_direct","pruned_clear","pruned_one","pruned_quartet")
KEYS = ("direct","vacant","vacancy","witnesses","within","between")
SEED = 61948


def crosscheck(before,after,record):
    joint,lost,extra = (int(record[k]) for k in ("joint","only_before","only_after"))
    if (min(joint,lost,extra)<0 or not int(record["before"])==before==joint+lost
            or not int(record["after"])==after==joint+extra):
        raise ValueError("Missing or unbalanced overlap")


def histories(audit,control,history,overlap):
    if (set(k for k, in overlap)!=set(ORDER[4:]) or {r["rule"] for r in history}!=set(ORDER[4:])):
        raise ValueError("Missing control")
    slots = control["slots",]
    previous = int(slots["added"])
    lengths = {}
    for label in ORDER:
        r = audit[label,]
        if (r["vacant"]!=slots["added"] or r["vacancy"]!=slots["additions"] or
                any(r[k]!=slots[k] for k in ("proposals","occupied","old_calls","old_groups"))
                or r["direct"]!=audit["direct",]["added"] or r["witnesses"]!=audit["direct",]["witnesses"]):
            raise ValueError("Original screen mismatch")
        pruned = label.startswith("pruned_")
        count = int(r["added"])
        if pruned:
            crosscheck(int(control["vacant",]["added"]),count,overlap[label,])
            initial = int(audit[label[7:],]["added"])
        else:
            if count<0 or count>previous:
                raise ValueError("Non-nested witness sets")
            initial = previous = count
        lengths[label] = transitions(label,r,history,initial,pruned)
    return lengths


def results():
    audit = keyed(records("R949_audit"),"rule")
    older = keyed(records("R938_audit"),"rule")
    check = keyed(records("R950_checks"),"rule","endpoint")
    scores = keyed(records("R949_scores"),"rule","endpoint")
    units = keyed(records("R949_units"),"rule","endpoint","unit")
    steps = histories(audit,older,records("R949_rounds"),keyed(records("R950_overlap"),"rule"))
    return evaluate(ORDER,SEED,"pruned_quartet",audit,check,scores,units,steps,KEYS)


def run():
    for name,rows in zip(("panel","effects","paired"),results(),strict=True):
        table(HERE/("R951_"+name+".tsv"),rows)


if __name__=="__main__":
    run()
