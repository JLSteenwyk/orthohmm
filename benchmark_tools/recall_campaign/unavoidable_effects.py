"""R997. Verify the joint sets and test the sole predeclared operating point."""
from collections import Counter

from common import HERE
from donor_effects import evaluate, transitions
from endpoint_tables import keyed
from report import table
from validation_register import records
from witness_effects import crosscheck


ORDER = ("envelope","symmetric","tiered")
KEYS = ("slots","offers","tiers","within","between")
SEED = 61994


def histories(audit,control,overlap,rows):
    if (set(audit)!=set(overlap) or set(k for k, in audit)!=set(ORDER)
            or set(r["rule"] for r in rows)!=set(ORDER)):
        raise ValueError("Missing rule")
    prior,slots = control["vacant",],control["slots",]
    bound = audit["envelope",]
    lengths = {}
    for rule in ORDER:
        detail = audit[rule,]
        intersection = overlap[rule,]
        if (detail["slots"]!=slots["added"] or detail["offers"]!=slots["additions"]
                or detail["tiers"]!=bound["tiers"] or detail["old_calls"]!=slots["old_calls"]
                or detail["old_groups"]!=slots["old_groups"]):
            raise ValueError("Eligibility")
        crosscheck(int(prior["added"]),int(detail["added"]),intersection)
        initial = slots if rule=="envelope" else bound
        length = transitions(rule,detail,rows,int(initial["added"]),True)
        if rule=="envelope":
            if int(intersection["only_before"]):
                raise ValueError("Control outside bound")
            length = 0  # Diagnostic, not an accepted topology.
        lengths[rule] = length
    for r in rows:
        a = [int(r[k]) for k in ("weak","clear","one","quartet")]
        b = [int(r[k]) for k in ("path","triple","both")]
        if min(a)<0 or sum(a)!=sum(b):
            raise ValueError("Tier totals")
    return lengths


def compare(cells,counts,targets,overlap):
    """Reconcile all positive and negative observations before interpreting exclusions."""
    what = ("vacant",*ORDER)
    sizes = {}
    actual = Counter()
    seen = set()
    evidence = {}
    for r in cells:
        pattern = tuple(int(r[k]) for k in what)
        key = r["endpoint"],r["unit"]
        if (key,pattern) in seen or set(pattern)-{0,1} or (any(pattern) and not pattern[1]):
            raise ValueError("Duplicate or inconsistent intersection")
        seen.add((key,pattern))
        size = int(r["offers"])
        if size<=0 or sizes.setdefault(pattern,size)!=size:
            raise ValueError("Slot size mismatch")
        tp,fp = int(r["added_tp"]),int(r["added_fp"])
        n = int(r["scored_keys"])
        if (min(tp,fp,n)<0 or n>size or evidence.setdefault((key[0],pattern),n)!=n):
            raise ValueError("Assessed counts")
        # A scored relationship can appear in more than one scoring unit.
        for name,yes in zip(("slots",*what),(1,*pattern),strict=True):
            if yes:
                actual[name,key,"tp"] += tp
                actual[name,key,"fp"] += fp
    if seen!={(key,p) for key in counts for p in sizes} or not sizes:
        raise ValueError("Incomplete cross-tabulation")
    for name in ("slots",*what):
        def matches(p):
            return name=="slots" or p[what.index(name)]
        if sum(n for p,n in sizes.items() if matches(p))!=int(targets[name,]["added"]):
            raise ValueError("Slot total")
        if name in ORDER:
            n = sum(k for p,k in sizes.items() if matches(p) and p[0])
            if n!=int(overlap[name,]["joint"]):
                raise ValueError("Control overlap")
        for key,table in counts.items():
            row = table[name]
            for k in ("tp","fp"):
                if (actual[name,key,k]!=int(row[k])-int(row["old_"+k]) or
                        row["old_"+k]!=table["slots"]["old_"+k]):
                    raise ValueError("Scored changes")
    return list(summarize(cells))


def summarize(cells):
    for ep in ("VGNC","SwissTrees","TreeFam-A"):
        rows = [r for r in cells if r["endpoint"]==ep]
        for kind in ("tp","fp"):
            def total(predicate):
                return sum(int(r["added_"+kind]) for r in rows if predicate(r))
            n = total(lambda r:True)
            prior = total(lambda r:int(r["vacant"]))
            possible = total(lambda r:int(r["envelope"]))
            forced = n-possible
            for rule in ("symmetric","tiered"):
                joint = total(lambda r:int(r["vacant"]) and int(r[rule]))
                selected = total(lambda r:int(r[rule]))
                yield dict(endpoint=ep,outcome=kind,rule=rule,slots=n,forced=forced,
                           possible=possible,prior=prior,prior_rejected=possible-prior,
                           joint=joint,lost=prior-joint,rescued=selected-joint,retained=selected,
                           rejected=possible-selected)


def results():
    audit = keyed(records("R995_audit"),"rule")
    control = keyed(records("R938_audit"),"rule")
    overlap = keyed(records("R996_overlap"),"rule")
    checks = keyed(records("R996_checks"),"rule","endpoint")
    scores = keyed(records("R995_scores"),"rule","endpoint")
    units = keyed(records("R995_units"),"rule","endpoint","unit")
    steps = histories(audit,control,overlap,records("R995_rounds"))
    totals = {}
    both = {**units,**keyed(records("R938_units"),"rule","endpoint","unit")}
    for (name,ep,unit),row in both.items():
        totals.setdefault((ep,unit),{})[name] = row
    detail = compare(records("R996_cells"),totals,{**control,**audit},overlap)
    return (*evaluate(ORDER,SEED,"tiered",audit,checks,scores,units,steps,KEYS),detail)


def run():
    for k,rows in zip(("panel","effects","paired","attrition"),results(),strict=True):
        table(HERE/("R997_"+k+".tsv"),rows)


if __name__=="__main__":
    run()
