"""R753. Verify the study ledger, exact generating seeds and independent score readbacks."""
from collections import Counter
from itertools import product

from broad_report import SEEDS, SIZES, MODES, ARMS, SCOPES
from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records, check


def series(raw, columns, expected):
    index = keyed(raw,*columns.split())
    if set(index)!=set(expected):
        raise ValueError("Incomplete study")
    return index


def block(seed):
    plan = records("R702_plan",seed=seed)
    expected = list(product(map(str,SIZES),MODES,ARMS))
    series(plan,"taxa mode arm",expected)
    attempts = []
    for source,of in (("R704",False),("R705",True)):
        trials = records(source+"_attempts",seed=seed)
        ordered = [(r["taxa"],r["mode"],r["arm"]) for r in plan if (r["arm"]=="of")==of]
        if [(r["taxa"],r["mode"],r["arm"]) for r in trials]!=ordered:
            raise ValueError("Trial order differs from plan")
        attempts.extend(trials)
    jobs = series(attempts,"taxa mode arm",expected)
    data = series(records("R703_studies",seed=seed),"taxa",product(map(str,SIZES)))
    copies = series(records("R751_cases",seed=seed),"taxa",data)
    loci = records("R703_loci",seed=seed)
    totals = Counter(x["kind"] for x in loci)
    if (totals!={"single":24,"burst":12,"ancient":24} or
            {r["locus"] for r in loci}!=set(map(str,range(60))) or
            any(sum(int(r[k]) for r in loci)!=int(data["51",][j])
                for k,j in (("genes","genes"),("pairs","pairs"),("origins","families")))):
        raise ValueError("Incomplete loci")
    scores = series(records("R706_scores",seed=seed),"taxa mode arm scope",
                    (k+(scope,) for k in expected for scope in SCOPES))
    confirm = series(records("R752_counts",seed=seed),"taxa mode arm scope",scores)
    tag = "p"+str(SEEDS.index(int(seed)))
    for (n,),original in data.items():
        if (original["dataset"]!=tag or any(original[k]!=copies[n,][k]
                for k in ("dataset","genes","pairs","truth_sha256"))):
            raise ValueError("Generator differs")
        for mode,arm in product(MODES,ARMS):
            trial = jobs[n,mode,arm]
            if trial["dataset"]!=tag or trial["case"]!="dense"+n+"_"+seed:
                raise ValueError("Different study")
            status = "complete" if arm=="of" and trial["status"]=="0" else trial["status"]
            for scope in SCOPES:
                key = n,mode,arm,scope
                before,after = scores[key],confirm[key]
                target = data[n if scope=="full" else "48",]
                if (before["genes"]!=target["genes"] or before["positives"]!=target["pairs"]
                        or before["dataset"]!=tag or before["status"]!=status
                        or any(v!=before[k] for k,v in after.items())):
                    raise ValueError(("Altered predictions",key))
                if status=="complete" and scope=="full" and arm!="of":
                    for k in ("precision","recall","f1","tp","fp","fn","coverage"):
                        check(before[k],trial[k],k)
                    if trial["predicted_pairs"]!=before["calls"]:
                        raise ValueError("Wrong number of calls")
        complete = sum(scores[n,m,a,"full"]["status"]=="complete" for m,a in product(MODES,ARMS))
        yield dict(seed=seed,taxa=n,genes=original["genes"],positives=original["pairs"],
                   shared_positives=data["48",]["pairs"],truth_sha256=original["truth_sha256"],
                   attempts=len(MODES)*len(ARMS),complete=complete,matched_scores=2*complete)


def run():
    out = [row for s in SEEDS for row in block(str(s))]
    table(HERE/"R753_verified.tsv",out)


if __name__=="__main__":
    run()
