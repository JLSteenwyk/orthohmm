"""R697. Tie independent file fingerprints to the exact scoring and timing panels."""
from itertools import product

from common import HERE, PIN
from endpoint_tables import keyed
from report import table
from standalone_check import SIZES, ARMS, MODES, reference, rows


def expect(record, prior, names, **aliases):
    links = {name:name for name in names.split()}
    links.update(aliases)
    for new, old in links.items():
        if record[new] != prior[old]:
            raise ValueError(("Mismatch", record["source"], new, old, record[new], prior[old]))


def verify(data, mode, arm, target, timing, ledger, observations):
    contexts = [r for r in timing if r["dataset"]==data and r["mode"]==mode and
                (r["arm"]=="candidate")==(arm=="recovery")]
    confirm = [r for r in ledger if (data,mode,arm)==(r["dataset"],r["mode"],"recovery")]
    scored = [r for r in observations if (data,mode,arm)==(r["dataset"],r["mode"],r["arm"])]
    if data.startswith("ob"):
        if sorted(r["block"] for r in contexts)!=list("ABC"):
            raise ValueError("Missing nested panel")
    elif contexts:
        raise ValueError("Unexpected nested panel")
    if len(confirm) != int(data not in ("ob4","ob8") and arm=="recovery"):
        raise ValueError("Unexpected production panel")
    if len(scored) != (0 if data in ("ob4","ob8") else 3 if data=="qfo" else 1):
        raise ValueError("Unexpected number of evaluation panels")
    for r in contexts:
        expect(target,r,"genes groups edges events tree evidence scientific_files",
               search="search_data",membership="output",pairs="native")
    for r in confirm:
        expect(target,r,"genes membership pairs events tree search edges app cpus input_sha",
               evidence="recovery", groups="orthogroups", source="experiment", job_number="job")
    for r in scored:
        if data=="ygob":
            expect(target,r,"genes groups")
        else:
            expect(target,r,"membership pairs groups",genes="proteins")
    return dict(dataset=data,mode=mode,arm=arm,nested_blocks=len(contexts),
                confirmation=len(confirm),endpoints=len(scored),files=target["file_count"],
                source=target["source"],manifest=target["manifest"])


def run():
    timing = list(rows("R179_records.tsv"))
    ledger = list(rows("R222_ledger.tsv"))
    observations = list(rows("R492_audit.tsv")) + list(rows("R158_scores.tsv"))
    if (len(keyed(timing,"run")), len(keyed(ledger,"experiment")), len(observations)) != (36,8,24):
        raise ValueError("Wrong input panels")
    data = keyed(rows("R696_products.tsv"),"dataset","mode","arm")
    if set(data) != set(product(SIZES, MODES, ARMS)):
        raise ValueError("Incorrect product collection")
    result, inventories = [], {}
    for ds in SIZES:
        if len({data[ds,m,a]["search"] for m,a in product(MODES,ARMS)}) != 1:
            raise ValueError("Different primary searches")
        for mode,arm in product(MODES,ARMS):
            names,row = reference(ds,mode,arm)
            expected = PIN["app"] if arm=="control" else PIN["production_candidate"]["sha"]
            if names != inventories.setdefault(ds,names) or row["app"] != expected:
                raise ValueError("Changed input or application")
            result.append(verify(ds,mode,arm,row,timing,ledger,observations))
    for current,previous in (("ob8","ob4"),("ob","ob8")):
        if not inventories[previous].items() < inventories[current].items():
            raise ValueError("Not nested")
    table(HERE/"R697_links.tsv",result)


if __name__=="__main__":
    run()
