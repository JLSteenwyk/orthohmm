"""R877. Keep obligations to one versus several QfO references separate."""
from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records


ENDS = {"VGNC":1,"SwissTrees":2,"TreeFam-A":4}
FIELDS = ("forced_negative","additional_negative","additional_positive","negative_already_called")


def check(data,original,bit):
    others = [k for k in ENDS.values() if k!=bit]
    order = (bit,bit+others[0],bit+others[1],7)
    rows = keyed(data,"mask")
    if set(rows)!={(str(k),) for k in order}:
        raise ValueError("Wrong obligations")
    base,left,right,joint = [rows[str(k),] for k in order]
    for r in data:
        if any(r[k]!=base[k] for k in ("configuration","arm","endpoint","unit","tp","fp","fn")):
            raise ValueError("Different unit counts")
        f,x,y,c = (int(r[k]) for k in FIELDS)
        if min(f,x,y,c)<0 or f!=x+c or c>int(r["fp"]) or y>int(r["fn"]):
            raise ValueError("Invalid implied decisions")
        if r["configuration"]=="OrthoHMM2-Seq" and (x or y):
            raise ValueError("Disjoint assignment contradicted")
    for k in (*FIELDS,"preserved"):
        if not all(int(base[k])<=int(r[k])<=int(joint[k]) for r in (left,right)):
            raise ValueError("Non-monotone conditions")
    if original is not None:
        if (any(original[k]!=base[k] for k in ("tp","fp","fn")) or
                any(int(original[old])>int(base[new]) for old,new in zip(
                ("forced_fp","omitted_negative","omitted_positive","already_called_fp"),FIELDS))):
            raise ValueError("Unit-isolated lower bound violated")
    return [{k:int(r[k]) for k in FIELDS} for r in (base,left,right,joint)]


def readback(data,inventory,prior,reference):
    end = reference["endpoint"]
    bit = ENDS[end]
    if {r["unit"] for r in data}!=set(inventory):
        raise ValueError("Different units")
    sets = [check([r for r in data if r["unit"]==unit],prior.get((unit,)),bit)
            for unit in sorted(inventory)]
    one = [r for r in data if int(r["mask"])==bit]
    if any(sum(int(r[k]) for r in one)!=int(reference[k]) for k in ("tp","fp","fn")):
        raise ValueError("Different label counts")
    rest = [k for k in ENDS if k!=end]
    for key in FIELDS:
        a,b,c,d = [sum(r[key] for r in block) for block in zip(*sets,strict=True)]
        yield dict(configuration=reference["configuration"],arm=reference["arm"],endpoint=end,
                   quantity=key,tp=reference["tp"],fp=reference["fp"],fn=reference["fn"],
                   alone=a,first=rest[0],with_first=b,second=rest[1],with_second=c,
                   joint=d,more=d-a,interaction=d-b-c+a)


def run():
    panel = records("R876_links")
    inputs = records("R827_scores",study="qfo")
    if len(panel)!=960 or len(inputs)!=36:
        raise ValueError("Missing panel")
    estimates = []
    for ref in inputs:
        all_units = dict(configuration=ref["configuration"],arm=ref["arm"],endpoint=ref["endpoint"])
        data = [r for r in panel if all(r[k]==v for k,v in all_units.items())]
        prior = keyed(records("R868_outputs",**all_units),"unit")
        units = {r["unit"] for r in records("R867_units",endpoint=ref["endpoint"])}
        if set(prior)!=({(k,) for k in units} if ref["endpoint"]!="VGNC" else set()):
            raise ValueError("Missing single-unit condition")
        results = list(readback(data,units,prior,ref))
        if ref["configuration"]=="OrthoHMM2-Seq" and ref["arm"]=="recovery":
            # Closing the clean components adds no further negative obligation.
            example, = records("R874_profiles",endpoint=ref["endpoint"],rule="clean",protect="1")
            if (int(example["fp"])!=results[0]["joint"] or
                    results[0]["joint"]!=results[-1]["joint"]):
                raise ValueError("Protected control differs from disjoint closure")
        estimates.extend(results)
    table(HERE/"R877_interaction.tsv",estimates)


if __name__=="__main__":
    run()
