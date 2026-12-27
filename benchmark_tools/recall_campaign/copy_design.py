"""R811. Bind the four matched secondary-search interventions before execution."""
from common import HERE, digest, read
from report import table
from validation_register import records

LOCK = "3a35c644dd0f16d2aade11ae1794ed3a302e16433736bc1781e8f58242e90e1e"
ROOTS = "de20af23885f131e6d413700f29459da750a6c03ff699b21cb451b33e346d72d"
CELLS = {"observed": ("R661", "R812"), "no_medium": ("R797", "R813"),
         "no_large": ("R798", "R814"), "neither": ("R799", "R815")}


def design():
    pin = digest(HERE/"R138_frozen.json")
    ref, = records("R222_ledger",experiment="R139")
    seq, = records("R222_ledger",experiment="R144")
    if (digest(HERE/"COPY_RECOVERY.md") != LOCK or pin != ref["freeze"]
            or any(ref[k] != seq[k] for k in ("input_sha", "genes", "search", "edges", "freeze"))
            or read(HERE/"R138_frozen.json")["app"] != ref["app"]):
        raise ValueError("Protocol, release or primary identity")
    plans = []
    for policy, (parent, run) in CELLS.items():
        plan, = records("R795_plans",policy=policy)
        seed, = records("R789_layers",policy=policy,stage="refined")
        can, = records("R789_layers",policy=policy,stage="candidates")
        if (any(plan[k] != can[k] for k in ("partition","sources","merges"))
                or int(seed["groups"]) - int(plan["n"]) != int(plan["joins"])
                or plan["n"] != can["groups"]):
            raise ValueError("Different partition")
        if policy == "observed" and any(ref[c] != plan[k] for c,k in (
                ("candidate","partition"),("seeds","sources"),("merges","merges"))):
            raise ValueError("R139 uses different recovery inputs")
        plans.append(dict(policy=policy,parent=parent,experiment=run,freeze=pin,control=ref["execution"],
                          refined=seed["partition"],**{k:plan[k] for k in (
                           "partition","n","sources","merges","trees","marker_sha")}))
    if len({r["partition"] for r in plans}) != 4:
        raise ValueError("Expected distinct interventions")
    return plans


def get(policy):
    plans = design()
    if plans != records("R811_plan"):
        raise ValueError("Altered bindings")
    current, = [r for r in plans if r["policy"] == policy]
    return current


def reference():
    if digest(HERE/"COPY_RECOVERY_ROOTS.md") != ROOTS:
        raise ValueError("Altered root controls")
    data = records("R530_scores",dataset="qfo",mode="phy")
    fixed = {}
    for name, mask in (("base","0"), ("root","8"), ("join","7"), ("full","15")):
        part = [r for r in data if r["mask"] == mask]
        if len(part)!=3 or {r["endpoint"] for r in part} != {"VGNC","SwissTrees","TreeFam-A"}:
            raise ValueError("Incomplete reference")
        signature, = {(int(r["native"]),r["pair_hash"]) for r in part}
        fixed[name] = signature
    qfo, = records("R222_ledger",experiment="R139")
    extra = int(qfo["cross_family_pairs"])
    if (fixed["base"] == fixed["root"] or fixed["join"][0]-fixed["base"][0] != extra
            or fixed["full"][0]-fixed["root"][0] != extra
            or fixed["full"][0] != int(qfo["packed_pairs"])):
        raise ValueError("Root and recovery contrasts changed")
    return fixed


def run():
    table(HERE/"R811_plan.tsv",design())


if __name__ == "__main__":
    run()
