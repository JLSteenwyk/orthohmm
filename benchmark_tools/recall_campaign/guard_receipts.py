"""R998. Check compact release evidence without requiring benchmarks or local packages."""
import re

from common import HERE, digest, read
from endpoint_tables import keyed
import package_coverage
from report import table
from validation_register import records


MODIFIED = {"compact_recovery.py","recovery_evidence.py"}
CUDA = "search/csrc/hmm_viterbi_cuda.so"
COMMON = ("search_data","partition","output","scientific_files","edges")
PHY = ("native","tree","events","evidence","candidates","gene_trees","alignments")


def checksum(s):
    return re.fullmatch("[0-9a-f]{64}",s) is not None


def contract(rows):
    got = keyed(rows,"origin","route","case","dataset")
    totals = {"agree":0,"conflict":0}
    for i,origin in enumerate(("none","both","primary","secondary","single")):
        for route,a,b in (("sparse",24,60),("compact",12,48)):
            for name in totals:
                if name=="conflict" and i==0:
                    continue
                left,right = [got.pop((origin,route,name,tag)) for tag in ("jit","fallback")]
                if (not checksum(left["proof"]) or left["proof"]!=right["proof"]
                        or left["comparisons"]!=right["comparisons"]
                        or int(left["comparisons"])!=(b if i else a)):
                    raise ValueError("Contradiction test")
                totals[name] += int(left["comparisons"])
    if got:
        raise ValueError("Extra comparison")
    return totals


def build(base,current,rows):
    if (base["status"]!="frozen" or current["status"]!="frozen" or base["dirty"] or current["dirty"]
            or any(base[k]!=current[k] for k in ("leiden","python","driver","script"))):
        raise ValueError("Not equivalent builds")
    for name,targets in (("sources",{"orthohmm/"+k for k in MODIFIED}),("files",MODIFIED)):
        a,b = base[name],current[name]
        changes = {k for k in a if a[k]!=b.get(k)}
        if name=="files":
            changes.discard(CUDA)
        if a.keys()!=b.keys() or changes!=targets:
            raise ValueError("Change outside the guard")
    files = keyed(rows,"file")
    for k,sha in current["files"].items():
        proof = files.pop((k,))
        if (proof["app"]!=current["app"] or proof["released"]!=sha or not checksum(sha)
                or int(proof["exercised_cpu"])!=int(k!=CUDA)
                or (k!=CUDA and proof["tested"]!=sha)
                or int(proof["rank_check"])!=int(k in MODIFIED)
                or (k in MODIFIED and current["sources"]["orthohmm/"+k]!=sha)):
            raise ValueError("Source discrepancy")
    if files:
        raise ValueError("Extra file")
    return len(current["files"])-1


def products(rows,original,source,release,job):
    out = []
    data = keyed(rows,"mode")
    if len(data)!=2 or source==release:
        raise ValueError("Mode or release")
    for mode,prior,count in (("seq","R179A02-ob4-seq",0),("phy","R179A03-ob4-phy",len(PHY))):
        v,r = data[mode,],original[prior,]
        if (v["prior"]!=prior or v["run"]!="R962-ob4-"+mode or v["job"]!=job
                or r["freeze"]!=source or v["freeze"]!=release or r["mode"]!=mode
                or r["receipt"]!=v["prior_receipt"] or r["receipt"]==v["receipt"]
                or any(not checksum(v[k]) for k in ("samples","receipt","prior_receipt"))
                or any(t["dataset"]!="ob4" or t["pilot"]!="False" or t["recovery"]!="True" for t in (v,r))):
            raise ValueError("Earlier product or freeze")
        for k in (*COMMON,*PHY):
            if v[k]!=r[k] or (v[k]!="NA" if not count and k in PHY else not checksum(v[k])):
                raise ValueError("Different scientific inventory")
        for k in ("genes","groups"):
            if int(v[k])<=0 or v[k]!=r[k]:
                raise ValueError("Different group or gene total")
        out.append(dict(mode=mode,job=job,earlier_job=r["job"],genes=v["genes"],groups=v["groups"],
                        common=len(COMMON),phy=count,release=release,original=source,
                        inventory=v["scientific_files"]))
    return out


def run():
    trial = read(HERE/"R961_frozen.json")
    n = build(read(HERE/"R540_frozen.json"),trial,records("R961_sources"))
    totals = contract(records("R959_contract"))
    suite = package_coverage.verify("R960","R961")
    observed = keyed(records("R961_tests"),"suite")
    jobs = keyed(records("R960_jobs"),"job")
    if len(jobs)!=len(suite) or len(observed)!=len(suite):
        raise ValueError("Missing suites")
    for row in suite:
        actual = observed[row["suite"],]
        detail = jobs[row["job"],]
        if (any(str(v)!=actual[k] for k,v in row.items()) or detail["status"]!="0"
                or not checksum(detail["receipt"]) or row["suite"]!="r960"+detail["dataset"]
                or (row["suite"]=="r960int" and int(row["skipped"]))):
            raise ValueError("Suite mismatch or integration omission")
    job, = records("R962_launch")
    if job["dataset"]!="ob4":
        raise ValueError("Different input")
    results = products(records("R962_products"),keyed(records("R179_records"),"run"),
                       digest(HERE/"R138_frozen.json"),digest(HERE/"R961_frozen.json"),job["job"])
    table(HERE/"R998_products.tsv",results)
    table(HERE/"R998_suites.tsv",[dict(**v,**totals,matched_files=n) for v in suite])
