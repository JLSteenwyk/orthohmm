"""R772. Bind the QfO overlap tests without treating any replay as a deployment."""
from common import HERE,REC,digest,read
from panel import rows
from report import table
from singleton_check import counts
import standalone_check as standalone
from validation_register import records


def link(label,table_name):
    root = REC/"results"/(label+"-qfo")
    receipt = root/"verified.json"
    check = read(receipt)
    row, = records(label+"_jobs",dataset="qfo")
    if (row["sha256"]!=digest(receipt) or check["job"]!=row["job"] or
            any(digest(root/p)!=v for p,v in check["files"].items())):
        raise ValueError("Invalid receipt: "+label)
    local, = rows(root/(table_name+".tsv"))
    exported, = records(label+"_"+table_name)
    if dict(dataset="qfo",**local)!=exported:
        raise ValueError("Export drift: "+label)
    return local,row["sha256"]


def verify(cold,component,old,scalar,oracle):
    if (cold["scope"]!="downstream" or cold["threads"]!="32" or
            component["scope"]!="component" or component["threads"]!="12"):
        raise ValueError("Wrong scopes")
    for k in ("first","second","final","same","different","supplement","primary",
              "memory_matches_primary","conflicts"):
        if cold[k]!=component[k]:
            raise ValueError("Repeat differs: "+k)
    if (cold["memory_matches_primary"]!="True" or cold["conflicts"]!="[]" or
            cold["different"]!="0" or not 0<int(cold["same"])<=int(cold["second"]) or
            cold["first"]!=old["hits"] or cold["second"]!=old["recovery_significant_hits"]):
        raise ValueError("Incorrect hit universe")
    if (scalar["n"]!=cold["second"] or scalar["supplement"]!=cold["supplement"] or
            any(scalar[k]!="0" for k in ("scalar_vs_original","scalar_vs_regrouped",
                   "regrouped_vs_original")) or scalar["examples"]!="[]"):
        raise ValueError("Scalar disagreement")
    if (oracle["duplicates"]!=cold["same"] or oracle["genes"]!=old["genes"] or
            oracle["bounds"]!="1" or not 0<int(oracle["ties"])<int(oracle["ranked"])):
        raise ValueError("Ranking disagreement")
    return dict(genes=oracle["genes"],primary=int(cold["first"]),secondary=int(cold["second"]),
                overlap=int(cold["same"]),new=int(cold["second"])-int(cold["same"]),
                discrepancies=0,ranked=oracle["ranked"],ties=oracle["ties"],final=cold["final"])


def run():
    cold,c = link("R768d","joins")
    component,s = link("R769b","joins")
    old,o = link("R767","checks")
    scalar,a = link("R770","scores")
    oracle,b = link("R771","ranking")
    row = verify(cold,component,old,scalar,oracle)
    for run in ("R769b","R768d"):
        if read(REC/"results"/(run+"-qfo")/"verified.json")["source"]!=o:
            raise ValueError("Different primary checkpoint")
    controls = records("R709_checks")
    if (len(controls)!=2 or any(x["final"]!=cold["final"] for x in controls)
            or {x["cpus"] for x in controls}!={"12","32"} or
            scalar["source"]!=s or oracle["source"]!=s):
        raise ValueError("Missing comparator")
    base = REC/"results/R768d-qfo"
    data = read(base/"metrics.json")
    computed = counts(base)
    if (data["status"]!="complete" or
            any(data["counts"][k]!=v for k,v in computed.items())):
        raise ValueError("Different final counts")
    _,reference = standalone.reference("qfo","seq","recovery")
    outputs = standalone.validate(base/"out",reference)
    if outputs["search"]!=old["search"] or outputs["edges"]!=old["network"]:
        raise ValueError("Different graph")
    table(HERE/"R772_crosscheck.tsv",[dict(**row,files=outputs["file_count"],
            product=outputs["scientific_files"],retry=o,downstream=c,standalone=s,scalar=a,oracle=b)])
