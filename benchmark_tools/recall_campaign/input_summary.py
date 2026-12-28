"""R1025. Connect the input reconstruction receipts to the 24 recorded products."""
from collections import Counter
from itertools import product
from re import fullmatch

from common import HERE
from endpoint_tables import keyed
from report import table
from standalone_check import SIZES, stamp
from validation_register import records


def check(ok, label):
    if not ok:
        raise ValueError(label)


def one(name, **kwargs):
    rec, = records(name, **kwargs)
    return rec


def comparator():
    c = one("R1022_comparator")
    query = dict(study="three",configuration="SonicParanoid")
    scored = one("R827_scores", **query)
    check(c["study"]==query["study"] and c["configuration"]==query["configuration"]
          and c["files"]=="12" and one("R667_inventory",**query)["sha256"]
          == c["normalized"] == scored["prediction"] and all(c[k]==scored[k] for k in ("tp","fp","fn")),
          "SonicParanoid comparator identity")


def reconstruct():
    sources = keyed(records("R1022_downloads"), "study", "name")
    files = keyed(records("R1022_files"), "study", "filename")
    old = keyed(records("R696_inputs"), "dataset", "filename")
    actual = keyed(records("R1023_inputs"), "design", "filename")
    totals = []
    check({k for k in old if k[0] not in ("ob4","ob8")} == set(files)
          and len(files)==118 and set(actual)==set(old)
          and len(actual)==130, "Reconstruction inventory")
    check(Counter(k[0] for k in sources)=={"ob":12,"ygob":3,"qfo":1,"three":12}, "Source coverage")
    check(Counter(r["status"] for r in sources.values())==
          {"git_commit":12, "versioned_match":11, "historical_copy_required":1,
           "corrected_archive":1,"v7_match":3}, "Source status")
    for key, src in sources.items():
        check(int(src["bytes"])>0 and fullmatch("[a-f0-9]{64}",src["sha256"])
              and src["url"].endswith("/"+key[1]), "Source address")
    for design, n in SIZES.items():
        group = {name: r for (k,name),r in actual.items() if k==design}
        manifest = stamp({name:r["sha256"] for name,r in group.items()})
        genes = sum(int(r["proteins"]) for r in group.values())
        products = records("R696_products", dataset=design)
        check(len(group)==n and len(products)==4 and
              {(p["mode"],p["arm"]) for p in products}==set(product(("seq","phy"),("control","recovery")))
              and all(p["genes"]==str(genes) and p["input_sha"]==manifest for p in products),
              "Input manifest or protein count")
        for name, r in group.items():
            check(r["input_manifest"]==manifest and old[design,name]["sha256"]==r["sha256"]
                  and int(r["proteins"])>0 and int(r["bytes"])>0, "Input identity")
        totals.append(dict(design=design, proteomes=n, proteins=genes, products=len(products),
                           input_manifest=manifest))
    for a,b in (("ob4","ob8"),("ob8","ob")):
        for (design,name),r in actual.items():
            if design==a:
                check((b,name) in actual and all(r[t]==actual[b,name][t] for t in ("bytes","sha256","proteins")),
                      "Nested file membership")
    panel = []
    for key, row in files.items():
        study, name = key
        d = sources[study,row["source"]]
        observed = actual[key]
        check(all(observed[t]==row[t] for t in ("sha256","bytes")), "Stage mismatch")
        if study=="ob":
            check(row["operation"]=="unchanged" and row["sha256"]==d["sha256"],"OrthoBench input")
        if study=="qfo":
            check(row["operation"].endswith("/"+name) and "updated_UP000008143" in row["source"],
                  "Corrected QfO")
        if study=="three":
            check(row["operation"]==("gzip_remove_stops" if name=="Dani.fasta" else "gzip"),
                  "Three Kingdoms transformation")
        panel.append(dict(study=study, filename=name, identifier=row["identifier"],
                          proteins=observed["proteins"], bytes=observed["bytes"], sha256=observed["sha256"],
                          source=row["source"], operation=row["operation"], status=d["status"],
                          ob4=int(("ob4",name) in actual),ob8=int(("ob8",name) in actual)))
    return totals, panel


def moving(panel):
    r = one("R1024_provider")
    target, = [t for t in panel if t["status"]=="historical_copy_required"]
    origin, = [s for s in records("R1022_downloads") if s["name"]==target["source"]]
    check(r["url"]==origin["url"] and target["source"]=="UP000186698_8355.fasta.gz"
          and r["filename"]==target["filename"]=="Xeno.fasta"
          and r["study"]==target["study"]=="three" and r["current_release"]=="2026_04",
          "Provider snapshot")
    check(r["same_archive"]==r["same_fasta"]=="False" and r["compressed"]!=origin["sha256"]
          and r["fasta"]!=target["sha256"] and r["proteins"]!=target["proteins"],
          "Different provider outcome")


def run():
    comparator()
    designs, panel = reconstruct()
    moving(panel)
    table(HERE/"R1025_designs.tsv", designs)
    table(HERE/"R1025_inventory.tsv", panel)
