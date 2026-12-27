"""R696, R698. Derive reproducible FASTA and whole-product comparison targets."""
from collections import Counter
from itertools import product
import os
import sys

from common import HERE, PIN, REC, frozen, read, write, task_cpus, timed
from report import table
from standalone_check import (ARMS, MODES, SIZES, command, digest, inputs, products,
                              reference, rows, validate)


def source(ds, mode, arm, block):
    if block is not None:
        row, = (r for r in rows("R179_plan.tsv") if r["block"] == block and
                r["dataset"] == ds and r["mode"] == mode and
                (r["arm"] == "candidate") == (arm == "recovery"))
        return REC/"production"/row["run"], row["run"]
    if arm == "control":
        return frozen(ds, mode), "e5c44d89"
    row, = (r for r in rows("R222_ledger.tsv") if (r["dataset"],r["mode"]) == (ds,mode))
    source_dir = "production" if row["scope"]=="matched" else "confirmation"
    run = row["experiment"]
    return REC/source_dir/f"{run}-{ds}-{mode}", run


def options(args):
    if len(args)%2 or any(not k.startswith("-") for k in args[::2]):
        raise ValueError("Invalid flag/value pairs")
    values = dict(zip(args[::2], args[1::2], strict=True))
    if len(values)*2 != len(args):
        raise ValueError("Repeated option")
    return values


def validate_command(root, launch, mode, arm):
    if "flags" in launch:
        flags = launch["flags"]
    else:
        if launch["command"][1:3] != ["-m","orthohmm"]:
            raise ValueError("Unexpected CLI")
        flags = launch["command"][3:]
    canonical = command(root/"input",root,len(launch["cpus"]),mode,arm)[3:]
    def settings(items):
        if items[0] != canonical[0]:
            raise ValueError("Different input")
        if items.count("--family_recovery") != int(arm == "recovery"):
            raise ValueError("Wrong arm")
        if arm == "recovery":
            items = items.copy()
            items.remove("--family_recovery")
        return options(items[1:])
    if settings(flags) != settings(canonical):
        raise ValueError("Different options")


def record(ds, mode, arm, block, proteomes):
    base, tag = source(ds, mode, arm, block)
    launch = read(base/"manifest.json")
    metrics = read(base/"metrics.json")
    meta = metrics["metadata"]
    cpus = len(set(launch["cpus"]))
    validate_command(base,launch,mode,arm)
    if (meta["cpu_budget"] != cpus or meta["search_result_order"] != "canonical"
            or bool(meta.get("family_recovery")) != (arm == "recovery")
            or meta["accuracy_profile"] != "high_sensitivity" or metrics["status"] != "complete"):
        raise ValueError(("Unconfirmed settings",tag))
    code = PIN["app"] if arm == "control" else PIN["production_candidate"]["sha"]
    n, g = metrics["counts"]["genes"], metrics["counts"]["orthogroups"]
    if not proteomes:
        proteomes.update(launch["inputs"])
    if launch["inputs"] != proteomes or len(proteomes) != SIZES[ds]:
        raise ValueError("Different proteomes")
    data = inputs(base/"input",proteomes)
    check = products(base/"out",mode,arm)
    if (base/"validation.json").exists():
        controls = read(base/"validation.json")
        expected = dict(genes=n,groups=g,output=check["membership"],file_count=check["file_count"],
                        scientific_files=check["scientific_files"])
        if mode == "phy":
            expected.update({k:check[k] for k in ("pairs","events","tree")})
            if arm == "recovery":
                expected["recovery_sha256"] = check["evidence"]
        if any(controls[k] != v for k,v in expected.items()):
            raise ValueError(("Old and new inventories differ", tag))
    return dict(mode=mode,arm=arm,source=tag,app=code,cpus=cpus,genes=n,groups=g,
                job_number=launch["job"],manifest=digest(base/"manifest.json"),input_sha=data,**check)


def derive(ds,timing):
    proteomes, targets = {}, []
    block = "A" if ds in ("ob4","ob8") else None
    for mode,arm in product(MODES, ARMS):
        with timed(timing, f"{mode}_{arm}"):
            targets.append(record(ds,mode,arm,block,proteomes))
    return dict(inputs=[dict(filename=k,sha256=v) for k,v in sorted(proteomes.items())],
                products=targets)


def verify(ds,timing):
    results = []
    for block,mode,arm in product("BC",MODES,ARMS):
        with timed(timing, f"{block}_{mode}_{arm}"):
            folder, tag = source(ds,mode,arm,block)
            names, target = reference(ds,mode,arm)
            data = inputs(folder/"input",names)
            check = validate(folder/"out",target)
            receipt, = (r for r in rows("R179_records.tsv") if r["run"] == tag)
            if (receipt["scientific_files"] != check["scientific_files"]
                    or receipt["receipt"] != digest(folder/"verified.json")):
                raise ValueError("Receipt mismatch")
            results.append(dict(run_id=tag,mode=mode,arm=arm,block=block,input_sha=data,**check))
    if Counter(r["arm"] for r in results) != {"control":4,"recovery":4}:
        raise ValueError("Unpaired")
    return dict(checks=results)


def run(name):
    label, ds = name.split("-")
    if ds not in SIZES or task_cpus() != 1:
        raise ValueError("Single evaluator per dataset")
    dest = REC/"results"/name
    dest.mkdir()
    timing = {}
    records = (verify if label.startswith("R698") else derive)(ds,timing)
    for key,data in records.items():
        table(dest/(key+".tsv"),data)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],timing=timing,
          script=digest(HERE/"specimen_export.py"), reader=digest(HERE/"standalone_check.py"),
          files={k+".tsv":digest(dest/(k+".tsv")) for k in records}))


if __name__ == "__main__":
    run(sys.argv[1])
