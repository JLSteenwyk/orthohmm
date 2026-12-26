"""Record only deployment hashes and experimental design; never publish raw benchmark files."""
import hashlib
import json
from pathlib import Path
from common import HERE,REC,PIN,digest,read
from fresh_cli import panel_input
from report import table
from screen_report import cost
from sim_cli import case_inputs,identity


FREEZE="912df5cb4d4bf34f69f21016811f998a4ee51a1a4e03629fa8c0c4539b4de204"
SIMULATIONS=(("R147","final","d38d85e8892ae52e9525c07524df55e0b79d6be4c7b8e6afe83efdd7aa745a9d"),
             ("R148","additional_large","07283470fe0aa4492e2632040e975548d42a86d5b03abdd82f27821ad9bfadd5"))


def check_build():
    path=REC/"frozen01.json"
    build=read(path)
    if (digest(path)!=FREEZE or build["app"]!=PIN["production_candidate"]["sha"]
            or build["status"]!="frozen" or build["dirty"] or build["files"]!=identity(REC/build["build"])):
        raise ValueError("Changed confirmation build")
    published=HERE/"R138_frozen.json"
    if published.exists():
        if digest(published)!=FREEZE:
            raise ValueError("Conflicting build receipt")
    else:
        published.write_bytes(path.read_bytes())


def simulations():
    jobs,records=[],[]
    for label,phase,sha in SIMULATIONS:
        folder=REC/"simulation"/phase
        v=folder/"verified.json"
        d=read(v)
        if (digest(v)!=sha or d["stage"]!=phase or d["manifest"]!=digest(folder/"manifest.json") or
                read(folder/"manifest.json")["confirmation"]["freeze"]!=FREEZE):
            raise ValueError("Manifest not bound to the freeze")
        jobs.append(dict(run=label,phase=phase,manifest=d["manifest"],**cost(v)))
        for row in d["datasets"]:
            _,truth,files,owners,sp=case_inputs(row,phase)
            inventory=sorted((Path(f["absolute_path"]).name,f["sha256"]) for f in files)
            if len(set(owners.values()))!=len(inventory):
                raise ValueError("Species without records")
            records.append(dict(run=label,phase=phase,seed=row["seed"],condition=row["condition"],
                proteomes=len(files),families=len(truth["families"]),genes=len(owners),
                positive_pairs=len(truth["ortholog_pairs"]),truth=row["truth_sha256"],
                input_digest=hashlib.sha256(json.dumps(inventory,separators=(",",":")).encode()).hexdigest()))
    if len(records)!=80 or len({(r["seed"],r["condition"]) for r in records})!=80:
        raise ValueError("Not the full set of test cases")
    table(HERE/"confirmation_generation.tsv",jobs)
    table(HERE/"confirmation_design.tsv",records)


def proteomes():
    records=[]
    for name in ("ob4","ob8","ob","three","qfo","ygob"):
        path,files=panel_input(name,"phy")
        if files!=panel_input(name,"seq")[1]:
            raise ValueError("Inputs differ")
        for protein_file,sha in sorted(files.items()):
            if digest(path/protein_file)!=sha:
                raise ValueError("Proteome checksum")
            records.append(dict(dataset=name,proteome=protein_file,sha256=sha))
    table(HERE/"confirmation_proteomes.tsv",records)


if __name__=="__main__":
    check_build()
    simulations()
    proteomes()
