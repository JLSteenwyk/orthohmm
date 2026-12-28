"""J002: matched production baselines. One fresh Slurm allocation per history."""
import argparse
from importlib.metadata import version
import os
from pathlib import Path
import shutil
from unittest.mock import patch

from Bio import SeqIO

# Import the pinned application before the historical helper adds the control to sys.path.
import stress_cli
from common import BUILD, HERE, PIN, REC, SPEED, digest, read, task_cpus, timed, write
from report import table
import joint_panel as panel

cli = stress_cli.sim_cli
ARMS = (("seq","control"), ("seq","R138"), ("phy","control"), ("phy","R138"))


def identities():
    freeze = SPEED/"head35/panel/freeze.json"
    if digest(freeze)!=PIN["panel_sha256"] or cli.identity(BUILD)!=read(freeze)["identity"]["builds"]["new"]:
        raise ValueError("Different original control")
    other = stress_cli.validate()
    return {"control":BUILD,"R138":other}


def scripts():
    files = [Path(__file__), Path(panel.__file__), Path(cli.__file__),
             Path(stress_cli.__file__), HERE/"burst_panel.py",
             HERE.parent/"speed_campaign/panel_run.py"]
    return {p.name:digest(p) for p in files}


def order(idx, view):
    sequence = list(ARMS)
    start = (idx+view) % len(sequence)
    return sequence[start:] + sequence[:start]


def verify_matched(arms):
    if sorted(arms)!=sorted(ARMS):
        raise ValueError("Incomplete factorial")
    successful = [d for d in arms.values() if d.get("status")=="complete"]
    if len({d["hit_key"] for d in successful})!=1:
        raise ValueError("Primary HMM results differ")


def run_arm(dest, mode, arm, prepared, build):
    fallback = cli.sim.failure
    with patch.object(cli.sim,"failure",lambda code,text:stress_cli.classify_failure(code,text,fallback)):
        result = cli.run_arm(dest,mode,prepared,build[arm])
    cmd = read(dest/"command.json")
    if (("--family_recovery" in cmd["cmd"]) != (arm=="R138")
            or ("--phylogeny" in cmd["cmd"]) != (mode=="phy")
            or cmd["build"]!=str(build[arm])):
        raise ValueError("Mismatched treatment")
    write(dest/"status.json",result)
    metrics = {}
    if result["status"]=="complete":
        audit = read(dest/"audit.json")
        for key in ("tp","fp","fn","precision","recall","f1","predicted_pairs"):
            if audit["result"][key]!=result[key]:
                raise ValueError("Scoring record differs")
        metrics.update(audit=digest(dest/"audit.json"),
                       hit_key=":".join(audit["outputs"][f"hit_{k}.npy"]
                                        for k in ("queries","targets","scores")))
    return dict(arm=arm, **result, **metrics, log=digest(dest/"native.log"),
                command=digest(dest/"command.json"), receipt=digest(dest/"status.json"))


def case_inputs(item):
    directory = Path(item["input"])
    if digest(item["truth"])!=item["truth_sha256"]:
        raise ValueError("Changed truth")
    truth = read(item["truth"])
    owners, species, files = {}, [], []
    for row in truth["prepared_inputs"]:
        path = directory.parent/row["path"]
        if (path.parent!=directory or path.stem in species or digest(path)!=row["sha256"]
                or path.stat().st_size!=row["bytes"]):
            raise ValueError("Unexpected input")
        species.append(path.stem)
        files.append(dict(row, absolute_path=str(path)))
        with path.open() as source:
            for seq in SeqIO.parse(source, "fasta"):
                if not seq.seq or seq.id in owners:
                    raise ValueError("Invalid gene")
                owners[seq.id] = path.stem
    if (set(directory.iterdir())!={Path(f["absolute_path"]) for f in files}
            or len(owners)!=truth["extant_genes"] or species!=truth["species"]
            or len(truth["ortholog_pairs"])!=truth["ortholog_pair_count"]
            or any(a>=b or owners[a]==owners[b] for a,b in truth["ortholog_pairs"])):
        raise ValueError("Inconsistent input universe")
    return f"{item['condition']}_{item['seed']}", truth, files, owners, species


def exercise(root, item, idx, view, builds, clock):
    prepared = case_inputs(item)
    arms = {}
    for n,(mode,arm) in enumerate(order(idx,view)):
        if shutil.disk_usage(root).free<200*1024**3:
            raise ValueError("Local reserve reached")
        name = f"{item['condition']}-{mode}-{arm}"
        with timed(clock,name):
            result = run_arm(root/name,mode,arm,prepared,builds)
        arms[mode,arm] = dict(position=n, view=item["condition"], **result)
        print(name, result["status"], result["precision"], result["recall"], flush=True)
    verify_matched(arms)
    return list(arms.values())


def run(key, output):
    spec = panel.design(key)
    if key[0]!="D" or task_cpus()!=4:
        raise ValueError("J002 is restricted to four cores and development histories")
    cpus = cli.sim.pin_cores(4)
    builds = identities()
    versions = {p:version(p) for p in ("dendropy","pyvolve","biopython","numpy","scipy")}
    tools = {k:digest(shutil.which(k)) for k in ("mafft","FastTree")}
    out = Path(os.environ["OH_JOINT"])/output
    if Path(output).name!=output or not output.startswith(f"J002-{key}"):
        raise ValueError("Unexpected trial name")
    out.mkdir()
    source = scripts()
    env = dict(job=os.environ["SLURM_JOB_ID"], spec=spec, cpus=cpus, source=source,
               dependencies=versions, tools=tools, base=digest(SPEED/"head35/panel/freeze.json"),
               recovery=digest(REC/"frozen01.json"))
    write(out/"launch.json",env)
    tmp = out/"tmp"
    tmp.mkdir()
    os.environ["TMPDIR"] = str(tmp)
    clock = {}
    with timed(clock,"generate"):
        inputs = panel.generate(out/"panel",spec)
    write(out/"inputs.json",inputs)
    trials = []
    for i,item in enumerate(inputs):
        trials.extend(exercise(out,item,int(key[1:]),i,builds,clock))
        table(out/f"{item['condition']}.tsv",trials[-4:])
    if scripts()!=source or identities()!=builds:
        raise ValueError("Changed inference code")
    table(out/"runs.tsv",trials)
    write(out/"verified.json",dict(**env,clock=clock,history=digest(out/"panel/history.json"),
          files={p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file()}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history")
    parser.add_argument("output")
    args = parser.parse_args()
    run(args.history,args.output)
