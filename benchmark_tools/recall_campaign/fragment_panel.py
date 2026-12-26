"""R302. Paired censoring of simulated observations without changing true relationships."""
import hashlib
import os
from pathlib import Path
import sys

from Bio import SeqIO

import sim_cli as cli
from common import ARCHIVE,PIN,REC,digest,read,timed,verify,write
from report import table

CONDITIONS = ("baseline","divergent")
SEEDS = tuple(range(20261101,20261111))
SHARDS = 4
FROZEN = REC/"frozen01"


def identity():
    verify()
    frozen = REC/"frozen01.json"
    if digest(frozen)!=PIN["production_candidate"]["freeze_sha256"] or cli.identity(FROZEN)!=read(frozen)["files"]:
        raise ValueError("Changed R138")
    return dict(control=PIN["panel_sha256"],
                recovery=digest(frozen),cli=digest(cli.__file__),source=digest(__file__))


def choice(names,seed):
    if len(set(names))!=len(names):
        raise ValueError("Duplicate identifier")
    def rank(name,tag):
        return hashlib.sha256(f"R302:{seed}:{tag}:{name}".encode("utf8")).digest()
    keep = sorted(names,key=lambda k:(rank(k,"mask"),k))[:(len(names)+2)//4]
    return {k:("left" if rank(k,"side")[0]%2 else "right") for k in keep}


def shortened(seq,side):
    if not seq:
        raise ValueError("Empty observation")
    length = (len(seq)+1)//2
    if side=="left":
        return seq[:length]
    if side=="right":
        return seq[-length:]
    if side is None:
        return seq
    raise ValueError("Unrecognized terminal choice")


def derive(prepared,seed,base,check):
    name,truth,files,owners,species = prepared
    if not check:
        base.mkdir()
    observations,masked,inputs,seen = [],{},[],set()
    for entry in files:
        path = Path(entry["absolute_path"])
        genes = list(SeqIO.parse(path,"fasta"))
        names = [r.id for r in genes]
        if seen&set(names) or any(r.id!=r.description for r in genes):
            raise ValueError("Unexpected identifier format")
        seen.update(names)
        source = {owners[k] for k in names}
        if len(source)!=1:
            raise ValueError("Invalid input taxon")
        selected = choice(names,seed)
        masked.update(selected)
        seq = {r.id:shortened(str(r.seq),selected.get(r.id)) for r in genes}
        data = "".join(f">{k}\n{seq[k]}\n" for k in names).encode("ascii")
        target = base/path.name
        if check:
            if target.read_bytes()!=data:
                raise ValueError("Censoring is not reproducible")
        else:
            with target.open("xb") as stream:
                stream.write(data)
        inputs.append(dict(absolute_path=str(target),path=entry["path"],bytes=len(data),sha256=digest(target)))
        observations.append(dict(case=name,seed=seed,taxon=next(iter(source)),genes=len(names),
               affected=len(selected),left=sum(side=="left" for side in selected.values()),
               original=sum(len(r.seq) for r in genes),observed=sum(map(len,seq.values())),
               parent=entry["sha256"],censored=inputs[-1]["sha256"]))
    if set(owners)!=seen or len(seen)!=sum(r["genes"] for r in observations):
        raise ValueError("Changed universe")
    return (name,truth,inputs,owners,species),masked,observations


def cases():
    cases = {(r["condition"],int(r["seed"])):r for r in cli.sim.cases(ARCHIVE) if r["condition"] in CONDITIONS}
    if set(cases)!={(k,i) for k in CONDITIONS for i in SEEDS}:
        raise ValueError("Missing simulated panel")
    return cases


def run(dest):
    locked = identity()
    dest.mkdir()
    clock,metadata,observations = {},{},[]
    panel = cases()
    for i in SEEDS:
        reference = None
        for k in CONDITIONS:
            with timed(clock,f"{k}_{i}"):
                row = panel[k,i]
                clean = cli.case_inputs(row,"dev")
                name = clean[0]
                result,mask,entries = derive(clean,i,dest/name,False)
                roster = (clean[3],mask)
                if (reference is not None and roster!=reference) or name in metadata:
                    raise ValueError("Non-paired history or repeated case")
                reference = roster
                metadata[name] = dict(condition=k,seed=i,truth=row["truth_sha256"],mask=mask,
                                      inputs={v["path"]:v["sha256"] for v in result[2]})
                observations.extend(entries)
    write(dest/"manifest.json",metadata)
    table(dest/"inventory.tsv",observations)
    write(dest/"verified.json",dict(dataset="dev",tools=locked,clock=clock,job=os.environ["SLURM_JOB_ID"],
             files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))
    print("panel",digest(dest/"verified.json"))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
