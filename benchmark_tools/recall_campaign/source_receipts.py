"""R682: identify recorded driver digests in a bounded set of result receipts."""
from collections import Counter,defaultdict
from hashlib import sha256
import os
import re
import shlex
import sys
from pathlib import Path

from allocation_audit import bindings
from common import HERE,REC,PIN,digest,read,write
from experiment_history import APP,contents,git,history
from panel import rows
from report import table


FIRST = ("script","code","driver")
CUTOFF = 109775


def applications():
    originals = {}
    for h in history(PIN["app"],APP):
        raw = git("ls-tree","--full-tree","-rz",h,"--",":(top)orthohmm")
        for x in raw.split(b"\0"):
            if not x:
                continue
            header,name = x.decode().split("\t",1)
            if name.endswith((".py",".h",".c")):
                originals.setdefault(header.split()[2],(name,h))
    if not originals:
        raise ValueError("Missing application")
    return {sha256(b).hexdigest():originals[oid] for oid,b in contents(originals)}


def invocation(log):
    commands = [x.split("Command being timed: ",1)[1] for x in log.splitlines()
                if x.strip().startswith("Command being timed: ")]
    if len(commands)!=1:
        return None
    tokens = shlex.split(commands[0].strip().strip('"'))
    for t in tokens:
        p = Path(t)
        if p.suffix==".py" and p.parent==HERE:
            return p.name
    return None


def associations(doc,driver,scripts,app):
    found = set()
    unknown = {}
    application = set()
    matches = []
    for key,val in sorted(doc.items()):
        if not isinstance(val,str) or not re.fullmatch("[0-9a-f]{64}",val):
            continue
        if val in scripts:
            for item in scripts[val]:
                name = item["file"]
                found.add(name)
                if name==driver:
                    matches.append((key,item["revision"],val))
        elif val in app:
            application.add(app[val][0])
        elif key in FIRST:
            unknown[key] = val
    if len({m[-1] for m in matches})>1:
        raise ValueError("Multiple driver identities")
    label = ("exact" if matches else "no wrapper name" if not driver else
             "unresolved hash" if unknown else "no matching driver digest")
    return dict(wrapper=driver,classification=label,
           matched_fields=",".join(sorted({m[0] for m in matches})) or None,
           sha256=matches[0][2] if matches else None,
           committed_version=",".join(sorted({m[1] for m in matches})) or None,
           research_matches=",".join(sorted(found)) or None,
           application_matches=",".join(sorted(application)) or None,
           unmatched_primary=",".join(k+":"+v for k,v in unknown.items()) or None)


def run(label):
    scripts = defaultdict(list)
    for r in rows(HERE/"R681b_scripts.tsv"):
        scripts[r["sha256"]].append(r)
    app = applications()
    logs = bindings(CUTOFF)
    stamps = {int(r["job"]):r["log_sha256"] for r in rows(HERE/"R655_attempts.tsv")}
    output = []
    for path in sorted((REC/"results").glob("R*/verified.json")):
        doc = read(path)
        i = int(doc["job"])
        if i>CUTOFF:
            continue
        log = logs[i]
        if i in stamps and digest(log)!=stamps[i]:
            raise ValueError("Log drift")
        driver = invocation(log.read_text(errors="replace"))
        output.append(dict(run=path.parent.name,job=i,receipt=digest(path),
                           **associations(doc,driver,scripts,app)))
    if len({r["job"] for r in output})!=len(output):
        raise ValueError("Repeated job")
    counts = Counter(r["classification"] for r in output)
    dest = REC/"results"/label
    dest.mkdir()
    table(dest/"drivers.tsv",output)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],
        script=digest(__file__),files={"drivers.tsv":digest(dest/"drivers.tsv")},
        index=digest(HERE/"R681b_scripts.tsv"),cutoff=CUTOFF,counts=counts))


if __name__=="__main__":
    run(sys.argv[1])
