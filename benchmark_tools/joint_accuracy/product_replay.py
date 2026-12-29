"""J031. Replay saved decisions to human-readable research products without labels."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from common import digest,timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table
import mixed_stream_check as audit
import edit_products as products


def driver():
    return {**audit.driver(),**code(__file__,products,products.verify,products.verify.ancestry)}


def paths(root,mode):
    return audit.paths(root,mode)+[root/f"J029-{mode}",root/"J029-seal"]


def observed(d,folder,setting):
    before = products.load(folder,d.mode)
    data,stats = audit.replay.app.evaluate(d,setting)
    data.update(scope=d.scopes.wide,eligible=d.scopes.wide_ok)
    group,pairs,counts = products.verify.result(before.source,data)
    if counts["replaced"]!=stats["edits"]:
        raise ValueError("Different edits")
    with TemporaryDirectory(dir=base()/"tmp") as temp:
        dest = Path(temp)
        products.save(dest,before,group,pairs)
        products.double_check(dest,before,group,pairs)
        counts["groups_sha"] = digest(dest/"groups.txt")
        counts["pairs_sha"] = digest(dest/"pairs.tsv") if pairs is not None else "NA"
    return counts


def run(dest,mode):
    root = base()
    inputs,initial = sources(paths(root,mode)),driver()
    dest.mkdir()
    clock,ledger = {},[]
    prior = root/f"J029-{mode}"
    if (verify(prior)["driver"]!=audit.driver() or
            verify(root/"J029-seal")["source"][prior.name]!=digest(prior/"verified.json")):
        raise ValueError("Incorrect streamed verification")
    before = {(r["key"],r["view"]):r for r in tab(prior/"replay.tsv")}
    fitted = audit.replay.mix.folds(root,mode)
    choice = audit.replay.lock.choice(root,mode)
    for key in audit.cases.KEYS:
        with timed(clock,key):
            settings = audit.replay.deployment(fitted[key],choice)
            for view in audit.cases.views(key):
                d = audit.cases.design(root,key,view,mode)
                prior = before.pop((key,view))
                folder = audit.folder_for(root,mode,key,view)
                summary = observed(d,folder,settings)
                if (any(summary[k]!=int(prior[k]) for k in ("added","dropped","interactions"))
                        or summary["replaced"]!=int(prior["edits"])):
                    raise ValueError("Changes differ from batched replay")
                ledger.append(dict(key=key,view=view,mode=mode,**summary))
    if len(ledger)!=40 or before or initial!=driver() or inputs!=sources(paths(root,mode)):
        raise ValueError("Inputs changed or incomplete")
    table(dest/"products.tsv",ledger)
    finish(dest,clock,inputs,initial,choice=choice)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("mode",choices=audit.cases.MODES)
    opts = p.parse_args()
    run(base()/opts.output,opts.mode)
