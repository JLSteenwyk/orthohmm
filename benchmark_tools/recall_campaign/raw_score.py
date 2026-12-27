"""Recalculate scores from frozen reference files and predictions, without old scorer outputs.

Prints JSON. Supply the tool output directory for OrthoHMM2 or the matched
prediction file from R667 for an external method. This is a readback of
fixed products, not the official QfO workflow or a prediction generator.
"""
import argparse
import json
from math import fsum, isfinite
from pathlib import Path

import direct_groups
import direct_qfo
import standalone_check as cli


STUDIES = {"ob":"OrthoBench","three":"Three Kingdoms","ygob":"YGOB","qfo":"QfO"}
OURS = {"OrthoHMM2-Phy":"phy","OrthoHMM2-Seq":"seq"}
RAW = ("tp","fp","fn")
RATES = ("precision","recall","f1")


def references(study,folder):
    inventory = [r for r in cli.rows("R826_sources.tsv") if r["study"]==study]
    expected = {r["source"]:r["sha256"] for r in inventory}
    count = {"ob":81,"three":1,"ygob":1,"qfo":4}[study]
    if len(expected)!=count or len(inventory)!=count:
        raise ValueError("Different source inventory")
    for key,wanted in expected.items():
        p = Path(key)
        if p.is_absolute() or ".." in p.parts or cli.digest(folder/p)!=wanted:
            raise ValueError("Reference differs: "+key)
    if study=="ob":
        present = {p.relative_to(folder).as_posix() for sub in ("","low_certainty_assignments")
                   for p in (folder/sub).glob("RefOG*.txt")}
        if present!=expected.keys():
            raise ValueError("Different OrthoBench reference list")
    return expected


def proteomes(study,folder):
    manifest,data = cli.reference(study,"seq","control")
    cli.inputs(folder,manifest)
    owners = {}
    for name in sorted(manifest):
        taxon = Path(name).stem
        with (folder/name).open() as stream:
            for row in stream:
                if row.startswith(">"):
                    gene = row[1:].split()[0]
                    if gene in owners:
                        raise ValueError("Repeated gene name")
                    owners[gene] = taxon
    if len(owners)!=int(data["genes"]) or len(set(owners.values()))!=len(manifest):
        raise ValueError("Different proteome dimensions")
    return owners,data["input_sha"]


def prediction(study,method,arm,location):
    if method in OURS:
        if arm not in cli.ARMS:
            raise ValueError("OrthoHMM2 needs control or recovery")
        mode = OURS[method]
        _,record = cli.reference(study,mode,arm)
        if study=="qfo" and mode=="phy":
            return location/cli.PAIRS,"native",record["pairs"]
        return location/cli.GROUPS,"named",record["membership"]
    if arm!="external" or study=="ygob":
        raise ValueError("Not a matching comparator")
    row, = [r for r in cli.rows("R667_inventory.tsv")
            if (r["study"],r["configuration"])==(study,method)]
    return location,row["parser"],row["sha256"]


def counts(data):
    if not data or any(len(r)!=4 or min(r)<0 or r[3]<=0 or not all(map(isfinite,r)) for r in data):
        raise ValueError("Invalid family counts")
    totals = tuple(fsum(column) for column in list(zip(*data,strict=True))[:3])
    if any(not x.is_integer() for x in totals):
        raise ValueError("Unbalanced cross-family error")
    return tuple(map(int,totals))


def summary(endpoint,data):
    total = counts(data)
    n = len(data)
    if endpoint in direct_qfo.ENDS:
        # Two pseudocounts on each side; mean each axis before the F1 score.
        p,r = [round(fsum((z[0]+2)/(z[0]+z[i]+4) for z in data)/n,8) for i in (1,2)]
    else:
        t,f,m = [fsum(z[i]*z[3] for z in data) for i in range(3)]
        p = t/(t+f) if t+f else 0.
        r = t/(t+m) if t+m else 0.
    f1 = 2*p*r/(p+r) if p+r else 0.
    return dict(zip((*RAW,*RATES),(*total,p,r,f1),strict=True))


def sufficient(data):
    return cli.stamp([[float(x) for x in r] for r in data])


class Study:
    def __init__(self,study,inputs,ref):
        self.study = study
        self.folder = ref
        self.manifest = references(study,ref)
        self.owners,self.input_sha = proteomes(study,inputs)
        self.qfo = direct_qfo.Panel(ref,self.owners) if study=="qfo" else None

    def read(self,method,arm,location):
        file,parser,expected = prediction(self.study,method,arm,location)
        if cli.digest(file)!=expected:
            raise ValueError("Not the archived matched prediction")
        if self.qfo:
            observations,stats = self.qfo.score(file,parser)
        else:
            data,stats = direct_groups.score(self.study,self.folder,self.manifest,self.owners,
                                            file,parser,method in OURS)
            observations = {STUDIES[self.study]:data}
        info = dict(study=self.study,configuration=method,arm=arm,parser=parser,prediction=expected,
                    inputs=self.input_sha,references=cli.stamp(self.manifest),**stats)
        return [dict(**info,endpoint=k,units=len(v),counts_sha=sufficient(v),**summary(k,v))
                for k,v in observations.items()]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",choices=STUDIES)
    p.add_argument("method",help="Exact configuration in R667 or OrthoHMM2-Seq/OrthoHMM2-Phy")
    p.add_argument("arm",choices=(*cli.ARMS,"external"))
    p.add_argument("input",type=Path,help="R696 directory of input proteomes")
    p.add_argument("reference",type=Path,help="Study-specific directory with R826 reference inputs")
    p.add_argument("prediction",type=Path,help="OrthoHMM2 out directory or R667 comparator file")
    args = p.parse_args()
    result = Study(args.study,args.input,args.reference)
    print(json.dumps(result.read(args.method,args.arm,args.prediction),sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
