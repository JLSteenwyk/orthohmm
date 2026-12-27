"""R857. Block-paired profiles, not CLI speed or an independent host comparison."""
from itertools import product
from math import isfinite
from statistics import median

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records


def verify(baseline,pairs):
    config = ("stock","sentinel")
    bank = keyed(baseline,"chunk","rep","method")
    data = keyed(pairs,"chunk","rep","method")
    chunks = [str(i) for i in range(52)]
    if (set(bank)!=set(product(chunks,"012",config+("lookup",))) or
            set(data)!=set(product(chunks,"012345",config))):
        raise ValueError("Incomplete paired profile bank")
    sections = []
    for k in chunks:
        r = bank[k,"0","stock"]
        keys = ("sequences","residues","unknown","reference")
        if any(any(bank[k,i,m][key]!=r[key] for key in keys) for i,m in product("012",config+("lookup",))):
            raise ValueError("Drifting emission hashes")
        for i,m in product("012345",config):
            cell = data[k,i,m]
            if (cell["reference"]!=r["reference"] or
                    int(cell["slot"])!=(int(k)+int(i)+config.index(m))%2 or
                    any(not isfinite(float(cell[x])) or float(cell[x])<=0 for x in ("seconds","cpu"))):
                raise ValueError("Broken pair or invalid resource sample")
        sections.append(r)
    values = {key:sum(int(r[key]) for r in sections) for key in ("sequences","residues","unknown")}
    if tuple(values.values())!=(234971,107574094,29840):
        raise ValueError("Wrong query set")
    for i in "012345":
        totals = {f"{m}_{x}":sum(float(data[k,i,m][x]) for k in chunks)
                  for x,m in product(("seconds","cpu"),config)}
        yield dict(rep=int(i),chunks=len(chunks),**values,**totals,
                   wall_ratio=totals["sentinel_seconds"]/totals["stock_seconds"],
                   cpu_ratio=totals["sentinel_cpu"]/totals["stock_cpu"])


def run():
    result = list(verify(records("R854_profiles"),records("R855_paired")))
    table(HERE/"R857_checks.tsv",result)
    for name in ("stock_seconds","sentinel_seconds","wall_ratio","cpu_ratio"):
        print(name,median(r[name] for r in result))


if __name__=="__main__":
    run()
