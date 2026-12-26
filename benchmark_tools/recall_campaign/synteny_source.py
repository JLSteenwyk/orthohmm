"""Obtain and pin the public POInT 2020 plant and teleost comparisons, once.

Input archives are data only. Read tar members as streams; never extract or
execute any member. Do not distribute downloaded inputs with research code.
"""
from urllib.request import urlopen
import csv

from common import HERE,REC,digest,write,read

URL="https://wgd.statgen.ncsu.edu/Downloads/"
DATA={"plant":"AtAlpha","fish":"TGD"}
BASE=REC/"synteny"
SUFFIX=("_CDS.tar.gz","_bestorthos.txt",".tre","_orderdata.tar.gz")


def expected():
    pin=HERE/"R506_sources.tsv"
    if not pin.exists():
        return {}
    with pin.open() as stream:
        return {r["name"]:r["sha256"] for r in csv.DictReader(stream,delimiter="\t")}


def links():
    yield "README.txt","README.txt"
    for name in DATA.values():
        for suffix in SUFFIX:
            yield name+"/"+name+suffix,name+suffix


def inventory(folder=BASE):
    for rel,name in links():
        path=folder/name
        if not path.is_file() or path.stat().st_size<100:
            raise ValueError(f"Missing source: {name}")
        yield dict(name=name,url=URL+rel,bytes=path.stat().st_size,sha256=digest(path))


def acquire(folder=BASE):
    folder.mkdir(exist_ok=True)
    pins=expected()
    records={}
    for rel,name in links():
        path=folder/name
        source=URL+rel
        if not path.is_file():
            tmp=path.with_suffix(path.suffix+".part")
            with urlopen(source,timeout=90) as origin,tmp.open("xb") as f:
                if origin.url!=source:
                    raise ValueError("Source redirected")
                size=0
                while data:=origin.read(2**20):
                    size+=len(data)
                    if size>128*2**20:
                        raise ValueError("Unexpected size")
                    f.write(data)
            if pins and digest(tmp)!=pins[name]:
                raise ValueError("Source changed")
            tmp.rename(path)
        records[name]=digest(path)
        print(name,path.stat().st_size,records[name],flush=True)
    if pins and pins!=records:
        raise ValueError("Downloaded archives differ from pins")
    receipt=folder/"original.json"
    details=list(inventory(folder))
    if receipt.exists():
        if read(receipt)!=details:
            raise ValueError("Original raw data changed")
    else:
        write(receipt,details)


if __name__=="__main__":
    acquire()
