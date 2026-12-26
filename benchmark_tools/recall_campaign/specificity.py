"""R103. Can reciprocal or within-proteome support limit divergent copy errors?"""
import argparse
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
import dev_channels as dev
import seed_ablation as real
from common import REC,digest,timed,write
from joint import joins as base
from scope import composition
from screen_support import coalesce,Support
from reference import Dataset


def protected(groups,sp,data,lengths,mode):
    size,rich,high,mask=composition(groups,sp)
    xu,yv=data["x"],data["y"]
    a,b=groups[xu],groups[yv]
    highcopy=np.maximum(high[a],high[b])
    multiple=(high[a]>1)&(high[b]>1)
    # If either side has within-taxon competition, a shared interspecies
    # match or strong independent margin can distinguish some recent copies.
    peer=data["copy"]>=0
    rbh=data["reciprocal"]
    strong=data["score"]>=1.
    highscore=data["score"]>=1.5
    test={"any":np.ones(len(a),bool),"simple":highcopy==1,"double":highcopy<=2,
          "asymmetric":~multiple,"asym_double":~multiple&(highcopy<=2)}
    if mode=="seq":
        yield from ((name,out) for name,out in base(groups,sp,data,lengths,mode) if name=="margin_similar")
        return
    for easy,admit in test.items():
        for label,vote in (("peer",peer),("mutual",rbh),("either",peer|rbh),
                        ("confident",peer|(rbh&strong)),("high",peer|highscore),("absolute",strong),
                        ("strict",peer&rbh)):
            if easy=="any" and label!="peer":
                continue
            keep=admit|vote
            subset={k:v[keep] for k,v in data.items()}
            p=Support("protected",length=.75)
            yield easy+"_"+label,coalesce(groups,mask,size,rich,subset,lengths,p)[:2]


def run(args,dest):
    write(dest/"method.json",dict(code=digest(__file__),source=args.channel))
    clock={}
    if args.dataset=="dev":
        dev.joins=protected
        dev.run(dest,clock,extended=True)
        return
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    original=real.variants
    real.variants=lambda data:((name,extra) for name,extra in original(data) if name==args.channel)
    real.joins=protected
    real.run(d,dest,clock)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--channel",default="extended")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    run(args,dest)
