"""R432: condition previously omitted speciation calls on separate sequence evidence."""
import os
import sys

import numpy as np

from retained_effect import views
from common import REC,digest,timed,write
from reference import Dataset
from report import table
from screen_combine import cache
from screen_divergence import calls,assess


def choices(votes,overlap,align,availability,rate):
    hit,margin,peer,cross,direct,recent,_ = align.T
    both = votes["vote"]==2
    clear = (votes["other"]==0)&(cross<=0)&(hit>0)
    corroborated = clear&(votes["vote"]>0)
    leader = clear&(margin>0)
    isolated = overlap==0
    consistent = clear&((direct>0)|(recent>0))
    normal = availability&(rate<=np.log(1.5))
    yield "all",np.ones(len(hit),bool)
    yield "reciprocal",both
    yield "hmm",corroborated
    yield "leader",leader
    yield "quartet",consistent
    yield "away",isolated
    yield "clear",clear
    yield "away_or_confirmed",clear&(isolated|both)
    yield "competing",clear&((margin>0)|(recent>0))
    yield "track",clear&((direct>0)|(recent>0))&(margin>0)
    yield "crown",clear&((peer>0)|(recent>0))
    yield "relative",clear&normal
    yield "normal_copies",leader&normal
    yield "normal_quartet",consistent&normal
    yield "normal_or_reciprocal",clear&(normal|both)
    yield "normal_or_isolated",clear&(normal|isolated)
    yield "normal_or_sister",clear&(normal|(recent>0))


def variants(bits,free,votes,tree,align,rates):
    if not np.array_equal(bits["keys"],tree["keys"]):
        raise ValueError("Resolution problem")
    target = np.flatnonzero(free)
    any_ = np.logical_or.reduce([v>0 for k,v in bits.items() if k not in ("unchanged","keys")])
    subset = any_[target]
    ids = target[subset]
    keys = bits["keys"][ids]
    if not np.array_equal(keys,votes["keys"][subset]):
        raise ValueError("Unaligned evidence")
    gates = list(choices({k:v[subset] for k,v in votes.items()},tree["shadow"][ids],
                         align["values"][ids],rates["complete"][ids],rates["local"][ids]))
    policies = {k:v[ids] for k,v in views(bits,free)}
    for threshold in ("weak70","weak90"):
        policies[threshold+"_both"] = np.minimum(policies[threshold+"_d1"],policies[threshold+"_d2"])
    for tag,row in policies.items():
        for key,condition in (("possible",row>0),("certain",row>=3),("strict",row==7)):
            for kind,retain in gates:
                yield f"{tag}:{key}:{kind}",keys[condition&retain]


def run(dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"setup"):
        d = Dataset("qfo")
    source,current,_,old,tree,align,votes,free = calls(d,clock)
    with timed(clock,"read"):
        bits = cache(d,"R430","resolutions")
        rates = cache(d,"R170","features")
    with timed(clock,"screen"):
        choices_ = variants(bits,free,votes,tree,align,rates)
        table(dest/"scores.tsv",assess(d,source,current,old,choices_))
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
         code=digest(__file__),source=["R430","R135","R119","R122","R123","R170"],
         files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
