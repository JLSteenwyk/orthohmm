"""R205: test species/sequence concordance for a disputed overlap event."""
import os
import sys
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from common import REC,digest,write,timed
from reference import Dataset
from report import table
from screen_combine import cache
from screen_divergence import calls,assess
from stress_cli import validate


def policies(info,events,align,votes,features):
    # The split and the taxon assignment are external to this pair's identity.
    unique=info["placed"]
    agree=info["assignment"]>0.
    recent=info["recent"]>0.
    binary=info["binary"]
    singles=info["ncopies"]==2
    clear=(align[:,1]>.025)&(align[:,3]<=0)
    rate=features["complete"]&(features["log_excess"]<=np.log(1.25))
    other=events["shadow"]==0
    match=(votes["vote"]>0)&(votes["other"]==0)
    for event,proposed in (
            ("split",unique),("both",unique&info["both"]),
            ("partial",info["partial"]),("sisters",recent),
            ("recent",recent&singles),("concordant",unique&recent),
            ("agreement",agree),("strong",info["assignment"]>.025),
            ("agreement_two",agree&singles),("two_each",unique&(info["breadth"]>=2)),
            ("concordant_or_agree",unique&(recent|agree)),
            ("concordant_or_pure",unique&(recent|~info["both"])),
            ("sisters_or_agree",recent|agree),("local",info["recent"]>-.025),
            ("supported",info["partial"]&recent)):
        for label,evidence in (
            ("event",True),("separate",other),("clear",clear),("clear_others",clear&other),
            ("rate",rate),("clear_rate",clear&rate),("rate_safe",rate&clear&other),
            ("hmm",match),("hmm_clear",match&clear),("no_rival",(votes["other"]==0)&clear)):
            yield event+"_"+label,binary&proposed&evidence


def run(d,dest):
    validate()
    dest.mkdir()
    clock={}
    source,prior,_,baseline,tree,q,votes,free=calls(d,clock)
    with timed(clock,"align"):
        info=cache(d,"R204b","placement")
        features=cache(d,"R170","features")
        mask=tree["copies"]==1
        if np.any(mask&~free) or not np.array_equal(info["keys"],tree["keys"][mask]):
            raise ValueError("Different ambiguous events")
        events={k:v[mask] for k,v in tree.items()}
        hits={k:v[mask[free]] for k,v in votes.items()}
        rates={k:v[mask] for k,v in features.items()}
        aligned=q["values"][mask]
        if not np.array_equal(hits["keys"],events["keys"]):
            raise ValueError("Hit disagreement")
        del features,q,tree,votes
    with timed(clock,"screen"):
        choices=policies(info,events,aligned,hits,rates)
        result=assess(d,source,prior,baseline,((name,info["keys"][selected]) for name,selected in choices))
    table(dest/"scores.tsv",result)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),upstream=["R119","R122","R123","R135","R170","R204b"],
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
