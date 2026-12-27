"""Research only: bracket primary filter costs on small synthetic families."""
import sys
from unittest.mock import patch

import numpy as np

from orthohmm import orthohmm
from orthohmm.search import engine

ORIGINAL = engine.prefilter_candidates
SEARCH = engine.search_species_pair_indexed


def extend(base,extra,n,q,exhaustive=False):
    """Keep each ranking as a prefix of the next, including any ties."""
    arrays = []
    offsets = [0]
    for ids,off in (base,extra):
        if (len(off)!=q+1 or off[0]!=0 or off[-1]!=len(ids) or np.any(np.diff(off)<0)
            or np.any(ids<0) or np.any(ids>=n)):
            raise ValueError("Inconsistent candidates")
    for i in range(q):
        seen = {}
        for ids,off in (base,extra):
            block = ids[off[i]:off[i+1]].tolist()
            if len(block)!=len(set(block)):
                raise ValueError("Repeated nomination")
            seen.update(dict.fromkeys(block))
        if exhaustive:
            seen.update(dict.fromkeys(range(n)))
        arrays.extend(seen)
        offsets.append(len(arrays))
    return np.array(arrays,np.int32),np.array(offsets,np.int64)


def nominate(policy,query,target,**options):
    if (policy not in ("base","one","all") or options["k"]!=4 or options["min_total_hits"]!=4
            or options["max_candidates_per_query"]!=100):
        raise ValueError("Wrong primary settings")
    q,n = query.num_sequences,target.num_sequences
    if n*q>1000000:
        raise ValueError("Not the small-history panel")
    selected = ORIGINAL(query,target,**options)
    before = len(selected[0])
    if policy!="base":
        extra = ORIGINAL(query,target,**dict(options,min_total_hits=1))
        selected = extend(selected,extra,n,q,policy=="all")
    print(f"PROBE_PAIR {query.species_file} {target.species_file} {len(selected[0])} {len(selected[0])-before}",
          flush=True)
    return selected


def bracket(policy,query,target,*args,**options):
    if options.get("band_width")!=64 or options.get("candidate_policy","single")!="single":
        raise ValueError("Wrong search invocation")
    with patch.object(engine,"prefilter_candidates",lambda *a,**kw:nominate(policy,*a,**kw)):
        return SEARCH(query,target,*args,**options)


def main():
    # The production parser consumes sys.argv, not the argument to main.
    policy = sys.argv.pop(1)
    with patch.object(engine,"search_species_pair_indexed",lambda *a,**kw:bracket(policy,*a,**kw)):
        orthohmm.main(sys.argv[1:])


if __name__=="__main__":
    main()
