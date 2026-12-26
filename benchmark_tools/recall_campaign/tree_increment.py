"""Run R521b's fixed benchmark with an explicitly verified nearer parent."""
import sys
from unittest.mock import patch

import tree_bench as tb
from common import REC,digest,read


def select(earlier,later):
    if earlier==later:
        raise ValueError("No change")
    before,after=(read(REC/(build+".json")) for build in (earlier,later))
    if before["leiden"]!=after["leiden"]:
        raise ValueError("Different graph library")
    a,b=before["files"],after["files"]
    diff={k for k in a.keys()|b.keys() if a.get(k)!=b.get(k)}
    diff.discard("search/csrc/hmm_viterbi_cuda.so")
    if not diff or diff-{"phylogeny.py","phylogeny_pipeline.py"}:
        raise ValueError("Not a tree-only change")
    return sorted(diff)


def run(ds,dest,parent,build):
    print("changes",select(parent,build),"driver",digest(__file__),flush=True)
    with patch.object(tb,"PARENT",parent):
        tb.run(ds,dest,build)


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3],sys.argv[4])
