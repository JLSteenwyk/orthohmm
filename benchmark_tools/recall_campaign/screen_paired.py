"""Evaluate parallel-copy evidence, independently of all additions."""
import argparse

import numpy as np

from common import REC,timed
from parallel_copies import quantify, policies, apply_paired
from screen_balanced import load, Dataset, Outcome, screen
from screen_bridge import get_hits


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/"results"/args.run
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"inputs"):
        d=Dataset(args.dataset)
        seq,tree=load(d.name)
        before=[Outcome(r,groups=seq) for r in d.refs]
    with timed(clock,"anchor_map"):
        data=quantify(tree,d.sp,get_hits(d))
        np.savez(dest/"support.npz",**data)
    trial=((p.name,apply_paired(seq,tree,data,p)) for p in policies())
    screen(d,dest,trial,before,len(np.unique(seq)),clock)
