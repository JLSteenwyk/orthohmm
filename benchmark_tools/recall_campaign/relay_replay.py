"""R599. Insert independently scored relay hits at graph construction, before profile growth."""
from dataclasses import dataclass
import sys

import numpy as np
from common import REC, digest, read, timed


def choose(e,n,channel):
    k = e["keys"]
    sig = e["evalue"]<1e-4
    x,y = np.divmod(k,n)
    if len(k)!=2*len(e["undirected"]) or np.any(np.diff(k)<=0) or np.any(x==y):
        raise ValueError("Incorrect query order")
    if channel=="mutual":
        reverse = np.searchsorted(k,y*n+x)
        if not np.array_equal(k[reverse],y*n+x):
            raise ValueError("Unpaired proposals")
        mutual = e["undirected"][(e["ranks"]>0).all(axis=1)]
        sig &= sig[reverse] & np.isin(np.minimum(x,y)*n+np.maximum(x,y),mutual)
    elif channel!="full":
        raise ValueError(channel)
    return sig


def extra(name,n,channel,novel=False):
    root = REC/f"results/R597-{name}"
    path = root/"rescored.npz"
    stamp = read(root/"verified.json")
    if digest(path)!=stamp["files"][path.name] or stamp["dataset"]!=name:
        raise ValueError("Unverified relay hits")
    with np.load(path) as f:
        e = dict(f)
    keep = choose(e,n,channel)
    if novel:
        keep &= ~e["old"]
    x,y = np.divmod(e["keys"][keep],n)
    return (x.astype(np.int32),y.astype(np.int32),e["score"][keep]),digest(root/"verified.json")


@dataclass
class Trial:
    dataset: str
    channel: str
    resolution: float = .1
    factor: float = 1.

    def hits(self,q,t,s,sp,provenance):
        addition,proof = extra(self.dataset,len(sp),self.channel)
        provenance["relay"] = proof
        provenance["driver"] = digest(__file__)
        if (sp[addition[0]]==sp[addition[1]]).any():
            raise ValueError("Within-species relay")
        print(self.channel,len(q),len(addition[0]),flush=True)
        return tuple(np.concatenate((old,new)) for old,new in zip((q,t,s),addition,strict=True))


def run(dataset,folder,channel):
    from screen_graph import assess,replay
    dest = REC/"results"/folder
    clock = {}
    with timed(clock,"replay"):
        replay(dataset,dest,Trial(dataset,channel))
    with timed(clock,"data"):
        from reference import Dataset
        d = Dataset(dataset)
    assess(d,dest,dest,clock,"relay_"+channel)


if __name__=="__main__":
    from common import BUILD
    sys.path.insert(0,str(BUILD))
    run(*sys.argv[1:])
