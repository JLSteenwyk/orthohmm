"""Check integer matching/cover certificates using array arithmetic, no solver calls."""
import numpy as np
from common import HERE, REC, digest
from panel import ENDPOINTS, rows
from report import table


def verify(doc):
    g = doc["edges"]
    w,x,y,b = [doc[k] for k in ("weights","match","cover","caps")]
    if any(a.dtype.kind not in "iu" for a in (g,w,x,y,b)):
        raise ValueError("Noninteger certificate")
    n = len(w)
    labels = np.vstack([g[:,[0,1,2,i]] for i in (3,4)])
    nodes, lk = np.unique(labels,return_inverse=True,axis=0)
    cols = np.r_[lk,np.arange(n)+len(nodes)]
    if not np.array_equal(cols,doc["cols"]):
        raise ValueError("Constraint mismatch")
    left, right, private = cols.reshape((3,n))
    weight = np.zeros(len(b),np.int64)
    np.add.at(weight,cols,np.tile(x,3))
    if min(x)<0 or np.any(weight>b):
        raise ValueError("Invalid matching")
    if min(y)<0 or np.any(y[left]+y[right]+y[private]<w):
        raise ValueError("Insufficient dual support")
    if x@w != y@b:
        raise ValueError("Not optimal")
    return x@w


def main():
    data = list(rows(HERE/"R168_certificates.tsv"))
    for row in data:
        root = REC/f"results/R168-{row['dataset']}"
        file = root/f"{row['endpoint']}_{row['scope']}.npz"
        if digest(file)!=row["certificate_sha"]:
            raise ValueError("Missing certificate")
        with np.load(file) as doc:
            if verify(doc)!=int(row["capacity"]):
                raise ValueError("Inconsistent score")
    out=[]
    for scope in dict.fromkeys(r["scope"] for r in data):
        arm = {r["endpoint"]:float(r["upper_f1"]) for r in data if r["scope"]==scope}
        if set(arm)!=set(ENDPOINTS):
            raise ValueError("Incomplete panel")
        out.append(dict(scope=scope, **{name:arm[name] for name in ENDPOINTS},
                        mean_f1_upper=sum(arm.values())/5))
    table(HERE/"R168_limits.tsv",out)


if __name__=="__main__":
    main()
