"""Portable evaluation of the finite binary numerical trees used in this study."""
import numpy as np
from numba import njit
from scipy.special import expit


ARRAYS = ("feature_idx","num_threshold","left","right","is_leaf","value")


def validate(data,width):
    if set(data)!={"intercept","sizes",*ARRAYS} or width<=0:
        raise ValueError("Unrecognized numeric model")
    count = data["sizes"]
    if (count.ndim!=1 or count.dtype.kind not in "iu" or not len(count) or np.min(count)<1
            or data["intercept"].shape!=(1,) or not np.isfinite(data["intercept"]).all()):
        raise ValueError("Missing trees or invalid baseline")
    n = sum(map(int,count))
    for k in ARRAYS:
        a = data[k]
        if a.shape!=(n,) or not np.isfinite(a).all():
            raise ValueError("Malformed numeric tree")
        if (k in ("feature_idx","left","right","is_leaf"))!=(a.dtype.kind in "iu"):
            raise ValueError("Unexpected numeric type")
    leaf = data["is_leaf"]
    feature = data["feature_idx"]
    if (np.min(leaf)<0 or np.max(leaf)>1 or np.min(feature)<0 or np.max(feature)>=width):
        raise ValueError("Invalid flag or feature index")
    offset = 0
    for size in map(int,count):
        seen = set()
        stack = [0]
        while stack:
            j = stack.pop()
            if j<0 or j>=size or j in seen:
                raise ValueError("Cycle or invalid child")
            seen.add(j)
            if not leaf[j+offset]:
                stack.extend(int(data[k][j+offset]) for k in ("left","right"))
        if len(seen)!=size:
            raise ValueError("Unreachable node")
        offset+=size


@njit(cache=True)
def _logits(x,intercept,sizes,feature,threshold,left,right,leaf,value):
    result = np.full(len(x),intercept,np.float64)
    start = 0
    for j in range(len(sizes)):
        for r in range(len(x)):
            node = start
            while not leaf[node]:
                if x[r,feature[node]]<=threshold[node]:
                    node = start+int(left[node])
                else:
                    node = start+int(right[node])
            result[r]+=value[node]
        start+=int(sizes[j])
    return result


def score(data,x,width):
    if x.ndim!=2 or x.shape[1]<width or not np.isfinite(x[:,:width]).all():
        raise ValueError("Nonfinite or unregistered features")
    validate(data,width)
    logits = _logits(x,float(data["intercept"][0]),data["sizes"],*(data[k] for k in ARRAYS))
    if not np.isfinite(logits).all():
        raise ValueError("Invalid logit")
    return expit(logits)
