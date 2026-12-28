"""Independent root membership checks, including within-taxon co-members."""
import numpy as np


def founders(obs):
    lookup = {}
    return np.asarray([lookup.setdefault(obs.case.origins[g],len(lookup)) for g in obs.names],
                       dtype=np.int64)


def compare(reference,prediction):
    if len(reference)!=len(prediction) or not len(reference) or min(reference)<0 or min(prediction)<0:
        raise ValueError("Invalid membership")
    # One count per nonempty intersection, not a dense group cross-product.
    n = int(prediction.max())+1
    a,b = np.bincount(reference),np.bincount(prediction)
    key,names = np.unique(reference.astype(np.int64)*n+prediction,return_counts=True)
    x,y = divmod(key,n)
    precision = float(np.sum(names**2/b[y])/len(reference))
    recall = float(np.sum(names**2/a[x])/len(reference))
    return dict(groups=int(np.count_nonzero(b)),fragmented=int((np.bincount(x)>1).sum()),
                mixed=int((np.bincount(y)>1).sum()),gene_p=precision,gene_r=recall,
                gene_f1=2*precision*recall/(precision+recall))
