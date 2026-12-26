from collections import defaultdict
import shutil
import subprocess
import numpy as np
import pytest

import rival_search as model
from common import HERE
from test_spaced_search import batch


@pytest.fixture(scope="module")
def library(tmp_path_factory):
    cc = shutil.which("gcc")
    if not cc:
        pytest.skip("rival search requires GCC")
    lib = tmp_path_factory.mktemp("rivals")/"lib.so"
    subprocess.run([cc,"-O3","-fopenmp","-fPIC","-Wall","-Wextra","-Werror","-std=c11","-shared",
                    str(HERE/"rival_kernel.c"),"-o",str(lib)],check=True)
    return lib


def brute(records,send,targets,width):
    positions = range(5) if width==5 else (0,1,3,5,7,8)
    maximum = 512 if width==5 else 32
    matrix = model.search.engine.get_matrix("BLOSUM62")
    def seeds(i):
        code = model.search.reduced(batch([records[i]]))
        for k in range(len(code)-width+1):
            value = tuple(code[k+j] for j in positions)
            if max(value)<9:
                yield k,value
    index = defaultdict(list)
    for y in targets:
        for j,value in seeds(y):
            index[value].append((y,j))
    out = []
    for x in send:
        scores = defaultdict(int)
        for i,value in seeds(x):
            if len(index[value])>maximum:
                continue
            for y,j in index[value]:
                a,b = records[x],records[y]
                if max(len(a),len(b))>3*min(len(a),len(b)):
                    continue
                def weight(k):
                    u,v = a[i+k],b[j+k]
                    return int(matrix[u,v]) if max(u,v)<20 else -3
                total = sum(weight(k) for k in range(width))
                for side in (range(-1,-min(i,j)-1,-1),range(width,min(len(a)-i,len(b)-j))):
                    high = gain = 0
                    for k in side:
                        gain += weight(k)
                        high = max(high,gain)
                        if gain<high-15:
                            break
                    total += high
                if total>=40:
                    scores[y] = max(scores[y],total)
        out.append((sorted(scores,key=lambda y:(-scores[y],y))+[-1]*4)[:4])
    return out


@pytest.mark.parametrize("width",[5,9])
def test_rivals_match_brute_force_with_ties_and_repeats(width,library):
    rng = np.random.default_rng(28262)
    base = rng.integers(0,20,52,dtype=np.uint8)
    records = [base,base[5:],base[:4],np.full(60,20),np.zeros(49),base[::-1]]
    send = np.arange(len(records))
    records += [base.copy() for _ in range(3)]+[base[3:41],base[:16],base[::-1]]
    for k in range(12):
        row = base.copy()
        row[rng.integers(0,len(base),k)] = 20
        records.append(row[k:])
    records += [np.zeros(57) for _ in range(12)]
    records = [np.array(x,np.uint8) for x in records]
    db = batch(records)
    targets = np.arange(len(send),len(records))
    expected = brute(records,send,targets,width)
    for n in (1,3):
        runner = model.Rank(db,n,library)
        assert runner(send,targets,width).tolist()==expected
        with pytest.raises(ValueError):
            runner(send[::-1],targets,width)
        with pytest.raises(ValueError):
            runner(send,np.r_[targets,len(records)],width)
