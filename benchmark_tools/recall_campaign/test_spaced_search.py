from collections import defaultdict
import shutil
import subprocess
import numpy as np
import pytest

from spaced_search import engine, HERE, rank, reduced, search, secondary


@pytest.fixture(scope="module")
def library(tmp_path_factory):
    cc = shutil.which("gcc")
    if cc is None:
        pytest.skip("spaced nomination requires GCC")
    dest = tmp_path_factory.mktemp("spaced")/"lib.so"
    subprocess.run([cc,"-O3","-fopenmp","-fPIC","-Wall","-Wextra","-Werror","-std=c11","-shared",
                    str(HERE/"spaced.c"),"-o",str(dest)],check=True)
    return dest


def batch(records):
    lengths=np.asarray(list(map(len,records)),np.int32)
    return secondary.SpeciesSequences("test",range(len(records)),np.hstack(records).astype(np.uint8),
                         np.cumsum(lengths,dtype=np.int64)-lengths,lengths)


def windows(b):
    reduced_codes=reduced(b)
    for i,(start,n) in enumerate(zip(b.offsets,b.lengths)):
        for j in range(n-8):
            word=tuple(reduced_codes[start+j+k] for k in (0,1,3,5,7,8))
            if max(word)<9:
                yield i,j,word


def reference(q,t):
    matrix=engine.get_matrix("BLOSUM62")
    inventory=defaultdict(list)
    for i,j,w in windows(t):
        inventory[w].append((i,j))
    best=[(0,1,0)]*q.num_sequences
    for i,a,w in windows(q):
        if len(inventory[w])>32:
            continue
        for k,b in inventory[w]:
            x,y=q.lengths[i],t.lengths[k]
            if min(x,y)*2 < max(x,y):
                continue
            def score(z):
                left=q.flat_sequences[q.offsets[i]+a+z]
                right=t.flat_sequences[t.offsets[k]+b+z]
                return int(matrix[left,right]) if max(left,right)<20 else -3
            total=sum(score(s) for s in range(9))
            length=9
            for positions in (range(-1,-min(a,b)-1,-1),range(9,min(x-a,y-b))):
                value=high=width=0
                for l,z in enumerate(positions,1):
                    value+=score(z)
                    if value>high:
                        high,width=value,l
                    if value<high-15:
                        break
                total+=high
                length+=width
            if total>=40:
                best[i]=max(best[i],(total,-k,length))
    return np.array([(-k,v,w) for v,k,w in best])


def test_nominations_and_old_engine(library):
    rng=np.random.default_rng(525)
    x=rng.integers(0,20,70,dtype=np.uint8)
    t=batch([x,x,x[20:50],np.zeros(53),np.full(32,20)])
    q=batch([x,np.roll(x,5),x[:5],np.zeros(20),np.full(36,20),np.r_[x[:15],20,x[15:]]])
    ref=reference(q,t)
    assert ref[:,0].tolist()==[0,0,-1,-1,-1,0]
    for workers in (1,3):
        got=rank(q,reduced(q),t,workers,library)
        assert np.array_equal(got,ref)
    original=secondary.coherent_targets
    hits=search(q,t,got,1)
    assert hits.candidate_count==3 and secondary.coherent_targets is original
    assert np.array_equal(hits.target_indices,got[hits.query_indices,0])


def test_sparse_nomination_random_and_layout(library):
    rng=np.random.default_rng(44)
    strings=[rng.integers(0,21,int(n)) for n in rng.integers(9,110,70)]
    t=batch(strings)
    edits=[]
    for seq in strings:
        copy=seq.copy()
        copy[2::5]=rng.integers(0,20,len(copy[2::5]))
        edits.append(copy)
    q=batch(edits)
    assert np.array_equal(rank(q,reduced(q),t,2,library),reference(q,t))
    with pytest.raises(ValueError):
        rank(q,reduced(q)[1:],t,1,library)
