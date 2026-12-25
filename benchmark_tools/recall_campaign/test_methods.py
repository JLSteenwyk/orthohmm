import itertools
from pathlib import Path
import subprocess

import numpy as np
import pytest

from rank_probe import en, rank_candidates, take
from rescue_search import bind, select
from core_repair import Rule, islands, prepare
from check_rescue import unique_order, find
from tree_experiment import isolated


def test_priority_c_matches_exhaustive_with_ties_repeats_and_unknown(tmp_path):
    lib = tmp_path / "priority.so"
    subprocess.run(["gcc", "-O3", "-std=c11", "-shared", "-fPIC", "-fopenmp", "-Wall", "-Wextra",
        "-Werror", str(Path(__file__).with_name("rescue_rank.c")), "-o", str(lib), "-lm"], check=True)
    fn = bind(lib)
    rng = np.random.default_rng(4729)
    data = [rng.integers(0, 4, size=i, dtype=np.uint8) for i in range(3, 160, 3)]
    data.extend([data[28],data[28], np.full(111, 24, np.uint8), np.zeros(30, np.uint8)])
    q = take(data + data)
    db = take(data)
    idx = en.prepare_kmer_index(db, k=4, use_reduced_alphabet=False)
    pairs = np.array(list(itertools.product(range(len(q.ids)), range(len(db.ids)))), np.int32)
    ranks, features = rank_candidates(q.flat_sequences, q.offsets, q.lengths, db.lengths,
        idx.kmer_offsets, idx.kmer_entries, idx.kmer_freqs, idx.freq_threshold, pairs)
    valid = features[:, 0] >= 4
    expected = np.full((len(q.ids), 4, 4), -1, np.int32)
    assert valid.sum() > 10
    for i in range(len(q.ids)):
        take_i = np.flatnonzero(valid & (pairs[:, 0] == i))
        top = take_i[ranks[take_i,-1].argsort()][:4]
        expected[i,:len(top),0] = pairs[top,1]
        expected[i,:len(top),1:] = features[top]
    for threads in (1,2):
        assert np.array_equal(select(fn, q, db, idx, 4, threads), expected)
    with pytest.raises(RuntimeError):
        select(fn, q, db, idx, 17, 1)


def test_island_uses_global_competitors_even_if_not_free():
    sp = np.array([0,1,1,2,3],np.int32)
    pre = np.array([0,0,1,1,1])
    after = np.array([0,1,2,2,2])
    q, t = np.array([0,1,0,0,1]), np.array([1,0,2,3,3])
    rule = Rule("safe", gap=.05, copy=0.)
    for competitor, expected in [(10., []),(9.9, []),(8., [(0,1)])]:
        s = np.array([10.,10.,competitor,1.,1.])
        for z in (slice(None),slice(None,None,-1)):
            x,y,f = prepare(pre,after,sp,q[z],t[z],s[z])
            assert islands(sp,pre,after,x,y,f,rule) == expected
            if expected:
                assert f[0,3] == 1


def test_island_denies_alternative_copy_or_unsupported_chain():
    base = np.arange(4)
    sp = np.array([0,1,2,0])
    x, y = np.array([0,1,2]),np.array([1,2,3])
    data = np.array([[5,1,0,1,0,5],[4,1,0,1,0,4],[3,1,0,1,0,3]],float)
    def result(**kwargs):
        return islands(sp,base*0,base,x,y,data,Rule("test",**kwargs))
    assert result() == [(0,1,2)]
    assert result(density=1.) == [(0,1),(2,3)]
    data[0,2] = -1
    assert result(copy=0.) == [(1,2,3)]
    assert result(witnesses=2) == []


def test_record_filter_and_empty_cases():
    a = np.arange(5)
    assert isolated(a,a,a,5)==[]
    assert isolated(a*0,a,a,4)==[]
    assert isolated(a*0,a,a*0,5)==[]
    assert isolated(a*0,np.array([1,1,2,3,4]),a,5) == [[2,3,4]]


def test_exact_directed_intersection():
    a = np.array([2,10,1,4])
    keys,order=unique_order(a)
    same,idx=find(keys,order,np.array([5,3,2,10,11]))
    assert list(a[idx])==[2,10] and same.sum()==2
    with pytest.raises(ValueError):
        unique_order(np.array([3,8,6,3]))
