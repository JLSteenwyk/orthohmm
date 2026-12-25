"""Checks for the R019-R026 screening code."""
from pathlib import Path
import subprocess

import numpy as np
import pytest

from balanced import Policy, duplication
from inparalogs import variants
from parallel_copies import anchor_map, peel
from profile_joins import project, medians
from rank_probe import take, en
from screen_support import coalesce, Support
from sparse_search import representatives, bind, rank
from scope import composition


def test_duplicated_subtrees_need_disjoint_evidence():
    # Two (a,b) copies plus an (a,c) bridge at the root.
    left = np.array([0, 2, 4])
    right = np.array([1, 3, 5])
    keys = np.array([1, 1, 9 + 1, 18 + 2])
    shared, cross, possible = anchor_map(4, left, right, keys, 3)
    assert shared.tolist() == [0, 0, 1]
    assert cross.tolist() == [1, 1, 1]
    assert possible.tolist() == [0, 0, 1]
    labels = peel(4, left, right, shared > 0)
    assert labels[0] == labels[1] != labels[2] == labels[3]
    tree = dict(shared=shared, minor=shared, total=np.ones(3), union=np.ones(3)*2,
                score=np.array([2, 1, .5]), ratio=np.ones(3), count=np.array([2, 2, 4]),
                left=left, right=right, active=np.arange(4))
    assert not duplication(tree, Policy("test")).any()
    assert duplication(tree, Policy("test", share=1, child=1.)).tolist() == [False, False, True]
    assert not duplication(tree, Policy("test", share=1, child=1.5)).any()


def test_tied_profile_cannot_vote():
    seed = np.array([0, 0, 1, 1, 1, 3])
    final = np.array([1, 2, 0, 1, 1, 3])
    mapping, purity = project(seed, final)
    assert mapping.tolist() == [-1, 1, -1, 3]
    assert purity.tolist() == [0., 2/3, 0., 1.]
    assert medians(seed, np.array([2, 3, 4, 1, 6, 2])).tolist() == [2.5, 4., 0., 2.]


def test_inparalog_veto_and_support():
    data = dict(common=np.array([[1, 0]], bool), same=np.array([[5., 0.]]),
                relative=np.array([[4., 0.]]), strong=np.zeros((1, 2), bool),
                direct=np.array([[2., 1.]]), best=np.array([[3., 2.]]),
                level=np.array([[4., 1.]]), reciprocal=np.ones(1,bool), margin=np.array([.2]))
    tested = dict(variants(data, np.ones(1, bool)))
    assert tested["weak_copy_1.0"].all()
    assert not tested["weak_copy_1.0_close"].any()
    assert not tested["weak_copy_1.0_symmetric"].any()
    assert not tested["weak_reciprocal_0.15_nocopy"].any()


def test_join_support_does_not_add_transitive_duplicates():
    groups = np.array([0, 1, 2])
    species = np.array([0, 1, 0])
    size, taxa, _, masks = composition(groups, species)
    evidence = dict(x=np.array([0, 1]), y=np.array([1, 2]), score=np.array([4., 3.]),
                    split=np.zeros(2, bool), gap=np.array([.9, .7]), copy=np.zeros(2),
                    reciprocal=np.ones(2, bool), pair=np.array([1, 5]))
    def merged(**options):
        return coalesce(groups,masks,size,taxa,evidence,np.ones(3),Support("test", **options))[0]
    result = merged()
    assert result[0] == result[1] != result[2]
    assert np.array_equal(merged(gap=.95), groups)
    assert np.array_equal(merged(density=2.), groups)


def test_representative_filter_skips_complete_and_singleton():
    groups = np.array([0, 0, 1, 1, 1, 1, 2, 3, 3, 3])
    sp = np.array([0, 1, 0, 0, 0, 1, 2, 0, 1, 2])
    lengths = np.array([8, 9, 4, 5, 5, 3, 1, 2, 3, 4])
    genes, priority, masks = representatives(groups, sp, lengths, 2)
    assert genes.tolist() == [1, 0, 3, 4]
    assert priority.tolist() == [0, 1, 0, 1]
    assert np.all(masks == 3)


def test_sparse_seed_cpu_stability_and_guards(tmp_path):
    lib = tmp_path / "probe.so"
    subprocess.run(["gcc", "-O3", "-std=c11", "-shared", "-fPIC", "-fopenmp",
                    "-Wall", "-Wextra", "-Werror", str(Path(__file__).with_name("sparse_seed.c")),
                    "-o", str(lib), "-lm"], check=True)
    fn = bind(lib)
    a = np.arange(12, dtype=np.uint8)
    q = take([a, a[:5], np.full(12, 23, np.uint8)] * 100)
    db = take([a, a, a[:-1]])
    idx = en.prepare_kmer_index(db, k=5, use_reduced_alphabet=False)
    for threads in (1, 2):
        result = rank(fn, q, db, idx, 64, threads)
        assert np.all(result[::3, 0] == [0, 8, 7, 3])
        assert np.all(result[1::3] == -1) and np.all(result[2::3] == -1)
        assert np.all(rank(fn, q, db, idx, 1, threads) == -1)
    with pytest.raises(RuntimeError):
        rank(fn, q, db, idx, 0, 1)
