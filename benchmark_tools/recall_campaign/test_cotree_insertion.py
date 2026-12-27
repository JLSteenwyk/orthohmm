"""Brute-force characterization without relying on the decomposition theorem."""
from itertools import combinations

import pytest

from cotree_insertion import bits,decompose


def graph(n, code):
    adj = [0]*n
    for k,(a,b) in enumerate(combinations(range(n),2)):
        if code>>k & 1:
            adj[a] |= 1<<b
            adj[b] |= 1<<a
    return adj


def p4_free(adj):
    for q in combinations(range(len(adj)),4):
        mask = sum(1<<k for k in q)
        if sorted((mask & adj[i]).bit_count() for i in q)==[1,1,2,2]:
            return False
    return True


def attach(host,guest,edges):
    size = len(host)
    return [row|(((1<<len(guest))-1)<<size if edges>>i&1 else 0)
            for i,row in enumerate(host)] + [(z<<size)|edges for z in guest]


@pytest.mark.parametrize("n",[1,2,3,4,5])
def test_exhaustive(n):
    for code in range(1<<(n*(n-1)//2)):
        adj = graph(n,code)
        if not p4_free(adj):
            with pytest.raises(ValueError):
                decompose(adj)
            continue
        tree = decompose(adj)
        legal = {v for v in range(1<<n) if p4_free(attach(adj,[0],v))}
        for mask in range(1<<n):
            result = tree.select(mask)
            assert result in legal and not result & ~mask
            assert result.bit_count()==max(k.bit_count() for k in legal if not k & ~mask)
            assert tree.select(result)==result


def test_multivertex_substitution():
    guest = [2,5,2]
    for code in range(64):
        host = graph(4,code)
        if not p4_free(host):
            continue
        tree = decompose(host)
        for mask in range(16):
            assert p4_free(attach(host,guest,tree.select(mask)))


def test_multiword_and_invalid_hosts():
    n = 230
    full = (1<<n)-1
    clique = [full^(1<<v) for v in range(n)]
    chosen = decompose(clique).select(1 | (1<<129) | (1<<229))
    assert list(bits(chosen))==[0,129,229]
    for adj in ([],[-1],[2],[1],[2,0]):
        with pytest.raises(ValueError):
            decompose(adj)
    for value in (-1,4):
        with pytest.raises(ValueError):
            decompose([2,1]).select(value)
    with pytest.raises(ValueError):
        list(bits(-1))
