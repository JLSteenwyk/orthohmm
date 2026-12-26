"""The bounded-memory midpoint must be bit-identical to DendroPy."""
from random import Random

import pytest

from orthohmm.phylogeny import _unique_midpoint_edge, root_gene_tree_midpoint


dendropy = pytest.importorskip("dendropy")


def unrooted(text):
    return dendropy.Tree.get(data=text, schema="newick", rooting="force-unrooted")


def newick(tree):
    return tree.as_string(schema="newick", suppress_rooting=False)


@pytest.mark.parametrize("text", [
    "((a:0,b:2):1,c:4,d:5);",
    "((a:1,b:3)91:4,(c:1,d:6)73:2);",
    "(a:1,b:2,c:3,d:1,e:0);",
    "((a:4,b:1):0.5,c:3,d:0.05);",
    "((a:1,b:2):3,(c:3,d:7):5,e:0.2);",
])
def test_unique_midpoint_avoids_distance_matrix(text, monkeypatch):
    expected = unrooted(text)
    expected.reroot_at_midpoint(update_bipartitions=False)

    def unexpected(*args, **kwargs):
        pytest.fail("unique diameter should not need a distance matrix")

    monkeypatch.setattr(dendropy.Tree, "reroot_at_midpoint", unexpected)
    observed = unrooted(text)
    assert root_gene_tree_midpoint(observed) is observed
    assert newick(observed) == newick(expected)


@pytest.mark.parametrize("text", [
    "(a:3,b:3,c:1);",  # exact node midpoint
    "(a:1,b:1,c:2);",  # tied left branches
    "(a:5,(b:1,c:1):1,d:0);",  # tie within the right subtree
    "((a:1,b:1):1,c:8,d:0);",  # tie within the left subtree
    "(a:1,b:2,c:1e20);",  # two distinct lengths round to a tie
    "(a:0,b:0,c:0);",
    "(a:1,b:2,c);",
    "(a:1,b:2,c:-1);",
])
def test_ambiguous_midpoint_defers_without_mutating(text, monkeypatch):
    tree = unrooted(text)
    original = newick(tree)
    calls = []
    monkeypatch.setattr(tree, "reroot_at_midpoint", lambda **kw: calls.append(kw))
    root_gene_tree_midpoint(tree)
    assert calls == [{"update_bipartitions": False}]
    tree.is_rooted = False
    assert newick(tree) == original


def test_random_binary_and_multifurcating_midpoints():
    rng = Random(362411)
    for n in range(3, 45):
        nodes = [f"x{i}:{rng.random()}" for i in range(n)]
        while len(nodes) > 4:
            rng.shuffle(nodes)
            count = rng.randint(2, 4)
            nodes[:count] = [f"({','.join(nodes[:count])}):{rng.random()}"]
        text = f"({','.join(nodes)});"
        actual, expected = unrooted(text), unrooted(text)
        assert _unique_midpoint_edge(actual) is not None
        expected.reroot_at_midpoint(update_bipartitions=False)
        root_gene_tree_midpoint(actual)
        assert newick(actual) == newick(expected)
