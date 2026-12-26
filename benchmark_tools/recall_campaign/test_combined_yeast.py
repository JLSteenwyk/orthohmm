import pytest
from combined_yeast import groups


def test_preserve_genes_and_singletons():
    assert groups(["c","d","b"],[2,0,2])=={"2":["c","b"],"0":["d"]}
    with pytest.raises(ValueError):
        groups(["c","d"],[0])
    with pytest.raises(ValueError,match="unique"):
        groups(["a","a"],[0,1])
