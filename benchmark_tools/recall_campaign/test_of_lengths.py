import pytest

import of_lengths as a


def test_clades_not_byte_order(tmp_path):
    t = tmp_path/"tree"
    t.write_text("(a:1,(b:2,(c:3,d:4):5):6);")
    expected = a.edges(t)
    t.write_text("(((d:4,c:3):5,b:2):6,a:1);")
    assert a.edges(t)==expected
    t.write_text("(a:1,(b:2,(c:3,d:4):5.005):6);")
    assert set(a.edges(t))==set(expected) and a.edges(t)!=expected
    t.write_text("(a:1,(b:2,(c:3,d:4)):6);")
    with pytest.raises(ValueError):
        a.edges(t)


def test_alignment_order_and_residues(tmp_path):
    f = tmp_path/"OG1.fa"
    f.write_text(">a\nAB-\n>b\nA-B\n")
    base = a.families(tmp_path,True)
    f.write_text(">b\nA-\nB\n>a\nAB-\n")
    assert a.families(tmp_path,True)==base
    f.write_text(">a\nA-B\n>b\nA-B\n")
    change = a.compare(base,a.families(tmp_path,True))
    assert change["unequal"]==1 and not change["unequal_ungapped"]
    f.write_text(">a\nA-C\n>b\nA-B\n")
    assert a.compare(base,a.families(tmp_path,True))["unequal_ungapped"]==1
    f.write_text(">a\nA\n>a\nB\n")
    with pytest.raises(ValueError):
        a.fasta(f,False)


def test_reordered_columns(tmp_path):
    p = tmp_path/"a.fa"
    p.write_text("".join(f">{k}\nABC\n" for k in range(4)))
    data, counts = a.sites(p)
    p.write_text("".join(f">{k}\nBCA\n" for k in reversed(range(4))))
    other, reordered = a.sites(p)
    assert data!=other and reordered==counts
    p.write_text(p.read_text().replace("BCA","B-A",1))
    _, altered = a.sites(p)
    assert sum((counts-altered).values())==sum((altered-counts).values())==1
    p.write_text(">1\nAB\n>2\nB\n")
    with pytest.raises(ValueError):
        a.sites(p)
