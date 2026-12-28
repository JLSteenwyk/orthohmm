import pytest

from yeast_verify import mapping, parse_hits, protein, scopes, stream


def test_sequence_policy(tmp_path):
    source = tmp_path/"records.fa"
    source.write_bytes(b">x subject\nXa \nC*G\n*\n>y\nzz**\n")
    assert [(k,protein(v)) for k,v in stream(source)]==[("x",b"XAC*G"),("y",b"ZZ*")]
    for invalid in (b">\na",b"a",b">y\n",b">a\n>b\nac\n",b">x\n*"):
        source.write_bytes(invalid)
        with pytest.raises(ValueError):
            [protein(v) for _,v in stream(source)]


def test_mapping_compares_command_input(tmp_path):
    data = tmp_path/"a.fa"
    data.write_text(">one\nA*\n>two\nAc\n")
    prepared = tmp_path/"development.fasta"
    prepared.write_text(">D0G1\nA\n>D0G2\nAC\n")
    header = "screen_id\tdataset\tfile\toriginal_id\n"
    lines = header+"D0G1\tk\ta.fa\tone\nD0G2\tk\ta.fa\ttwo\n"
    keys = tmp_path/"target_ids.tsv"
    keys.write_text(lines)

    def run():
        return mapping([(0,"k",data)],[2],tmp_path,{"q":b"A","r":b"A","s":b"Ac"},["D0G2"])

    assert run()==({"k":{"q","r"}},{"k":2},{"k":1})
    for raw in (lines.replace("one","other"),lines.replace("D0G2","D0G1"),lines+lines):
        keys.write_text(raw)
        with pytest.raises(ValueError):
            run()
    keys.write_text(lines)
    prepared.write_text(">D0G1\nA\n>D0G2\nAB\n")
    with pytest.raises(ValueError):
        run()


def test_parse_screen(tmp_path):
    path = tmp_path/"hits.tsv"

    def read(values):
        path.write_text(values)
        return parse_hits(path,{"query"},["one","two"],[3,10])

    correct = "query\tD1G10\t30\t50\t50\t1e-5\t51.00\n"
    assert read(correct)==({"query":"D1G10"},{"two":1})
    for k,v in enumerate(("q","D1G11","29.9","49.9","nan","2e-5","-1")):
        parts = correct.split("\t")
        parts[k] = v
        with pytest.raises(ValueError):
            read("\t".join(parts))
    for wrong in ("a\n",correct+correct,correct.replace("D1G10","D3G1")):
        with pytest.raises(ValueError):
            read(wrong)


def test_pillar_hit_need_not_be_exact_gene():
    raw = list(scopes({"first":["a","b","d"],"next":["c"]},"abcdx",{"a"},{"x","b"},{"d","c"}))
    assert len(raw)==16
    assert sum(r["truth"] for r in raw)==3
    assert sum(r["unlabeled"] for r in raw)==1
    full, = [r for r in raw if r["unit"]=="pillar" and r["exact"] and r["corrected"] and r["historical"]]
    assert full["labeled"]==3 and full["truth"]==3
    assert sum(r["labeled"] for r in raw if r["unit"]=="gene" and r["exact"] and r["corrected"])==0
