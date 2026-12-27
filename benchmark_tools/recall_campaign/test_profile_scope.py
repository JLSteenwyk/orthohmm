import pytest
import profile_scope as s


def test_matrix_series():
    def tab(records, n=5):
        return list(s.totals("ob", records, [dict(filename="a",sha256="a"*64)], n, ("A","B")))
    data = [dict(study="ob", file="a", matrix=m, genes=5, residues=9, unknown=1, blocks=3,
                 source="a"*64, profiles="c"*64, encoded="b"*64, stock_first=2-i,
                 stock_cpu=2, stock_wall=3, sentinel_cpu=1, sentinel_wall=2)
            for i,m in enumerate(("A","B"))]
    a,b,c = tab(data)
    assert c["tested_blocks"] == 6 and c["stock_first"] == 3 and c["genes"] == 5
    assert c["cpu_ratio"] == .5 and a["wall_ratio"] == b["wall_ratio"] == 2/3
    for x in [data[:-1], data*2, *([data[0],dict(data[1],**diff)] for diff in (
            dict(profiles=""), dict(stock_first=2), dict(stock_wall="nan"),
            dict(sentinel_cpu="inf"), dict(encoded="c"*64), dict(unknown=2)))]:
        with pytest.raises(ValueError):
            tab(x)
    with pytest.raises(ValueError):
        tab(data,10)


def test_same_job_only():
    p = [dict(study=d, mode=m, job_number=str(i), source="e5c44d89", cpus="32",
              arm="control", profiled="True", calls=2, process_cpu_s="1", cpu_s="200")
         for i,(d,m) in enumerate(s.product(s.STUDIES[1:], s.MODES))]
    assert [r["share"] for r in s.fractions(p,p)] == [.005]*6
    for wrong in [p[1:], [dict(p[0], job_number="9"), *p[1:]]]:
        with pytest.raises(ValueError):
            list(s.fractions(wrong,p))
