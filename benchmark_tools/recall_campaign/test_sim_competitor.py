from pathlib import Path
from collections import Counter
import pytest
import sim_competitor as s


def test_panel_and_no_seed_reuse():
    records = list(s.rows(s.HERE/"confirmation_design.tsv"))
    plan = list(s.plan_by_mode(records))
    assert len(plan)==160 and set(Counter(v["batch"] for v in plan).values())=={10}
    assert len({(r["seed"],r["condition"],r["mode"]) for r in plan})==160
    assert {v["index"] for v in plan if v["mode"]=="phy"}==set(range(80))
    with pytest.raises(ValueError):
        list(s.plan_by_mode(records[:-1]+records[:1]))


def test_distinct_orthofinder_commands():
    args = s.command(Path("case"),"phy","of")
    assert args==["of","-f","case/input","-t","4","-a","4","-S","diamond","-o","case/out"]
    assert s.command(Path("case"),"seq","of")==args+["-og","--no-fix-files"]
    with pytest.raises(ValueError):
        s.command(Path("case"),"test","of")


def test_digest_sequence_and_mapping_semantics():
    assert s.compact_hash({"a":2,"b":3})==s.compact_hash({"b":3,"a":2})
    assert s.compact_hash([1,2])!=s.compact_hash([2,1])
