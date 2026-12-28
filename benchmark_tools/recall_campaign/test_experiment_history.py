import pytest

from experiment_history import SNAP,files,records,registry,revisions,version


def test_campaign_listing():
    # Only run the integration assertion when the snapshot is present.
    from experiment_history import HERE,git
    if not (HERE.parents[1]/".git").exists() or git("rev-parse","--is-shallow-repository").strip()==b"true":
        pytest.skip("Need full research history")
    tree = files(SNAP)
    assert tree["EXPERIMENTS.tsv"]==git("rev-parse",SNAP+":benchmark_tools/recall_campaign/EXPERIMENTS.tsv").decode().strip()


def test_registry_without_history():
    with pytest.raises(ValueError,match="ledger missing"):
        list(registry([{}],[],[],{}))
    with pytest.raises(ValueError,match="duplicate"):
        records(b"id\ttype\nx\ty\nx\tz\n")
    with pytest.raises(ValueError,match="Ambiguous"):
        version("abcd",["abcd1","abcd2"])
    assert revisions("x",[{},{"x":"a"},{"x":"a"},{"x":"b"}])==[(1,"a"),(3,"b")]


def test_locate_delayed_script():
    base = "a"*40
    first = b"id\tapp\tresearch\tdecision\nR1\t11111111\taaaaaaaa + x.py\trunning\n"
    last = first.replace(b"running",b"verified")
    trees = [{},{"EXPERIMENTS.tsv":"early"},{"EXPERIMENTS.tsv":"late","x.py":"x1"}]
    r, = registry(trees,[base,"b"*40,"c"*40],["1"*40],{"early":first,"late":last})
    assert r["first_record"]=="b"*40 and r["entry_with_script"]=="c"*40
    assert r["introduced"]=="c"*40 and r["editions"]==2


def test_protocol_is_not_executable():
    base = "f"*40
    data = (b"id\tapp\tresearch\tdecision\n"
            b"R1\t11111111\tffffffff + NOTES.md\tlocked\n"
            b"R2\t11111111\tffffffff + y.py NOTES.md\tverified\n")
    trees = [{},{"EXPERIMENTS.tsv":"doc","NOTES.md":"n","y.py":"b"}]
    params = [trees,[base,"e"*40],["1"*40],{"doc":data}]
    with pytest.raises(ValueError,match="No script"):
        list(registry(*params))
    rows = list(registry(*params,include_protocols=True))
    assert [(r["id"],r["script"],r["source"]) for r in rows]==[
        ("R1","NOTES.md","protocol"),("R2","NOTES.md","protocol"),("R2","y.py","ledger")]
    del trees[1]["NOTES.md"]
    with pytest.raises(ValueError,match="No code"):
        list(registry(*params,include_protocols=True))
