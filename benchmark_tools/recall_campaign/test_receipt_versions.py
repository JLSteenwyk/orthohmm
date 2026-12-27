import pytest

from common import HERE,digest
from gap_replay import products
from nested_receipts import children,parent
from receipt_bindings import resolve
from source_receipts import associations,invocation


def test_top_level_association_does_not_confuse_driver_with_import():
    h = "a"*64
    known = {h:[dict(file="helper.py",revision="v1")]}
    outcome = associations({"code":h},"trial.py",known,{})
    assert outcome["classification"]=="no matching driver digest" and not outcome["sha256"]
    outcome = associations({"code":h},"helper.py",known,{})
    assert outcome["classification"]=="exact" and outcome["sha256"]==h
    outcome = associations({"code":h},"trial.py",{},{h:("app.py","v1")})
    assert outcome["application_matches"]=="app.py" and not outcome["unmatched_primary"]
    assert invocation(f'Command being timed: "python -u {HERE}/analysis.py data"')=="analysis.py"
    assert invocation('Command being timed: "python foo.py"') is None


def test_nested_only_accepts_verified_json(tmp_path):
    f = tmp_path/"inputs.json"
    f.write_text('{"sub":{"code":"'+"a"*64+'"}}')
    d = {"files":{f.name:digest(f)}}
    assert ("inputs.json.sub.code","a"*64) in set(children(tmp_path,d))
    f.write_text("{}")
    with pytest.raises(ValueError,match="Changed child"):
        list(children(tmp_path,d))
    assert parent("R100bp1-ob",{"R100","R100b"})=="R100b"


def test_bindings_have_distinct_strength(tmp_path):
    (tmp_path/"pilot.json").write_text('{"script":"abc"}')
    value = resolve(tmp_path,dict(id="R100"),"r1",{}, {})
    assert value[:2]==("same_folder_only","abc")
    (tmp_path/"guard.json").write_text('{"receipt":"other","job":"1"}')
    with pytest.raises(ValueError,match="Mismatched"):
        resolve(tmp_path,dict(id="R033",job="1"),"r1",{}, {})


def test_replay_checks_all_except_cost(tmp_path):
    def product(folder,n,seconds):
        folder.mkdir(exist_ok=True)
        f = folder/"scores.tsv"
        f.write_text(f"tp\twall_s\n{n}\t{seconds}\n")
        return dict(files={f.name:digest(f)})
    a,b = tmp_path/"a",tmp_path/"b"
    old = product(a,10,1)
    new = product(b,10,2)
    assert list(products(a,old,b,new,"R022"))[0][:3]==("scores.tsv",1,1)
    with pytest.raises(ValueError,match="Scores changed"):
        list(products(a,old,b,product(b,11,2),"R022"))
