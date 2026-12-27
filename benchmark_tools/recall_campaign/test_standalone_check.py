from pathlib import Path

import pytest
import standalone_check as check
from specimen_export import validate_command
from specimen_links import expect


def put(folder, file, data="x"):
    path = folder/file
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data)
    return path


def test_input_inventory(tmp_path):
    f = put(tmp_path,"in.fa",">u\nAAAA\n")
    expected = {f.name:check.digest(f)}
    assert check.inputs(tmp_path,expected)==check.stamp(expected)
    f.write_text(">u\nAA\n")
    with pytest.raises(ValueError,match="content"):
        check.inputs(tmp_path,expected)
    put(tmp_path,"second.fa")
    with pytest.raises(ValueError,match="inventory"):
        check.inputs(tmp_path,expected)
    with pytest.raises(ValueError,match="inventory"):
        check.inputs(tmp_path,{"other":""})


def test_raw_search_and_block_files(tmp_path):
    for key in check.SEARCH:
        put(tmp_path,check.CHECKPOINT/(key+".npy"))
    for f in (check.EDGES,check.WORK/"orthohmm_edges_clustered.txt",check.GROUPS,
              check.CHECKPOINT/"gene_names.txt"):
        put(tmp_path,f)
    record = dict(mode="seq",arm="control",**check.products(tmp_path,"seq","control"))
    assert check.validate(tmp_path,record)["file_count"] == 8
    put(tmp_path,check.CHECKPOINT/"hit_scores.npy","changed")
    with pytest.raises(ValueError,match="search"):
        check.validate(tmp_path,record)
    with pytest.raises(ValueError,match="Phylogenetic"):
        check.products(tmp_path,"phy","recovery")
    put(tmp_path,check.EVIDENCE)
    with pytest.raises(ValueError,match="Phylogenetic"):
        check.products(tmp_path,"phy","control")


def test_families_and_native_products(tmp_path):
    for group in ["candidate_fastas","alignments"]:
        put(tmp_path,check.PHY/group/"k.faa")
    for stage in ("raw","rooted","reconciled"):
        put(tmp_path,check.PHY/"gene_trees"/f"k.{stage}.nwk")
    def products():
        return list(check.families(tmp_path, check.PHY, trees=True))
    assert len(products())==5
    put(tmp_path,check.PHY/"gene_trees"/"extra.nwk")
    with pytest.raises(ValueError,match="tree"):
        products()
    put(tmp_path,check.PHY/"candidate_fastas"/"another.faa")
    with pytest.raises(ValueError,match="alignment"):
        products()


@pytest.mark.parametrize("mode",check.MODES)
@pytest.mark.parametrize("arm",check.ARMS)
def test_command_check(mode,arm):
    base = Path("sample with spaces")
    cmd = check.command(base/"input",base,8,mode,arm)
    assert ("--family_recovery" in cmd)==(arm=="recovery")
    assert ("--phylogeny" in cmd)==(mode=="phy")
    args=dict(command=cmd,cpus=list(range(8)))
    validate_command(base,args,mode,arm)
    cmd.extend(["--threads_per_worker","4"])
    with pytest.raises(ValueError,match="Repeated"):
        validate_command(base,args,mode,arm)


def test_aliased_fields_compare_exactly():
    row = dict(membership="a",genes="8",source="first")
    expect(row,dict(groups="a",genes="8"),"genes",membership="groups")
    with pytest.raises(ValueError,match="Mismatch"):
        expect(row,dict(groups="b",genes="8"),"genes",membership="groups")
