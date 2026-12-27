import pytest
import publication_receipts as p


def test_no_false_positives_from_existing_failed_artifacts(tmp_path):
    with pytest.raises(ValueError,match="Ineligible"):
        p.allocation({"1":{"state":"FAILED"}},"1")
    artifact = tmp_path/"source"
    artifact.write_text("different")
    rec = dict(files={"source":p.digest(artifact)})
    assert list(p.eligible_files(tmp_path/"receipt.json",rec,None))==[artifact]
    artifact.write_text("updated")
    with pytest.raises(ValueError,match="Changed"):
        list(p.eligible_files(tmp_path/"receipt.json",rec,None))


def test_official_scores_and_mapping_required():
    source = dict(pair_sha="abc",total=4,retained=4)
    result = dict(sha256="record",precision=.75,recall=.75,f1=.75)
    actual = dict(result,pair_sha="abc",submitted="4")
    p.check_qfo(source,actual,result)
    with pytest.raises(ValueError):
        p.check_qfo(dict(source,retained=3),actual,result)
    with pytest.raises(ValueError):
        p.check_qfo(source,actual,dict(result,precision=.7499999))
