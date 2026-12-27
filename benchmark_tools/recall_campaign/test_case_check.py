import pytest

import case_check


def test_membership_not_pair_confidence():
    genes = set("abcde")
    assert case_check.original_counts(genes,[set("abc"),set("de")])==(4,0,6)
    assert case_check.original_counts(genes,[set("abcdefg")])==(10,10,0)


def test_confidence_coverage_and_foreign_example_pair(tmp_path):
    path = tmp_path/"orthohmm_pairwise_orthologs_confidence.tsv"
    header = "gene_a\tgene_b\tconfidence\n"
    row = "b\ta\tmedium\n"
    target = {("a","b"):"medium"}
    path.write_text(header+row)
    case_check.check_calls(tmp_path,target,{"a"})
    for data in ("",row+row,row+"a\tc\tmedium\n",row.replace("medium","high")):
        path.write_text(header+data)
        with pytest.raises(ValueError):
            case_check.check_calls(tmp_path,target,{"a"})
