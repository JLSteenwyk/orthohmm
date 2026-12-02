from hashlib import sha256

import pytest

from benchmark_tools.hieranoid_benchmark_outputs import convert, group_rows
from benchmark_tools.stage_hieranoid_benchmark import stage


def test_stage_and_restore_ids(tmp_path):
    inputs, work = tmp_path / "source", tmp_path / "work"
    inputs.mkdir()
    work.mkdir()
    files = {"species.A.fa": b">A.1 comment\nACDX\nEF\n",
             "species_B.fasta": b">B.2\nGHKI\n"}
    for name, data in files.items():
        (inputs / name).write_bytes(data)
    hashes = tmp_path / "inputs.sha256"
    hashes.write_text("".join(f"{sha256(data).hexdigest()}  {name}\n"
                              for name, data in files.items()))
    guide = tmp_path / "source.nwk"
    guide.write_text("(species.A:0.2,species_B:0.4)0.95;\n")

    stage(inputs, hashes, guide, work)
    assert (work / "input/species.A.fa").read_bytes() == b">H000000001\nACDX\nEF\n"
    assert (work / "input/species_B.fa").read_bytes() == b">H000000002\nGHKI\n"

    root = work / "native/mkad/nodes/Root"
    root.mkdir(parents=True)
    (root / "Root.expandedGroups.txt").write_text("Root1:H000000001,H000000002\n")
    convert(work)
    assert (work / "orthogroups.txt").read_text() == "Root1: A.1 B.2\n"


@pytest.mark.parametrize("row", ["Root1:H1,H1", "Root1:H1,H2", "Root1:H1,H3"])
def test_reject_bad_node_members(tmp_path, row):
    groups = tmp_path / "groups.txt"
    groups.write_text(row + "\n")
    with pytest.raises(ValueError):
        list(group_rows(groups, {"H1": ("A", "A1"), "H2": ("B", "B1")}, {"A"}))
