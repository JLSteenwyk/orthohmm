import gzip
from hashlib import sha256

import pytest

import input_current as current


def test_compressed_identity_separate_from_sequence_file(tmp_path):
    notes = tmp_path/"notes"
    notes.write_text("UniProt Release 2000_01\n")
    raw = b">mock OX=8355 test\n"
    file = tmp_path/"payload.gz"
    file.write_bytes(gzip.compress(raw))
    observed = current.check(notes, notes, file, {"sha256":"other"}, {"sha256":sha256(raw).hexdigest()})
    assert not observed["same_archive"] and observed["same_fasta"] and observed["proteins"]==1
    modified = tmp_path/"later"
    modified.write_text("UniProt Release 2000_02\n")
    with pytest.raises(ValueError, match="Changing"):
        current.check(notes, modified, file, {}, {})


def test_do_not_conflate_the_two_xenopus_inputs(tmp_path):
    notes = tmp_path/"notes"
    notes.write_text("UniProt Release 2000_01\n")
    file = tmp_path/"payload.gz"
    file.write_bytes(gzip.compress(b">mock OX=8364 test\n"))
    with pytest.raises(ValueError, match="taxon"):
        current.check(notes, notes, file, {}, {})
