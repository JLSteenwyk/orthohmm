import pytest
from burst_calls import paired


def test_no_replacing_history_or_repeating_sequence():
    t = dict(families={"0":["a","b"]},ortholog_pairs=[["a","b"]],species=["x","y"],
             extant_genes=2,species_tree="same",chronology="shared",
             prepared_inputs=[dict(path="p",sha256="1")])
    u = dict(t,prepared_inputs=[dict(path="p",sha256="2")])
    paired(t,u)
    for v in (t,dict(u,ortholog_pairs=[]),dict(u,species_tree="changed")):
        with pytest.raises(ValueError):
            paired(t,v)
