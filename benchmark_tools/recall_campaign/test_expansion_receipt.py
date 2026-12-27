import hashlib

import numpy as np
import pytest

from expansion_mapping import convert
from expansion_receipt import ENDPOINTS,audit


def test_original_guide_score_receipt():
    stage = dict(freeze="tag",total=12,pair_sha="keys",retained=12,source="panel")
    scores = {e+" F":dict(precision=.8,recall=.9,f1=.847) for e in ENDPOINTS}
    cells = [dict(endpoint=e,cell="original_phy",source_sha="tag",unit="native",
                  predicted_cross_species_pairs=12,pairs_outside_final_groups=0,
                  **scores[e+" F"]) for e in ENDPOINTS]
    check = lambda v: list(audit(v,stage,scores,dict(job="1",sha256="pin")))
    assert len(check(cells))==3
    crossing = [dict(x,pairs_outside_final_groups=4) for x in cells]
    assert [r["outside_roots"] for r in check(crossing)]==[4]*3
    with pytest.raises(ValueError):
        check([dict(x,pairs_outside_final_groups=13) for x in cells])
    for change in (dict(precision=.79),dict(f1="nan"),dict(unit="membership"),
                   dict(cell="expanded_phy"),dict(predicted_cross_species_pairs=13),
                   dict(source_sha="earlier"),dict(pairs_outside_final_groups=1)):
        with pytest.raises(ValueError):
            check([dict(cells[0],**change),*cells[1:]])


def test_independent_pair_reader(tmp_path):
    genes = [b"sp|X0|z", b"sp|X1|b", b"sp|A2|n", b"sp|X4|a"]
    species = [1,2,1,3]
    src = tmp_path/"native"
    src.write_bytes(b"gene_a\tspecies_a\tgene_b\tspecies_b\nsp|A2|n\ta\tsp|X1|b\tb\nsp|X1|b\tb\tsp|X0|z\ta\n")
    form = tmp_path/"submitted"
    def read(second):
        form.write_bytes(b"X0\tX1\n"+second)
        return convert(genes,species,src,form,2)
    assert read(b"A2\tX1\n")==hashlib.sha256(np.array([1,6],np.int64)).hexdigest()
    for other in (b"A2\tX0\n",b"X1\tA2\n",b"",b"X0\tX1\n",b"X1\tX4\n"):
        with pytest.raises(ValueError):
            read(other)
    genes[3]=b"tr|X1|q"
    with pytest.raises(ValueError):
        read(b"A2\tX1\n")
