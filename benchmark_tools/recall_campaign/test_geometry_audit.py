import pytest
import numpy as np
from geometry_audit import summaries


def test_no_recovered_call_without_original_candidacy():
    groups=[("ep","scope",np.arange(2))]
    reachable=np.array([True,True,True,False])
    old=np.array([True,False,False,False])
    bad=np.ones(4,bool)
    with pytest.raises(ValueError,match="Impossible"):
        list(summaries(groups,"trial",False,old,reachable,bad))
    row,=summaries(groups,"trial",False,old,reachable,reachable)
    assert row["gained"]==1 and row["directions"]==2 and row["new_mutual"]==1
