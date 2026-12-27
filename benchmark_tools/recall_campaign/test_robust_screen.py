from itertools import product

import numpy as np
import pytest
import robust_screen as s


def test_coverage_and_resource_limit():
    table = [dict(source=k,level=l,scope=d,endpoint=ep,max_gain=".002",available=1,calls=2)
             for k,l,d,ep in product(s.c.NAMES[1:],s.r.b.LEVELS,("all","limited"),s.ENDPOINTS)]
    assert len(s.opportunities(table))==36
    table[0]["calls"] = s.p.LIMIT+1
    table[-1]["max_gain"] = 0
    assert len(s.opportunities(table))==34
    for incomplete in (table[:-1],table+table[:1]):
        with pytest.raises(ValueError):
            s.opportunities(incomplete)


def test_nesting_is_pairwise_not_only_count():
    a = np.array([True,False])
    assert s.r.permissions(a,a)==1
    assert s.r.permissions(a,a&~a)==0
    with pytest.raises(ValueError):
        s.r.permissions(a,~a)
