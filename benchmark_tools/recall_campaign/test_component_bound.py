from fractions import Fraction as F
import itertools
import random

import pytest
import component_bound as cb


@pytest.mark.parametrize("seed",range(5))
def test_bound_every_integer_policy(seed):
    rng = random.Random(seed)
    initial = F(9),F(3),F(56)
    for _ in range(10):
        offers = [(F(rng.randrange(6),2),F(rng.randrange(12),3)) for _ in range(6)]
        for threshold in (F(0),F(1,2),F(3,4)):
            upper = cb.fractional(initial,offers,2,threshold)
            for selected in itertools.product((0,1),repeat=len(offers)):
                t = sum(x for bit,(x,y) in zip(selected,offers) if bit)
                f = sum(y for bit,(x,y) in zip(selected,offers) if bit)
                if 9+t>=threshold*(12+t+f):
                    assert (F(18)+2*t)/(56+t+f)<=upper


def test_partial_boundary_and_negative_price():
    start = F(8),F(2),F(110)
    adds = [(F(8),F(0)),(F(2),F(3))]
    # The first component frees two false calls at 80% precision.
    assert cb.fractional(start,adds,2,F(4,5))==F(176,610)
    with pytest.raises(ValueError):
        cb.check(start,adds,2,F(4,5),F(1),F(-1))
    with pytest.raises(ValueError):
        cb.fractional(start,adds,2,F(9,10))
