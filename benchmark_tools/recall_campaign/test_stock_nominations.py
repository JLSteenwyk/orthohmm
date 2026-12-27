import numpy as np

from stock_nominations import reduced,support,winner


def test_adjacent_words_and_tie():
    s = bytes(range(8))
    x = support(s,[s,s])
    assert x=={0:(2,3,121/48),1:(2,3,121/48)}
    assert winner(x)==0
    assert winner(support(s,[s[:6],s[2:]]))==-1
    assert winner(support(s,[s+bytes([9]),s]))==1
    # A repeated word at two target positions casts only one vote per query position.
    assert support(bytes(7),[bytes(10)])[0][:2]==(0,2)


def test_frequency_cap_and_invalid_letters():
    s = bytes(range(8))
    assert winner(support(s,[s]*32))==0
    assert winner(support(s,[s]*33))==-1
    assert reduced(np.array([0,5,19,20,255],np.uint8))==bytes([0,0,3,20,20])
    assert not support(s[:4]+bytes([20])+s[4:],[s])
