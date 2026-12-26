import numpy as np

from copy_diagnosis import classify,adjacency


def test_controlled_competition():
    sp = [0,0,1,1]
    supported = adjacency(sp,np.array([3,6]))
    leader = [{1:3},{1:2},{0:0},{}]
    old = [0,0,1,2]
    new = [0,0,0,2]
    assert classify(0,2,sp,old,new,supported,leader)==("outside","alternative")
    assert classify(2,0,sp,old,new,supported,leader)==("source","pair")
    assert classify(3,0,sp,old,new,supported,leader)==("absent","none")
    assert classify(0,3,sp,old,new,supported,leader)==("absent","pair")
    assert classify(0,2,sp,old,[0,0,0,0],supported,leader)==("group","alternative")
