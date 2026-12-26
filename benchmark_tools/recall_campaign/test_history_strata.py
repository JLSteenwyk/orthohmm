"""Differential loss is measured in the native history, not after masking."""
from history_strata import describe,history_index,species


def classify(graph,x,y):
    _,_,paths,ext = history_index(graph)
    return describe(graph,paths,{k:set(map(species,v)) for k,v in ext.items()},x,y)


def test_history_strata_differential_loss_and_postspeciation():
    graph = dict(Root_1=("D",("Root_2","Root_3")),Root_2=("S",("A_4","B_5")),
                 Root_3=("S",("A_6","B_7")),A_4=("F",()),B_5=("L",()),
                 A_6=("L",()),B_7=("F",()))
    assert classify(graph,"A_4","B_7")[1]=="reciprocal_loss"
    graph["A_6"] = ("D",("A_8","A_9"))
    graph["A_8"] = graph["A_9"] = ("F",())
    assert classify(graph,"A_4","B_7")[1]=="one_sided_loss"
    assert classify(graph,"A_8","B_7")== (True,"pre_post","asymmetric","terminal")
    graph["B_5"] = ("F",())
    assert classify(graph,"A_4","B_7")[1]=="copies_both"
    assert classify(graph,"A_4","B_5")== (True,"pre","both","none")
