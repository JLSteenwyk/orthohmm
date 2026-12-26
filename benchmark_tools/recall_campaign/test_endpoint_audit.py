from itertools import combinations
import numpy as np

from endpoint_audit import coverage,mixture,vgnc_negatives


def test_vgnc_negative_domain_requires_reciprocal_representation():
    sp=[0,0,0,1,1,1,1,2,2,2]
    labels=dict(enumerate("ABCAAABBCD"))
    represented={s:{labels[i] for i,v in enumerate(sp) if s==v} for s in set(sp)}
    eligible={(i,j) for i,j in combinations(labels,2) if sp[i]!=sp[j] and labels[i]!=labels[j]
              and labels[j] in represented[sp[i]] and labels[i] in represented[sp[j]]}
    assert vgnc_negatives(labels,sp)==len(eligible)==6


def test_split_and_mixed_are_not_complements():
    x=mixture(np.array([0,0,1,1,1,2,2]),{"A":[0,1,2],"B":[3],"C":[5,6]})
    assert x["split_labels"]==1 and x["pieces"]==4
    assert x["labels_mixed"]==2 and x["mixed_label_groups"]==1
    assert x["max_labels_per_group"]==2 and x["touching_groups"]==3


def test_pair_coverage_independent_of_group_closure():
    g,sp=np.array([0,0,0,1]),np.array([0,0,1,1])
    closed=coverage(g,sp,None)
    native=coverage(g,sp,np.array([3]))
    assert closed["cross_coverage"]==native["cross_coverage"]==.75
    assert closed["pair_gene_fraction"]==.75 and native["pair_gene_fraction"]==.5
    assert closed["pairs_outside_final_groups"]==0 and native["pairs_outside_final_groups"]==1
    assert closed["predicted_cross_species_pairs"]==2 and native["predicted_cross_species_pairs"]==1
