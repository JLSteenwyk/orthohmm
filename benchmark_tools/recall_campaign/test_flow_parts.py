import numpy as np
import pytest
from flow_parts import capped,collapse,intersection,local_edges,read_part,sources


def test_diffusion_input_deduplicated_and_separated():
    a=np.array([0,0,1,1,1,1])
    free=np.array([1,1,1,0,1,1],bool)
    k,v=local_edges(a,free,np.array([0,1,1,2,2,4]),np.array([1,0,2,3,2,5]),np.arange(1,7))
    x,y,w=collapse([(k,v)],6)
    assert (x.tolist(),y.tolist(),w.tolist())==([0,4],[1,5],[2,6])


def test_reject_crossed_parent_and_lost_input(tmp_path):
    f=tmp_path/"blocks"
    active=np.ones(4,bool)
    parents=np.array([0,0,1,1])
    nodes=np.arange(4)
    f.write_text("0 2\n1 3\n")
    with pytest.raises(ValueError,match="Crossed"):
        read_part(f,parents,active,nodes)
    f.write_text("1 0\n")
    with pytest.raises(ValueError,match="Omitted"):
        read_part(f,parents,active,nodes)
    f.write_text("1 0\n3 2\n")
    assert read_part(f,parents,active,nodes).tolist()==[0,0,2,2]


def test_consensus_respects_original_partition_and_taxon_limit():
    a=np.array([0,0,0,3,3,5])
    b=np.array([1,0,0,3,3,5])
    part=intersection(a,b)
    assert part.tolist()==[0,1,1,3,3,5]
    old=np.array([0,1,1,2,3,3])
    active=np.ones(6,bool)
    scopes=sources(old,active,part)
    assert np.flatnonzero(scopes["unassigned"]).tolist()==[0,3]
    assert np.flatnonzero(scopes["intact"]).tolist()==[0,1,2,3]
    live,size=capped(part,active,np.array([0,1,2,1,1,2]),2)
    assert np.flatnonzero(live).tolist()==[1,2] and size.tolist()==[2]
