import numpy as np

import terminal_model as model
from orthohmm.search.sequences import SpeciesSequences
from orthohmm.search.profile import build_profiles_batch


def test_eligibility():
    assert model.eligible(24,72)
    assert not model.eligible(24,73)
    assert not model.eligible(24,24)
    assert not model.eligible(23,36)


def test_bidirectional_span_and_off_band():
    rng = np.random.default_rng(552)
    flat = rng.integers(0,20,480,dtype=np.uint8)
    db = SpeciesSequences("x",["short","long"],flat,np.array([240,0],np.int64),np.array([240,480],np.int32))
    matrix = model.pe.get_matrix("BLOSUM62")
    long_db = SpeciesSequences("x",["long"],flat,np.array([0],np.int64),np.array([480],np.int32))
    emissions,insert,transition,off,length = build_profiles_batch(long_db,matrix,model.pe.get_background_freqs("BLOSUM62"))
    profiles = dict(source=np.array([1]),seq=flat,offset=off,length=length,transition=transition)
    g = np.array([0,1],np.int32)
    x,t,weight = model.word_candidates(g,db,profiles,np.array([0,1],np.int32))
    assert x.tolist()==[0] and weight[0]>0 and t.tolist()==[0]
    proposal = dict(q=x,p=t)
    info,counts = model.score(proposal,profiles,emissions,db,g,g,1,{})
    assert counts["changed"]==1 and counts["traced"]==1
    assert info["full"][0,1:].tolist()==[240,480,0,240,240]
    assert info["reverse"][0,1:].tolist()==[0,240,240,480,240]
    assert info["full"][0,0]==info["reverse"][0,0]
