from pathlib import Path
import subprocess
import sys

import numpy as np
from internal_consensus import remove_competition,mutual,graph


def test_transfer_entrypoint_resolves_recall_topology():
    subprocess.run([sys.executable,"-c","import internal_standard; from marker_topology import truth_path"],
                   check=True,cwd=Path(__file__).parent)


def test_new_gene_taxon_slots_reserved_in_both_directions():
    sp = np.array([0,0,1,1,2])
    prior = np.array([2])
    # Only 0-4 and 1-3 are vacant. 0-2, 0-3, 1-2 are occupied.
    assert remove_competition(sp,prior,np.array([2,3,4,7,8])).tolist()==[4,8]


def test_reciprocal_leader_needs_strict_gap():
    sp = np.array([0,1,2],np.int32)
    h = graph.Leaders(np.array([0,1,2,3]),np.array([1,0,0]),np.ones(3),np.zeros(3))
    assert mutual(np.array([1,2]),sp,h).tolist()==[True,False]
    h.runner_up[1] = h.score[1]
    assert not mutual(np.array([1]),sp,h).any()
