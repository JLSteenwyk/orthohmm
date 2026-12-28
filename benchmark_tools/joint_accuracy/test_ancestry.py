from io import StringIO
import unittest

from Bio import Phylo
import numpy as np

from test_witness import example
from witness_features import anchors
from witness_graph import Observed,graph
from ancestry_features import FIELDS,gather,triplets,contrast
from ancestry_scopes import intact,make
from ancestry_trees import events_for_tree,read_guide


def tree(text):
    return Phylo.read(StringIO(text),"newick")


class ScopeTests(unittest.TestCase):
    def test_roundoff(self):
        pairs = np.random.default_rng(668).uniform(.00001,4.,size=(8192,2))
        def legacy(a,b):
            return (a-b)/(.02+a+b)
        self.assertTrue(any(legacy(a,b)!=-legacy(b,a) for a,b in pairs))
        for a,b in pairs:
            self.assertEqual(contrast(a,b),-contrast(b,a))

    def test_connected(self):
        # A tree crosses two roots; recovery crosses two sources.
        groups = np.array([0,0,1,1,2,2])
        src = np.array([0,0,0,1,2,3])
        np.testing.assert_array_equal(intact(groups,src),[0,0,0,0,1,1])
        obs = example()
        scopes = make(obs)
        self.assertNotEqual(scopes.local[6],scopes.local[7])
        self.assertEqual(scopes.wide[6],scopes.wide[7])
        self.assertEqual(len(scopes.pairs(obs.graph.species).x),93)

    def test_fallback(self):
        n = 310
        ids = np.arange(n,dtype=np.int32)
        groups = ids//100
        sp = ids%10
        q = np.array([0,101,100,201,200,301])
        t = np.array([101,0,201,100,301,200])
        h = graph(sp,q,t,np.full(len(q),5.))
        obs = Observed(list(map(str,ids)),h,np.full(n,300),groups,ids,ids)
        scopes = make(obs)
        self.assertEqual(scopes.links,3)
        self.assertEqual(scopes.overflow,1)
        np.testing.assert_array_equal(scopes.wide,groups)
        obs.lengths[100]=91
        scopes = make(obs)
        self.assertEqual(len(set(scopes.wide)),2)
        self.assertTrue(scopes.wide_ok.all())
        with self.assertRaises(ValueError):
            scopes.choose("unregistered")

    def test_guide(self):
        record = read_guide(tree("((a:1,b:2):1,c:3);"),list("cba"))
        np.testing.assert_array_equal(record.left,[2,3])
        np.testing.assert_array_equal(record.right,[1,0])
        self.assertEqual(record.distances[0,2],5.)
        self.assertEqual(record.distances[1,2],3.)
        for s in ["(a,b,c);","((a,a),b);"]:
            with self.assertRaises(ValueError):
                read_guide(tree(s),list("abc"))

    def test_events(self):
        raw = tree("((a:.1,b:.1)G0|S@Q:.3,c:.4)G1|D@R;")
        rows = {"G0":dict(pair_event="speciation",species_overlap_count="0",
                    mapping_conflict="false",branch_support="0.9",genes="a,b"),
                "G1":dict(pair_event="duplication",species_overlap_count="1",
                    mapping_conflict="true",branch_support="",genes="a,b,c")}
        ids = dict(a=0,b=1,c=2)
        sp = np.array([0,1,0])
        result = list(events_for_tree(raw,rows,ids,sp))
        self.assertEqual([(a,b) for a,b,_ in result],[(0,1),(1,2)])
        self.assertAlmostEqual(result[0][-1].distance,.2)
        self.assertAlmostEqual(result[1][-1].distance,.8)
        self.assertEqual(result[1][-1].support,-1.)
        self.assertEqual(result[1][-1].fraction,.5)
        rows["G1"]["species_overlap_count"]="0"
        with self.assertRaises(ValueError):
            list(events_for_tree(raw,rows,ids,sp))

    def test_symmetry(self):
        obs = example()
        h,g = obs.graph,obs.group
        bg = anchors(h,g)
        x,y = np.array([0,0,6,8,10,1]),np.array([2,3,7,9,17,2])
        z = triplets(h,bg,g,x,y)
        k = np.flatnonzero(z[:,0])
        self.assertGreater(len(k),0)
        np.testing.assert_array_equal(z,triplets(h,bg,g,y,x))
        guide = read_guide(tree("((a:1,b:1):1,(c:1,(d:1,e:1):1):1);"),list("abcde"))
        for mode in ("seq","phy"):
            other = (guide,{}) if mode=="phy" else ()
            scored = gather(mode,obs,bg,x,y,g[x]==g[y],*other)
            np.testing.assert_array_equal(scored,gather(mode,obs,bg,y,x,g[y]==g[x],*other))
            self.assertEqual(scored.shape,(6,len(FIELDS[mode])))
        with self.assertRaises(ValueError):
            gather("seq",obs,bg,x,y,g[x]==g[y],guide,{})


if __name__=="__main__":
    unittest.main()
