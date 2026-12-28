"""Manual examples and independent checks of the diagnostic accounting."""
import itertools
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest

from joint_audit import loss_signal
from joint_occupancy import occupancy, propensity
from joint_scores import (Case, changes, connected, grouped, labels, measures,
                          pair_table, paths, subset)
from benchmark_tools.simulation_conditions import score_pairs


class Occupancy(unittest.TestCase):
    def test_holdout_species(self):
        owners = dict(a="A",b="B",c="C",d="D",e="D",f="A",g="B")
        groups = dict(a=1,b=1,c=1,d=1,e=1,f=2,g=2)
        anchors = occupancy(groups, owners)
        # D duplication does not inflate anchor eligibility for A/B/C.
        self.assertEqual(anchors,{"A":{},"B":{},"C":{2:0},"D":{1:1,2:0}})
        self.assertEqual(propensity(anchors["D"]),(2,1,.5))
        self.assertEqual(propensity(anchors["D"],[1]),(1,0,.25))
        self.assertEqual(propensity(anchors["C"],[2]),(0,0,None))

    def test_missingness(self):
        owners = {f"{s}{i}":s for s in "ABCDE" for i in range(12) if s!="E" or i<3}
        groups = {g:g[1:] for g in owners}
        data,summary = loss_signal(groups,owners,dict(A=1,B=1,C=1,D=1,E=.25))
        self.assertAlmostEqual(summary["correlation"],1)
        self.assertEqual(data[-1]["anchors"],12)
        self.assertEqual(data[-1]["present"],3)
        self.assertIsNone(loss_signal(groups,owners,{s:1. for s in "ABCDE"})[1]["correlation"])


class Metrics(unittest.TestCase):
    def test_pairs(self):
        rng = random.Random(38956)
        for i in range(32):
            sp = {str(g):rng.randrange(4) for g in range(25)}
            pool = [(a,b) for a,b in itertools.combinations(sorted(sp),2) if sp[a]!=sp[b]]
            truth = set(rng.sample(pool,rng.randrange(1,len(pool))))
            before,after = [set(rng.sample(pool,rng.randrange(1,len(pool)))) for _ in range(2)]
            old,new = measures(before,truth,sp),measures(after,truth,sp)
            other = score_pairs(after,truth,sp)
            for k in ("precision","recall","f1","predicted_pairs","tp","fp","fn"):
                self.assertEqual(new[k],other[k])
            self.assertEqual(sum(new[k] for k in ("tp","fp","fn","tn")),len(pool))
            d = changes(before,after,truth)
            self.assertEqual(old["tp"],d["kept_tp"]+d["lost_tp"])
            self.assertEqual(old["fp"],d["kept_fp"]+d["removed_fp"])
            self.assertEqual(new["tp"],d["kept_tp"]+d["added_tp"])
            self.assertEqual(new["fp"],d["kept_fp"]+d["added_fp"])

    def test_ancestry(self):
        c = Case(dict(a=0,b=1,c=1,d=2,e=3),
                 dict(a=(1,1),b=(1,1),c=(1,0),d=(1,1),e=(2,0)),
                 dict(a="mixed",b="mixed",c="mixed",d="mixed",e="fast"),
                 {("a","b"),("b","d")})
        groups = dict(a=0,b=0,c=0,d=0,e=1)
        pairs = grouped(groups,c.owners)
        self.assertEqual(len(pairs),5)
        s = c.strata(pairs|{("b","e")})
        self.assertEqual((s["fp_unrelated"],s["fp_ancestral"],s["fp_recent"]),(1,2,1))
        self.assertEqual(subset(pairs,{"a","b","c"}),{("a","b"),("a","c")})
        self.assertEqual(c.partition_counts(groups),
            dict(roots=3,groups=2,fragmented=0,mixed=1))

    def test_missing_categories(self):
        truth = {("a",v) for v in "bcdefgh"}
        base = {g:i for i,g in enumerate("abcdefgh")}
        same = lambda g: {**base,g:0}
        counts = paths(truth,{("a","b")},same("c"),same("d"),same("e"),
                       same("f"),{("g","a")})
        self.assertEqual(list(counts.values()),[1]*6)
        self.assertEqual(paths(truth,set(),base,None,base,base,{})["fn_no_primary_hit"],7)

    def test_reader_checks(self):
        with TemporaryDirectory() as td:
            f = Path(td)/"input"
            owners = dict(a="A",b="B",c="C",d="D")
            f.write_text("og1: a c\nog2: b d\n")
            self.assertEqual(labels(f,owners,True),dict(a=0,b=1,c=0,d=1))
            f.write_text("a b d\na c\n")
            with self.assertRaises(ValueError):
                labels(f,owners)
            f.write_text("a c 2\nb c 0.1\n")
            u = connected(f,owners)
            self.assertEqual(u["a"],u["b"])
            self.assertNotEqual(u["a"],u["d"])
            header = "gene_a\tspecies_a\tgene_b\tspecies_b\n"
            f.write_text(header+"a\tA\tb\tB\n")
            self.assertEqual(pair_table(f,owners),{("a","b")})
            f.write_text(header+"a\tA\tb\tB\n"*2)
            with self.assertRaises(ValueError):
                pair_table(f,owners)


if __name__=="__main__":
    unittest.main()
