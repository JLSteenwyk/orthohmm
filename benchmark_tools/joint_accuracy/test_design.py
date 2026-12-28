"""Unit controls never open a named simulation panel."""
import csv
from itertools import combinations
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest

from Bio import SeqIO

import joint_runs as jr
from joint_runs import panel as jp
from common import HERE, digest, read


class DesignTests(unittest.TestCase):
    def test_history_ids(self):
        rows = [jp.design(f"{p}{i}") for p,(_,n,*_) in jp.PANELS.items() for i in range(n)]
        self.assertEqual(len({r["seed"] for r in rows}),20)
        for bad in ("D8","V4","D-1","D01"):
            with self.assertRaises(ValueError):
                jp.design(bad)
        self.assertEqual(len(set(tuple(jr.order(2,i)) for i in range(4))),4)

    def test_baselines(self):
        def rows(path):
            with path.open() as f:
                return list(csv.DictReader(f,delimiter="\t"))
        previous = rows(HERE/"R493_deltas.tsv")
        actual = rows(Path(__file__).with_name("BENCHMARK_SUMMARY.tsv"))
        self.assertEqual(len(previous),10)
        self.assertEqual(len(actual),20)
        for stage, arm in (("original","e5c44d89"), ("recovery","R138")):
            for data in previous:
                match, = [a for a in actual if (a["experiment"],a["mode"],a["benchmark"]) ==
                          (arm,data["mode"],data["endpoint"])]
                for metric in ("precision","recall","f1"):
                    self.assertEqual(match[metric],data[metric+"_"+stage])

    def test_candidates(self):
        st = jp.tree(12, random.Random(663))
        for i,k in enumerate(sorted(set(jp.DESIGN))):
            tree, pairs, meta = jp.locus(st,333,i,k)
            species = set(jp.leaves(st))
            genes = meta["tips"]
            self.assertEqual(set(jp.leaves(tree)),set(genes))
            self.assertTrue(all(genes[a][0]!=genes[b][0] for a,b in pairs))
            if k=="ancient":
                self.assertEqual(len(genes),2*len(species))
                self.assertEqual(len(pairs),len(species)*(len(species)-1))
            if k=="recent":
                self.assertGreater(len(genes),len(species))
                self.assertTrue(any(genes[a][0]!=genes[b][0] and (a,b) not in pairs
                                    for a,b in combinations(sorted(genes),2)))

    def test_cross(self):
        spec = dict(key="unit",seed=317,taxa=10,model="wag",rate=.75,clustered=True)
        with TemporaryDirectory() as td:
            src = Path(td)/"panel"
            design = ("marker",)*10+("fast","ancient","mixed","recent")
            cases = jp.generate(src,spec,design)
            replay = jp.generate(Path(td)/"repeat",spec,design)
            self.assertEqual([r["truth_sha256"] for r in cases],[r["truth_sha256"] for r in replay])
            data = read(src/"history.json")
            losses, drop = map(set,(data["losses"],data["omissions"]))
            self.assertTrue(losses-drop and drop-losses)
            views, truth = [], []
            for r in cases:
                _,actual,files,owners,sp = jr.case_inputs(r)
                seqs = {}
                for f in files:
                    with open(f["absolute_path"]) as source:
                        seqs.update({x.id:str(x.seq) for x in SeqIO.parse(source,"fasta")})
                self.assertEqual(set(owners),set(seqs))
                self.assertEqual(len(sp),spec["taxa"])
                views.append(seqs)
                truth.append(set(map(tuple,actual["ortholog_pairs"])))
            for i,excluded in enumerate((set(),losses,drop,losses|drop)):
                self.assertEqual(views[i],{g:x for g,x in views[0].items() if g not in excluded})
                self.assertEqual(truth[i],{(a,b) for a,b in truth[0] if a not in excluded and b not in excluded})
            self.assertEqual(truth[3],truth[1] & truth[2])
            self.assertEqual(digest(src/"history.json"),digest(Path(td)/"repeat"/"history.json"))
            self.assertEqual(len(files), spec["taxa"])
            (Path(r["input"])/"unexpected").touch()
            with self.assertRaises(ValueError):
                jr.case_inputs(r)

    def test_audit(self):
        arms = {k:dict(status="complete",hit_key="equal") for k in jr.ARMS}
        jr.verify_matched(arms)
        arms[jr.ARMS[1]]["hit_key"]="drift"
        with self.assertRaises(ValueError):
            jr.verify_matched(arms)
        with self.assertRaises(ValueError):
            jr.verify_matched({})


if __name__=="__main__":
    unittest.main()
