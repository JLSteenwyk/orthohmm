from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import mixed_review as scoring
from test_ancestry_truth import constructed
from test_gates import balanced


def mock(panel):
    data = balanced()
    if panel=="U":
        data = [dict(row,view="stress",key=row["key"].replace("D","U")) for row in data[::4]]
    for row in data:
        row.update(edits=1,gene_p=.97,gene_r=.86,gene_f1=.91,d_gene_p=.001,d_gene_r=.02,
                   d_gene_f1=.01,**{"indirect_"+k:0 for k in scoring.registration.ADJUST})
    return data


class Review(unittest.TestCase):
    def test_complete(self):
        self.assertIn("mixed_review.py",scoring.driver())
        for mode in ("seq","phy"):
            obs = constructed(mode)
            d = obs.design
            obs.rates = dict(taxa=9,rate=.55,clustered=False)
            gt = np.array([0,0,1,1,2,2,3,3,3])
            obs.case.origins.update(dict(zip(obs.names,gt)))
            if mode=="phy":
                d.guide = np.array([0]+list(range(9,16)),np.int32),np.arange(1,9,dtype=np.int32)
            x,y = d.tasks
            p = (gt[x]==gt[y]).astype(float)
            with TemporaryDirectory() as td:
                path = Path(td)
                scores = dict(mixed=p,profile=p*.9+.05)
                records = scoring.project.stream(path,d,scores)
                scoring.table(path/"check.tsv",records)
                items = scoring.registration.unique(scoring.tab(path/"check.tsv"),("key","view","policy"))
                results = scoring.checked(path,obs,items,scores)
                self.assertEqual(len(results),40)
                self.assertFalse(items)
                self.assertEqual(results[0]["d_precision"],0.)
                self.assertTrue(any(r["d_recall"]>0 for r in results))

    def test_gate(self):
        for letter in ("D","U"):
            data = mock(letter)
            self.assertTrue(scoring.panel(data,letter)[0]["eligible"])
            for field,cut in (("d_gene_p",-1.e-8),("founder_d_precision",-1.e-8),
                              ("d_precision",-1.e-8),("d_recall",0.)):
                rows = [dict(row,**{field:cut}) for row in data]
                self.assertFalse(scoring.panel(rows,letter)[0]["eligible"])
            subset = [dict(r,d_recall=-.0021 if r["scale"] else .01) for r in data]
            metrics,_,_ = scoring.panel(subset,letter)
            self.assertIn("rate_recall",metrics["exclusions"])
            self.assertGreater(metrics["d_recall"],0.)

    def test_balance(self):
        order = scoring.risk.policies("seq")
        items = [dict(mode="seq",policy=p,method=r["method"],eligible=False,worst_p=.11,worst_f1=.01)
                for p,r in order.items()]
        self.assertIsNone(scoring.select("seq",items))
        items[1]["eligible"] = items[14]["eligible"] = True
        self.assertEqual(scoring.select("seq",items)["method"],"mixed")
        items[14]["worst_p"] = .12
        self.assertEqual(scoring.select("seq",items)["method"],"profile")
        with self.assertRaises(ValueError):
            scoring.select("seq",items[:-1])
