from itertools import product
import unittest
import held_review as h


class IndependentTests(unittest.TestCase):
    def test_criterion(self):
        rows = []
        keys = ("A","B","C","E")
        for k,v in product(keys,h.gates.VIEWS):
            rates = dict.fromkeys((*h.gates.DELTAS,*h.gates.RATIOS,"gene_p","gene_r","gene_f1",
                     "d_gene_p","d_gene_r","d_gene_f1","d_coverage","prior_precision","prior_recall",
                     "prior_f1","control_precision","control_recall","control_f1"),.02)
            counts = dict.fromkeys(("added_tp","added_fp","removed_fp","lost_tp","fp_ancestral","fp_recent",
                     "fp_unrelated","tp","fp","fn","prior_fp","prior_fn"),2)
            rows.append(dict(key=k,view=v,taxa=8,scale=.54,clustered=False,mode="phy",**rates,**counts))
        self.assertEqual(h.review(rows,keys)[0]["status"],"review")
        with self.assertRaises(ValueError):
            h.review(rows[:-1],keys)
        with self.assertRaises(ValueError):
            h.review(rows[:-1]+[rows[0]],keys)
        adverse = [dict(r,d_precision=-1e-7 if r["view"]=="both" else .03) for r in rows]
        summary,_,_ = h.review(adverse,keys)
        self.assertGreater(summary["d_precision"],0)
        self.assertEqual(summary["reasons"],"both_precision")
        for key,value in (("d_recall",0.),("founder_d_precision",-1e-12),("d_f1",-.1)):
            self.assertEqual(h.review([dict(r,**{key:value}) for r in rows],keys)[0]["status"],"reject")
