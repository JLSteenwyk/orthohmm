import itertools
import unittest

import gain_balance as gain


def example(key,view="one",mode="seq"):
    return dict(key=key,view=view,mode=mode,policy="trial",tp=90,fp=10,fn=10,
                added_tp=20,added_fp=5,lost_tp=10,removed_fp=15,
                precision=.9,recall=.9,f1=.9,d_precision=.9-.8,d_recall=.9-.8,d_f1=.9-.8)


class NetEffects(unittest.TestCase):
    def test_attribution(self):
        r = gain.decode(example("x"))
        self.assertAlmostEqual(r["p_removed_fp"],.12)
        self.assertAlmostEqual(r["p_added_tp"],.04)
        self.assertAlmostEqual(r["p_lost_tp"],-.02)
        self.assertAlmostEqual(r["p_added_fp"],-.04)
        self.assertAlmostEqual(r["r_lost_tp"],-.1)
        self.assertAlmostEqual(r["r_added_tp"],.2)
        self.assertEqual(0,r["r_removed_fp"])

    def test_small_counts(self):
        n = 0
        for t,f,m,a,b,c,d in itertools.product(range(3),repeat=7):
            if a>t or b>f or c>m or not t+f or not t+m or not (t-a+c+f-b+d):
                continue
            gain.changes(t,f,m,a,b,c,d)
            n+=1
        self.assertGreater(n,100)

    def test_mismatch(self):
        for wrong in (dict(d_recall=.2),dict(lost_tp=11),dict(prior_fn=0),dict(added_fp=-1)):
            with self.assertRaises(ValueError):
                gain.decode(dict(example("x"),**wrong))

    def test_no_double_counting(self):
        rows = [example(k,v) for k in ("x","y") for v in ("a","b")]
        data,interval = gain.summarize(rows,("x","y"),("a","b"))
        self.assertEqual(data["added_tp"],80)
        self.assertEqual(data["precision_of_additions"],.8)
        self.assertEqual(data["false_fraction_removed"],.6)
        self.assertEqual(interval[0]["positive"],2)
        self.assertAlmostEqual(interval[0]["min_loo"],.1)
        for items in (rows[1:],rows+[rows[-1]],[dict(rows[0],mode="phy"),*rows[1:]]):
            with self.assertRaises(ValueError):
                gain.summarize(items,("x","y"),("a","b"))
