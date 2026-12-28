import unittest
import numpy as np
from threadpoolctl import threadpool_limits

from witness_cases import DEV,FOLDS,Design,encode_pairs,fold_keys,pair_label
from witness_extract import VIEWS
from witness_features import FIELDS,SETS
from witness_graph import Candidates
from witness_learn import Sample,training,fit,predict,error


def toy_rows():
    rng = np.random.default_rng(5)
    result = []
    for k in DEV[:2]:
        for i,v in enumerate(VIEWS):
            n = 300+i*13
            z = rng.standard_normal((n,len(FIELDS))).astype(np.float32)
            target = z[:,0]>0
            result.append(Sample(k,v,z,target,z[:,4]>0))
    return result


class Crossfit(unittest.TestCase):
    def test_parts(self):
        tests = []
        for i in range(len(FOLDS)):
            train,test = fold_keys(i)
            self.assertFalse(set(train)&set(test))
            self.assertEqual(len(train),6)
            tests.extend(test)
        self.assertEqual(sorted(tests),list(DEV))
        with self.assertRaises(ValueError):
            fold_keys(-1)

    def test_weights(self):
        rows = toy_rows()
        x,y,w = training(rows,DEV[:2])
        self.assertAlmostEqual(w.mean(),1.)
        self.assertEqual(len(x),len(y))
        self.assertEqual(len(w),len(y))
        idx = 0
        for r in rows:
            self.assertAlmostEqual(w[idx:idx+len(r.label)].sum(),len(w)/len(rows))
            idx+=len(r.label)
        for bad in (rows[:-1],rows[1:]+[rows[-1]],rows*2):
            with self.assertRaises(ValueError):
                training(bad,DEV[:2])
        with self.assertRaises(ValueError):
            training(rows,DEV[1:3])

    def test_candidate_checks(self):
        sp = np.array([0,1,2,0])
        g = np.array([0,0,1,1])
        pairs = Candidates(*map(np.array,([0,1],[0,1],[0,1,2],[0,2],[1,3])))
        d = Design("D0","intact","phy",sp,g,g,pairs,np.zeros((2,len(FIELDS))))
        d.validate()
        self.assertFalse(d.cross().any())
        np.testing.assert_array_equal(d.code(),[1,11])
        self.assertEqual(list(encode_pairs([("a","b"),("d","c")],list("bacd"))),[1,11])
        pairs.right[0]=1
        with self.assertRaises(ValueError):
            d.validate()
        pairs.right[0]=0
        d.z[0,-1]=np.nan
        with self.assertRaises(ValueError):
            d.validate()

    def test_founder(self):
        # A late duplication creates paralogs sharing the same founder.
        origins = dict(a=(0,0),b=(0,0),c=(0,1),d=(1,0))
        same = pair_label(list("abcd"),origins,np.array([0,0,0]),np.array([1,2,3]))
        self.assertEqual(list(same),[True,False,False])

    def test_nested(self):
        rows = toy_rows()
        x,y,w = training(rows,DEV[:2])
        rng = np.random.default_rng(9)
        test = rng.normal(size=(501,len(FIELDS))).astype(np.float32)
        with threadpool_limits(limits=1):
            for method,count in SETS.items():
                model = fit(x,y,w,method)
                self.assertEqual(model.n_features_in_,count)
                p = predict(model,test)
                other = test.copy()
                other[:,count:] *= -1
                np.testing.assert_array_equal(p,predict(model,other))
                self.assertGreater(np.mean((p>.5)==(test[:,0]>0)),.95)
                np.testing.assert_array_equal(p,predict(fit(x,y,w,method),test))
                self.assertFalse(len(predict(model,test[:0])))
        record = rows[0]
        report = list(error(record,record.label.astype(float)))
        self.assertEqual(sum(i["n"] for i in report),len(record.z))
        self.assertEqual(sum(i["squared_error"] for i in report),0)


if __name__=="__main__":
    unittest.main()
