import unittest
import relationship_choice as r


class Choice(unittest.TestCase):
    def test_dominance(self):
        a = dict(D_p=.9,D_r=.8,U_p=.9,U_r=.7)
        b = dict(a,U_r=.9)
        c = dict(a,D_p=1.,U_r=.6)
        self.assertIn("relationship_choice.py",r.driver())
        self.assertFalse(r.pareto(a,[a,b,c]))
        self.assertTrue(r.pareto(b,[a,b,c]))
        self.assertTrue(r.pareto(c,[a,b,c]))
        self.assertTrue(r.pareto(a,[a,dict(a)]))

    def test_direct_gate(self):
        a = dict.fromkeys(r.gates.DELTAS,.004)
        a.update(dict.fromkeys(r.gates.RATIOS,.90))
        for name in r.audit.GENES:
            a[name],a["d_"+name] = .95,0.
        a.update(fp=350,fn=600,added_tp=100,added_fp=20,lost_tp=40,removed_fp=10,scale=1.,d_f1=.0005)
        for change,passed in (({},True),({"added_fp":21},False),({"d_recall":-.002},True),
                              ({"d_recall":-.002001},False),({"d_gene_p":-.00001},False)):
            x = r.additional([a,dict(a,scale=2.,**change)])
            self.assertEqual(x["eligible"],str(passed))

    def test_counts(self):
        def update(tp,fp,fn):
            item = dict(mode="seq",key="D0",view="intact",scale="1.",taxa="4",clustered="True")
            for prefix in ("","founder_","shared_","other_"):
                item.update({prefix+k:str(v) for k,v in r.reg.effects.metrics(tp,fp,fn).items()})
            item.update(dict.fromkeys(r.audit.GENES,".8"))
            return item
        old,new = update(10,3,2),update(11,2,1)
        diff = dict(new,added_tp="2",lost_tp="1",added_fp="1",removed_fp="2")
        for k in r.gates.DELTAS:
            key = k.replace("d_","") if not k.startswith("shared_") else k.replace("shared_d_","shared_")
            diff[k] = float(new[key])-float(old[key])
        for k in r.audit.GENES:
            diff["d_"+k] = 0.
        self.assertEqual(r.compare(new,old,diff)["tp"],11)
        with self.assertRaises(ValueError):
            r.compare(new,old,dict(diff,added_tp=1))
