import unittest
import numpy as np
import stability_audit as st


class ParityTests(unittest.TestCase):
    def test_scope(self):
        terms = st.second.FIELDS["phy"]
        a = dict(z=np.zeros((2,len(terms))),x=np.arange(2))
        b = dict(z=a["z"].copy(),x=a["x"].copy())
        self.assertEqual(st.compare(a,b,"J013","phy")["changed"],0)
        b["z"][0,terms.index("filled_excess_separation")] = 2e-16
        self.assertEqual(st.compare(a,b,"J013","phy")["changed"],1)
        b["x"][0] = 1
        with self.assertRaises(ValueError):
            st.compare(a,b,"J013","phy")
        b["x"][0] = 0
        b["z"][0,0] = 1e-16
        with self.assertRaises(ValueError):
            st.compare(a,b,"J013","phy")
