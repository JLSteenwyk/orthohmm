from pathlib import Path
from types import SimpleNamespace
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import edit_products as e
from test_verify_edits import case


class Products(unittest.TestCase):
    def test_round_trip(self):
        for phy in [False,True]:
            old,data = case(phy)
            groups,pairs,_ = e.verify.result(old,data)
            names = ["x","ab.2","b","a"]
            obs = SimpleNamespace(source=old,names=names,ids={g:i for i,g in enumerate(names)},
                                  taxa=["t"+str(i) for i in range(4)])
            with TemporaryDirectory() as temporary:
                path = Path(temporary)
                e.save(path,obs,groups,pairs)
                e.double_check(path,obs,groups,pairs)
                with self.assertRaises(FileExistsError):
                    e.save(path,obs,groups,pairs)
                with self.assertRaises(ValueError):
                    e.double_check(path,obs,np.arange(4),pairs)
                if phy:
                    with self.assertRaises(ValueError):
                        e.double_check(path,obs,groups,pairs[:-1])
                    with self.assertRaises(ValueError):
                        e.read_native(path/"pairs.tsv",obs.ids,old.sp,obs.taxa[::-1])
                else:
                    self.assertFalse((path/"pairs.tsv").exists())
                    with self.assertRaises(ValueError):
                        e.save(path,obs,groups,np.empty(0,int))

    def test_duplicate(self):
        with TemporaryDirectory() as temp:
            path = Path(temp)/"pairs.tsv"
            path.write_text("gene_a\tspecies_a\tgene_b\tspecies_b\na\tx\tb\ty\na\tx\tb\ty\n")
            with self.assertRaisesRegex(ValueError,"sorted set"):
                e.read_native(path,{"a":0,"b":1},np.arange(2),["x","y"])
