from pathlib import Path
import unittest

import mixed_cases as m


class Sources(unittest.TestCase):
    def test_panel(self):
        root = Path("/")
        self.assertEqual(sum(len(m.views(k)) for k in m.KEYS),40)
        for k in ("H0","V1","T0","D8","U-1"):
            with self.assertRaises(ValueError):
                m.paths(root,k)
        for k in m.KEYS:
            paths = m.paths(root,k)
            self.assertEqual(len(paths),len(set(paths)))
            self.assertFalse(any(path.name.startswith(("J018","J019","J025")) for path in paths))

    def test_context(self):
        self.assertIn("mixed_cases.py",m.driver())
        for mode,widths in m.SETS.items():
            self.assertEqual(widths["profile"]-widths["mixed"],24)
            self.assertEqual(len(m.FIELDS[mode]),len(set(m.FIELDS[mode])))
