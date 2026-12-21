import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from replay_qfo import compare, endpoints


class QfoChecks(unittest.TestCase):
    def test_gate_is_per_primary_endpoint_and_inclusive(self):
        values = {name: dict(f1=.8, precision=.8, recall=.8)
                  for name in ("VGNC F", "SwissTrees F", "TreeFam-A F")}
        new = {name: dict(scores) for name, scores in values.items()}
        new["VGNC F"].update(f1=.795, recall=.78)
        new["TreeFam-A F"]["f1"] = .6
        self.assertEqual(compare(values, new)["failed_primary"], [])
        new["SwissTrees F"]["f1"] = .79499
        result = compare(values, new)
        self.assertEqual(result["failed_primary"], ["SwissTrees F"])
        self.assertAlmostEqual(result["delta"]["VGNC F"]["recall"], -.02)
        new["SwissTrees F"]["precision"] = float("nan")
        with self.assertRaises(ValueError):
            compare(values, new)

    def test_axes_are_named_and_participant_checked(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for name in ("VGNC", "SwissTrees", "TreeFam-A"):
                dest = folder/"results"/name
                dest.mkdir(parents=True)
                row = dict(participant_id="example", metric_x=.9, metric_y=.6)
                data = dict(challenge_participants=[row],
                            visualization=dict(x_axis="PPV", y_axis="TPR"))
                path = dest/(name+".json")
                path.write_text(json.dumps(dict(datalink=dict(inline_data=data))))
            result = endpoints(folder, "example")["VGNC F"]
            self.assertAlmostEqual(result["f1"], .72)
            self.assertEqual(result["precision"], .9)
            self.assertEqual(result["recall"], .6)
            with self.assertRaisesRegex(ValueError, "participant"):
                endpoints(folder, "other")
            data["visualization"]["y_axis"] = "PPV"
            path.write_text(json.dumps(dict(datalink=dict(inline_data=data))))
            with self.assertRaisesRegex(ValueError, "axes"):
                endpoints(folder, "example")
