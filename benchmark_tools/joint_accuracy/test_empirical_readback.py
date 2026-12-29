from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import unittest

import empirical_readback as study
from common import write,digest


class Gate(unittest.TestCase):
    def test_active_permission_first(self):
        failure = ValueError("No evidence")
        with patch.object(study.registry,"authorize",side_effect=failure):
            with patch.object(study.metrics.raw_score,"Study") as read:
                with self.assertRaisesRegex(ValueError,"No evidence"):
                    study.sealed()
                read.assert_not_called()
        self.assertIn("empirical_readback.py",study.driver())

    def test_seal_validation(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            name = root/"J032_attempts.json"
            folders = [root/"a",root/"b"]
            for folder in folders:
                folder.mkdir()
                write(folder/"verified.json",{"key":folder.name})
            attempts = {"p":"a","q":"b"}
            write(name,attempts)
            receipt = dict(attempts=attempts,permission="approved",index=digest(name),
                           source=study.sources(folders),driver=study.forecast.driver())
            with patch.object(study.registry,"HERE",root):
                study.validate_index(receipt,attempts,"approved",folders)
                with self.assertRaises(ValueError):
                    study.validate_index(receipt,attempts,"approved",folders[:1])
                with self.assertRaises(ValueError):
                    study.validate_index(receipt,attempts,"expired",folders)
                (folders[0]/"verified.json").write_text('{"changed":true}\n')
                with self.assertRaises(ValueError):
                    study.validate_index(receipt,attempts,"approved",folders)

    def test_incomplete(self):
        with patch.object(study,"sealed",return_value=({("qfo","phy"):Path("tmp")},{})):
            with self.assertRaisesRegex(ValueError,"excluded"):
                study.bind("qfo","seq")
        with self.assertRaisesRegex(ValueError,"Repeated"):
            study.index([dict(endpoint="a"),dict(endpoint="a")])
