"""R750. Isolate the dense-taxon simulator without changing the R723b virtual environment."""
import sys
from unittest.mock import patch

import reader_env
from common import REC
from panel import rows
from validation_register import records


def check(observed):
    expected = records("R723b_inventory")+records("R724_inventory",package="DendroPy")
    def keyed(data):
        return {r["package"]:(r["version"],r["direct"],r["dependency_source_sha256"]) for r in data}
    if len(observed)!=len(expected) or keyed(observed)!=keyed(expected):
        raise ValueError("Different package identities")


def run(label):
    with patch.object(reader_env,"SIM",reader_env.SIM+("dendropy==5.0.8",)):
        reader_env.run(label,"simulation")
    check(list(rows(REC/"results"/label/"inventory.tsv")))


if __name__=="__main__":
    run(sys.argv[1])
