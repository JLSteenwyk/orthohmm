"""R986 reuses the registered R946 experiment with separately pinned modules."""
import sys
from unittest.mock import patch

from common import digest
import repeat_cost


CANDIDATE = {
    "recovery_evidence":"127d4fbc40f0d80ec8a33610ab4ff8134a14366cf1598e9bb581e10976a7efcb",
    "compact_recovery":"fd5f024303942f685e34bbe50ce0a350b3916cc04687e839944f0b0860f9ff7b",
}


def run(label):
    if digest(repeat_cost.__file__)!="39653de28c36e27946fb21b9cb88b4d5a5fd90e335e1861e7603ac3d46c50537":
        raise ValueError("Different comparison template")
    with patch.object(repeat_cost,"CANDIDATE",CANDIDATE):
        repeat_cost.run(label)


if __name__=="__main__":
    run(sys.argv[1])
