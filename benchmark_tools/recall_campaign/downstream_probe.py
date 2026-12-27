"""R768c: the CLI needs an existing empty output directory."""
import sys
from unittest.mock import patch

import overlap_probe as probe


def run(label):
    downstream = probe.downstream

    def with_out(dest,threads):
        (dest/"out").mkdir()
        return downstream(dest,threads)

    with patch.object(probe,"downstream",with_out):
        probe.run(label,"downstream")


if __name__=="__main__":
    run(sys.argv[1])
