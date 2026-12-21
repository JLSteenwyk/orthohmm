"""Development CLI only: MAFFT auto for markers and two iterations for gene families."""
import json
from pathlib import Path
import sys
from threading import Lock
from unittest.mock import patch

from alignment_pilot import command as pilot_command, validate
from orthohmm import phylogeny_pipeline as phy

MARKER = "species-tree family alignment"
GENE = "alignment"


def select(command, role):
    if role not in (MARKER, GENE):
        return command
    exe, path = command[0], Path(command[-1])
    if Path(exe).name != "mafft" or command != [exe, "--thread", "1", "--auto", "--anysymbol", str(path)]:
        raise ValueError("Expected one-thread MAFFT auto")
    if role == MARKER:
        return command
    return pilot_command("retree_two", {"mafft": exe}, path)


def run():
    from orthohmm.orthohmm import main

    output = Path(sys.argv[sys.argv.index("-o")+1])
    original = phy._run_to_file
    lock = Lock()

    def record(command, target, role):
        actual = select(command, role)
        original(actual, target, role)
        if role in (MARKER, GENE):
            validate(phy._read_fasta(Path(actual[-1])), target)
            with lock:
                print(json.dumps(dict(command=actual, role=role)), file=log, flush=True)

    with (output/"protected.jsonl").open("x") as log, patch.object(phy, "_run_to_file", record):
        main()


if __name__ == "__main__":
    run()
