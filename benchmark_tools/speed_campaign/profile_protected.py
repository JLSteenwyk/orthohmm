"""Fresh canonical development profile with the protected-marker alignment policy."""
from contextlib import contextmanager
import json
from pathlib import Path
import shutil
from threading import Lock
from unittest.mock import patch

import profile_cli
from protected_cli import GENE, MARKER, phy, select, validate


def identity():
    tools = {shutil.which(name): None for name in ("mafft", "FastTree")}
    if None in tools:
        raise FileNotFoundError("MAFFT and FastTree required")
    files = (Path(__file__), Path(__file__).with_name("protected_cli.py"),
             Path(__file__).with_name("alignment_pilot.py"))
    return dict(name="protected", tools={p: profile_cli.digest(Path(p)) for p in tools},
                drivers={p.name:profile_cli.digest(p) for p in files})


@contextmanager
def profile(root):
    # Install inside profile_cli.instrument(), so its timers measure the
    # selected subprocess, not this additional residue and logging check.
    timed = phy._run_to_file
    lock = Lock()
    with (root/"out/protected.jsonl").open("x") as stream:
        def invoke(command, target, role):
            actual = select(command, role)
            timed(actual, target, role)
            if role in (MARKER, GENE):
                validate(phy._read_fasta(Path(actual[-1])), target)
                with lock:
                    print(json.dumps(dict(command=actual, role=role)), file=stream, flush=True)

        with patch.object(phy, "_run_to_file", invoke):
            yield


def configure(root, policy, kalign, manifest):
    if policy or kalign or not {"--phylogeny", "--search_result_order"} <= set(manifest["flags"]):
        raise ValueError("Expected unmodified canonical Phy settings")
    manifest["trial"] = identity()
    return profile(root)


if __name__ == "__main__":
    with patch.object(profile_cli, "alignment_trial", configure):
        profile_cli.main()
