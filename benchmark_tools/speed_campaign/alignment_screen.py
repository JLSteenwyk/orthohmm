"""Research-only command selection for fresh, uncached phylogeny screens."""
from contextlib import contextmanager
from pathlib import Path
import json
import shutil
from threading import Lock
from unittest.mock import patch

from orthohmm import phylogeny_pipeline as phy
from profile_cli import digest
from schedule_replay import lengths


LIMIT = 8192
POLICY = "unrefined_short_mafft_long_v1"


def select(path, famsa, mafft):
    total, length = lengths(path)
    if length > LIMIT:
        return [mafft, "--thread", "1", "--auto", "--anysymbol", str(path)], total, length
    return [famsa, "-t", "1", "-refine_mode", "off", str(path), "STDOUT"], total, length


@contextmanager
def screen(enabled, out, aligner):
    if not enabled:
        yield
        return
    if not Path(aligner).is_absolute() or Path(aligner).name != "famsa":
        raise ValueError("Expected absolute famsa path and active residue validation")
    if phy._alignment_mode(aligner) != "famsa_single_thread":
        raise ValueError("No validation for experimental aligner")
    mafft = shutil.which("mafft")
    if not mafft:
        raise FileNotFoundError("mafft")
    # This is a research-only override. The CLI provenance alone would
    # misleadingly describe it as ordinary FAMSA. Store actual commands.
    plan = dict(policy=POLICY, maximum=LIMIT, source=digest(Path(__file__)),
                programs={str(p): digest(Path(p)) for p in (aligner, mafft)})
    with (out/"policy.json").open("x") as handle:
        json.dump(plan, handle, indent=2)
    lock = Lock()
    seen = set()
    with (out/"commands.jsonl").open("x") as log:
        def dispatch(tool, path):
            if tool != aligner:
                raise ValueError("Changed executable")
            command, residues, longest = select(path, tool, mafft)
            with lock:
                if path in seen:
                    raise ValueError("Repeated alignment")
                seen.add(path)
                print(json.dumps(dict(path=str(path), residues=residues, longest=longest,
                                      command=command)), file=log, flush=True)
            return command

        with patch.object(phy, "_aligner_command", dispatch):
            yield
    results = json.loads((out/"orthohmm_phylogeny/reconciliation_summary.json").read_text())
    if len(seen) != results["reconciled_families"] + results["species_tree_families"]:
        raise ValueError("Missing fresh alignments")
