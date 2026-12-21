"""Research-only command selection for fresh, uncached phylogeny screens."""
from contextlib import contextmanager, ExitStack
from pathlib import Path
import json
import shutil
from threading import Lock
from unittest.mock import patch

from orthohmm import phylogeny_pipeline as phy
from alignment_pilot import command as pilot_command, validate
from profile_cli import digest
from schedule_replay import lengths


LIMIT = 8192
POLICY = "unrefined_short_mafft_long_v1"
FAST_MAFFT = "mafft_retree1_maxiterate0_v1"
RETREE_TWO = "mafft_retree2_maxiterate2_v1"


def select(path, famsa, mafft):
    total, length = lengths(path)
    if length > LIMIT:
        return [mafft, "--thread", "1", "--auto", "--anysymbol", str(path)], total, length
    return [famsa, "-t", "1", "-refine_mode", "off", str(path), "STDOUT"], total, length


@contextmanager
def screen(enabled, out, aligner, *, fast_mafft=False, retree_two=False):
    if sum((enabled, fast_mafft, retree_two)) > 1:
        raise ValueError("Conflicting policies")
    custom_mafft = fast_mafft or retree_two
    if not enabled and not custom_mafft:
        yield
        return
    if enabled:
        if not Path(aligner).is_absolute() or Path(aligner).name != "famsa":
            raise ValueError("Expected absolute famsa path and active residue validation")
        if phy._alignment_mode(aligner) != "famsa_single_thread":
            raise ValueError("No validation for experimental aligner")
    elif aligner != "mafft":
        raise ValueError("Fast MAFFT requires --aligner mafft")
    mafft = shutil.which("mafft")
    if not mafft:
        raise FileNotFoundError("mafft")
    # This is a research-only override. The CLI provenance alone would
    # misleadingly describe it as the reference mode. Store actual commands.
    tools = (mafft,) if custom_mafft else (aligner, mafft)
    mafft_policy = RETREE_TWO if retree_two else FAST_MAFFT
    plan = dict(policy=mafft_policy if custom_mafft else POLICY,
                maximum=None if custom_mafft else LIMIT, source=digest(Path(__file__)),
                programs={str(p): digest(Path(p)) for p in tools})
    with (out/"policy.json").open("x") as handle:
        json.dump(plan, handle, indent=2)
    lock = Lock()
    seen = set()
    validated = set()
    original = phy._run_to_file

    def run_and_check(command, output_path, role):
        original(command, output_path, role)
        if command[0] == mafft:
            source = Path(command[-1])
            validate(phy._read_fasta(source), output_path)
            with lock:
                validated.add(source)

    with (out/"commands.jsonl").open("x") as log:
        def dispatch(tool, path):
            if tool != aligner:
                raise ValueError("Changed executable")
            if custom_mafft:
                method = "retree_two" if retree_two else "fast_mafft"
                command = pilot_command(method, {"mafft": mafft}, path)
                residues, longest = lengths(path)
            else:
                command, residues, longest = select(path, tool, mafft)
            with lock:
                if path in seen:
                    raise ValueError("Repeated alignment")
                seen.add(path)
                print(json.dumps(dict(path=str(path), residues=residues, longest=longest,
                                      command=command)), file=log, flush=True)
            return command

        with ExitStack() as stack:
            stack.enter_context(patch.object(phy, "_aligner_command", dispatch))
            if custom_mafft:
                stack.enter_context(patch.object(phy, "_run_to_file", run_and_check))
            yield
    if custom_mafft and validated != seen:
        raise ValueError("Missing alignment checks")
    results = json.loads((out/"orthohmm_phylogeny/reconciliation_summary.json").read_text())
    if len(seen) != results["reconciled_families"] + results["species_tree_families"]:
        raise ValueError("Missing fresh alignments")
