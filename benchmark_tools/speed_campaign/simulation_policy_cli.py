"""Run the CLI with the same research-only alignment override as OrthoBench."""
from pathlib import Path
import sys


def options(name, kalign):
    if name == "fast_mafft":
        return dict(fast_mafft=True)
    if name == "retree_two":
        return dict(retree_two=True)
    if name == "kalign":
        return dict(alternative=("kalign", kalign))
    raise ValueError("Unrecognized policy")


def run():
    from alignment_screen import screen
    from orthohmm.orthohmm import main

    name, kalign = sys.argv[1:3]
    del sys.argv[1:3]
    if sys.argv[sys.argv.index("--aligner")+1] != "mafft":
        raise ValueError("Missing MAFFT base mode")
    with screen(False, Path(sys.argv[sys.argv.index("-o")+1]), "mafft", **options(name, kalign)):
        try:
            main()
        except SystemExit as exc:
            # --stop infer exits normally. Still require the alignment audit.
            if exc.code not in (0, None):
                raise


if __name__ == "__main__":
    run()
