"""R179. Balanced order for the fresh recovery measurements. No jobs submitted here."""
from common import HERE, PIN, digest
from report import table

SIZES = ("ob4", "ob8", "ob")
ARMS = ("control", "candidate")


def design():
    sha = PIN["production_candidate"]["freeze_sha256"]
    if sha != digest(HERE / "R138_frozen.json"):
        raise ValueError("Candidate was not frozen")
    rows = []
    for block, letter in enumerate("ABC"):
        pos = 0
        for i in range(3):
            s = (i + block) % 3
            modes = ("seq","phy") if (s + block) % 2 == 0 else ("phy","seq")
            for mode in modes:
                order = ARMS if (s + block + int(mode == "phy")) % 2 == 0 else ARMS[::-1]
                for arm in order:
                    pos += 1
                    label = f"R179{letter}{pos:02d}"
                    dataset = SIZES[s]
                    selected = arm == "candidate"
                    rows.append(dict(block=letter, position=pos, label=label, dataset=dataset,
                        size=4*(s+1), mode=mode, arm=arm, optional_control=(block != 0 and not selected),
                        run=f"{label}-{dataset}-{mode}", cores=32, memory_gib=128,
                        build="frozen01" if selected else "head35/new",
                        revision=PIN["production_candidate"]["sha"] if selected else PIN["app"],
                        freeze=sha if selected else PIN["panel_sha256"]))
    return rows


if __name__ == "__main__":
    table(HERE / "R179_plan.tsv", design())
