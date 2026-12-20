"""Draw the NAR graphical abstract from the full-precision factorial cells."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt

from figure_style import HMM, INK, NEUTRAL, configure


def read_contrasts(source):
    with source.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    cells = {tuple(int(row[k]) for k in ("profile", "expansion", "reconciliation")): row
             for row in rows}
    if len(cells) != 8 or len(rows) != 8:
        raise ValueError("Expected one observation per factorial cell")
    for key, name in (("OB", "OrthoBench"), ("SwissTrees", "SwissTrees")):
        def score(expand, reconcile):
            return float(cells[1, expand, reconcile][key])

        yield name, [100 * (score(e, 1) - score(e, 0)) for e in (0, 1)]


def draw(source, output):
    configure()
    output.mkdir(exist_ok=True, parents=True)
    fig = plt.figure(figsize=(7.5, 3))
    fig.text(.5, .90, "OrthoHMM2 gains more from reconciliation after expansion",
             size=16, weight="bold", ha="center")
    ax = fig.add_axes([.21, .25, .75, .45])
    ax.set(xlim=(0, 17.5), ylim=(-.55, 1.55), xticks=[0, 5, 10, 15], yticks=[])
    ax.tick_params(labelsize=12)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.grid(axis="x", color="#d9d9d9", lw=.75)
    ax.set_axisbelow(True)
    ax.set_xlabel("Change in F1 with reconciliation (percentage points)", labelpad=7)
    for y, (name, points) in zip([1, 0], read_contrasts(source)):
        ax.text(-.55, y, name, ha="right", va="center", weight="bold", size=13)
        ax.plot(points, [y, y], color=NEUTRAL, lw=1.35, zorder=2)
        for i, (value, fill, label) in enumerate(zip(
            points, ["white", HMM], ["Original candidate families", "Expanded candidate families"]
        )):
            ax.plot(value, y, "o", ms=10, mec=HMM, mew=1.8, mfc=fill,
                    label=label if y else None, zorder=3)
            side = 1 if i else -1
            ax.annotate(f"+{value:.2f}", (value, y), xytext=(side * 10, 0),
                        textcoords="offset points", ha="left" if i else "right",
                        va="center", size=12, weight="bold", color=HMM if i else INK)
    fig.legend(loc="center", bbox_to_anchor=(.5, .773), ncol=2, frameon=False,
               fontsize=12, handlelength=1, columnspacing=2)
    for suffix in ("pdf", "png", "svg"):
        fig.savefig(output / f"graphical_abstract.{suffix}", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cells", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    draw(args.cells, args.output)
