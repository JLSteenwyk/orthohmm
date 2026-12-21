"""Compose an illustrated introduction with the verified OrthoBench example.

Use the figure_style_review_20261201 directory on PYTHONPATH.
"""
from pathlib import Path
import argparse

import matplotlib.pyplot as plt
from matplotlib.patches import Circle

from figure_style import HMM, INK, LIGHT, NEUTRAL, configure
import illustrated_workflow as workflow

TOP = 150
HEIGHT = TOP + 396
CAPTION = "A, Three challenges in orthology inference. (i) Loss of different copies leaves two paralogs. Capped dashed branches indicate gene loss. (ii) Duplication after speciation leaves two orthologs of Y1 in species X. (iii) All four genes belong to one orthogroup. Splitting it into two clusters (red dashed line) preserves X1 with Z1 and Y1 with W1 but misses the four pairs between clusters. Letters denote species and numbers distinguish copies. B, Both modes use hidden Markov models (HMMs). The phylogenetic mode expands candidate families and reconciles trees. C, Protein lengths in one sequence-based group. D, Reconciliation separates two ortholog pairs. The example is outside the 70 scored OrthoBench groups. Trees and species drawings are schematic."
ALT = ("Losses of Y1 and X2 leave X1 and Y2 as paralogs. After a later duplication, "
       "X1 and X2 are both orthologous to Y1. A four-species tree has six ortholog pairs. "
       "Separate trees retain only X1 with Z1 and Y1 with W1. "
       "Both OrthoHMM2 modes search and recruit sequences. In Family0022538, one "
       "four-protein group becomes two ortholog pairs, C1 with E1 and C2 with E2, "
       "after reconciliation. Blue blocks mark aligned residues.")


def challenges(ax):
    def label(x, y, text, bold=False, color=INK, size=9):
        ax.text(x, y, text, va="center", ha="center", fontsize=size, color=color,
                weight="bold" if bold else "normal", zorder=5)

    def fork(x, upper, lower, end, event, lost=()):
        mid = (upper + lower) / 2
        for y in (upper, lower):
            ax.plot([x, x, end], [mid, y, y], lw=1.15,
                    color=NEUTRAL if y in lost else INK,
                    ls="--" if y in lost else "-", zorder=1)
        dup = event == "D"
        ax.add_patch(Circle((x, mid), 6.5, fc=HMM if dup else "white", ec=HMM, lw=1))
        label(x, mid, event, True, "white" if dup else HMM, 8.5)

    def tip(x, y, gene, lost=False):
        if lost:
            ax.plot([x, x], [y - 4, y + 4], color=NEUTRAL, lw=1.8)
        else:
            ax.add_patch(Circle((x, y), 3.6, fc=HMM, ec="none"))
        label(x + 15, y, gene, not lost, NEUTRAL if lost else INK)

    ax.plot([432, 450], [10, 10], color=NEUTRAL, ls="--", lw=1.15)
    ax.plot([450, 450], [6, 14], color=NEUTRAL, lw=1.8)
    label(475, 10, "Gene loss", color=NEUTRAL, size=8.5)

    for x in (137, 287):
        ax.plot([x, x], [28, 136], color=LIGHT, lw=.6)
    for x, title, result in (
        (69, "i   Hidden paralogy", "X1 and Y2 are paralogs"),
        (212, "ii   One-to-many orthology", "X1 and X2 are orthologs of Y1"),
        (393, "iii   Orthogroup fragmentation", "4 of 6 ortholog pairs missed"),
    ):
        label(x, 33, title, True, size=10)
        label(x, 131, result, size=8.6)

    fork(18, 61, 101, 54, "D")
    fork(54, 52, 70, 94, "S", lost=(70,))
    fork(54, 92, 110, 94, "S", lost=(92,))
    for y, gene in zip((52, 70, 92, 110), ("X1", "Y1", "X2", "Y2")):
        tip(94, y, gene, lost=y in (70, 92))

    fork(161, 64, 108, 198, "S")
    fork(198, 52, 76, 241, "D")
    ax.plot([198, 241], [108, 108], color=INK, lw=1.15)
    for y, gene in zip((52, 76, 108), ("X1", "X2", "Y1")):
        tip(241, y, gene)

    # Keep tip order fixed so only the missing ancestral connection changes.
    label(336, 49, "True gene tree", size=8.5)
    label(452, 49, "Two clusters", size=8.5)
    fork(302, 69, 107, 326, "S")
    for x in (326, 430):
        fork(x, 61, 77, x + 22, "S")
        fork(x, 99, 115, x + 22, "S")
        for y, gene in zip((61, 77, 99, 115), ("X1", "Z1", "Y1", "W1")):
            tip(x + 22, y, gene)
    ax.annotate("", xy=(412, 88), xytext=(378, 88),
                arrowprops=dict(arrowstyle="-|>", lw=1.3, color=INK))
    label(395, 77, "Split", color=NEUTRAL, size=8.5)
    ax.plot([421, 486], [88, 88], lw=1.4, ls="--", color="#B2342B")
    ax.plot([4, 496], [144, 144], color=LIGHT, lw=.6)


def draw(out):
    configure()
    fig = plt.figure(figsize=(500 / 72, HEIGHT / 72))

    def heading(fig, x, top, letter, title):
        for pos, text, size in [(x, letter, 12), (x + 18, title, 10.7)]:
            fig.text(pos / 500, 1 - top / HEIGHT, text, fontsize=size,
                     va="center", weight="bold")

    def shifted(fig, x, top, letter, title):
        heading(fig, x, top + TOP, dict(A="B", B="C", C="D")[letter], title)

    workflow.draw(fig, shifted)
    fig.axes[0].set_position([0, 0, 1, 396 / HEIGHT])
    top = fig.add_axes([0, 396 / HEIGHT, 1, TOP / HEIGHT], xlim=(0, 500), ylim=(TOP, 0))
    top.set_axis_off()
    heading(fig, 4, 10, "A", "Challenges in orthology inference")
    top.text(417, 10, "D: duplication     S: speciation",
             va="center", ha="right", fontsize=8.5, color=NEUTRAL)
    challenges(top)
    out.mkdir(parents=True, exist_ok=True)
    for ext, key in (("pdf", "Subject"), ("svg", "Description"), ("png", "Description")):
        fig.savefig(out / f"fig1_workflow.{ext}", dpi=450, metadata={key: ALT})
    for kind, text in (("alt", ALT), ("caption", CAPTION)):
        (out / f"fig1_workflow.{kind}.txt").write_text(text + "\n", encoding="utf-8")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    draw(parser.parse_args().output)
