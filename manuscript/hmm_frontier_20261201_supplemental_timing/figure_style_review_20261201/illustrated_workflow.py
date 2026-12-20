"""Original vector drawings for the OrthoHMM2 overview and a retained family."""

import json
from pathlib import Path

from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, PathPatch, Rectangle
from matplotlib.path import Path as Curve
from matplotlib.transforms import Affine2D
import numpy as np

from figure_style import BLUE_LIGHT, GOLD, HMM, INK, LIGHT, NEUTRAL


EXAMPLE = Path(__file__).with_name("Family0022538.json")


def family():
    record = json.loads(EXAMPLE.read_text())
    tips = [record["proteins"][g] for pair in record["pairs"] for g in pair["proteins"]]
    if (
        record["family"] != EXAMPLE.stem
        or record["root_event"] != "duplication"
        or record["children"] != "speciations"
        or record["scored_reference_members"] != 0
        or [t["label"] for t in tips] != ["C1", "E1", "C2", "E2"]
    ):
        raise ValueError("Unexpected case or topology for the two-pair diagram")
    for tip in tips:
        spans = tip["aligned_intervals"]
        if (
            not all(0 <= a < b <= record["alignment_columns"] for a, b in spans)
            or any(b >= c for (_, b), (c, _) in zip(spans, spans[1:]))
            or sum(b - a for a, b in spans) != tip["length"]
        ):
            raise ValueError("Alignment mask does not account for the input protein")
    return record, tips


def _curve(ax, transform, vertices, color, width, fill="none", alpha=1):
    path = Curve(vertices, [Curve.MOVETO] + [Curve.CURVE4] * (len(vertices) - 1))
    ax.add_patch(
        PathPatch(
            path,
            transform=transform,
            facecolor=fill,
            edgecolor=color,
            lw=width,
            capstyle="round",
            joinstyle="round",
            alpha=alpha,
        )
    )


def _ciona(ax, x, y):
    # Local landmarks: attached base, large terminal oral siphon, shorter atrial siphon.
    trans = Affine2D().rotate_deg(9).translate(x, y) + ax.transData
    body = [
        (0, 35),
        (-16, 34),
        (-12, 29),
        (-12, 21),
        (-20, 9),
        (-16, -12),
        (-11, -18),
        (-9, -21),
        (-10, -30),
        (-12, -32),
        (-10, -36),
        (1, -36),
        (3, -32),
        (2, -29),
        (0, -23),
        (4, -20),
        (8, -18),
        (10, -26),
        (10, -27),
        (12, -29),
        (19, -27),
        (19, -24),
        (17, -20),
        (15, -14),
        (15, -8),
        (17, 4),
        (14, 17),
        (10, 22),
        (7, 29),
        (13, 36),
        (0, 35),
    ]
    _curve(ax, trans, body, HMM, 0.85, "white")
    _curve(ax, trans, body, "none", 0, BLUE_LIGHT, 0.14)
    _curve(
        ax,
        trans,
        [(-8, 31), (-3, 19), (-17, 16), (-10, 7), (1, 2), (-1, 22), (7, 16), (12, 14), (8, 0), (9, -4)],
        GOLD,
        2.3,
        alpha=0.74,
    )
    for z in range(-2, 3):
        _curve(
            ax,
            trans,
            [
                (z * 4, 29),
                (z * 5.3, 13),
                (z * 8, -5),
                (z * 4, -16),
                (z * 3, -20),
                (-4 + z * 2, -24),
                (-4 + z * 2, -31),
            ],
            HMM,
            0.72,
            alpha=0.67,
        )
    for z in range(-11, 17, 4):
        _curve(ax, trans, [(-12, z), (-6, z + 2), (5, z + 3), (11, z + 1)], HMM, 0.45, alpha=0.35)
    for cx, cy, w, angle in [(-4.5, -32, 15, 0), (14.5, -25.5, 9, 18)]:
        ax.add_patch(
            Ellipse(
                (cx, cy), w, 4.1, angle=angle, transform=trans, facecolor="white", edgecolor=HMM, lw=0.7
            )
        )
        ax.add_patch(
            Ellipse(
                (cx, cy), w - 2, 2.4, angle=angle, transform=trans, facecolor=HMM, edgecolor=GOLD, lw=0.8
            )
        )
    _curve(ax, trans, [(-16, 36), (-7, 33), (5, 37), (16, 33)], NEUTRAL, 0.75)


def _elegans(ax, x, y):
    # Sweep a tapering outline along a continuous, unsegmented body axis.
    t = np.linspace(0, 1, 251)
    phase = 2.22 * np.pi * t - 0.52
    centers = np.c_[x + 30 * np.sin(phase), y + 30 - 62 * t + 2.8 * np.sin(2 * phase)]
    tangent = np.gradient(centers, axis=0)
    normal = tangent[:, ::-1] * [-1, 1] / np.linalg.norm(tangent, axis=1)[:, None]
    radius = (3.8 * np.sin(np.pi * t) ** 0.29 * (1 - 0.83 * t**9))[:, None]
    sides = np.vstack((centers + radius * normal, (centers - radius * normal)[::-1]))
    ax.fill(*sides.T, color=BLUE_LIGHT, alpha=0.2, lw=0)
    ax.plot(*sides.T, color=HMM, lw=0.85)
    inner = centers + 0.23 * radius * normal
    ax.plot(*inner[24:218].T, color=GOLD, lw=1.65, alpha=0.8)
    ax.plot(*(centers - 0.5 * normal * radius)[18:223].T, color=HMM, lw=0.55, alpha=0.56)
    ax.plot(*centers[2:26].T, color=HMM, lw=0.85)
    for i in (12, 24):
        ax.add_patch(Circle(centers[i], 1.4, color=HMM, lw=0))


def _search(ax):
    for i, (width, offset) in enumerate(((48, 0), (39, 5), (53, 2), (45, -2))):
        y = 40 + i * 8
        ax.plot([15 + offset, 15 + offset + width], [y] * 2, lw=4.6, color=LIGHT, solid_capstyle="round")
        ax.plot([29 + offset, 39 + offset], [y] * 2, lw=4.6, color=HMM, solid_capstyle="butt")
    for x in (115, 139):
        for dy in (-14, 14):
            ax.plot([x, x + 12, x + 24], [52, 52 + dy, 52], color=NEUTRAL, lw=0.75)
            ax.add_patch(Circle((x + 12, 52 + dy), 3.2, fc="white", ec=HMM, lw=0.9, zorder=3))
    ax.plot([115, 163], [52, 52], color=HMM, lw=1)
    for x in (115, 139, 163):
        ax.add_patch(Circle((x, 52), 5, fc=HMM, ec="white", lw=0.6, zorder=3))

    points = [(214, 53), (224, 37), (238, 44), (224, 65), (245, 61), (260, 45)]
    for i, j in [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3), (2, 4), (3, 4), (2, 5), (4, 5)]:
        ax.plot(*zip(points[i], points[j]), lw=0.9, color=NEUTRAL)
    for i, pos in enumerate(points):
        ax.add_patch(Circle(pos, 4.4, ec=HMM, fc=HMM if i < 5 else "white", lw=1, zorder=3))
    for x1, x2 in [(77, 101), (175, 200)]:
        ax.add_patch(
            FancyArrowPatch((x1, 52), (x2, 52), arrowstyle="-|>", mutation_scale=9, lw=1, color=NEUTRAL)
        )
    for x, label in [(42, "Protein sequences"), (139, "HMM search"), (238, "Profile recruitment")]:
        ax.text(x, 85, label, ha="center", va="center", fontsize=9)
    ax.plot([271, 290], [52, 52], lw=1, color=NEUTRAL)
    for y, col, label, result in [
        (31, BLUE_LIGHT, "OrthoHMM2-Seq", "Report sequence-based groups"),
        (73, HMM, "OrthoHMM2-Phy", "Expand families and reconcile trees"),
    ]:
        ax.plot([290, 290], [52, y], color=NEUTRAL, lw=1)
        ax.add_patch(
            FancyArrowPatch((289, y), (313, y), arrowstyle="-|>", mutation_scale=9, lw=1, color=NEUTRAL)
        )
        ax.add_patch(Circle((322, y), 4.1, fc=col, ec=INK, lw=0.55))
        ax.text(332, y, label, fontsize=10, va="center", weight="bold")
        ax.text(332, y + 12, result, va="center", fontsize=8.6)


def draw(fig, heading):
    record, tips = family()
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 500), ylim=(396, 0))
    ax.set_axis_off()
    heading(fig, 4, 10, "A", "Shared homology search and two inference paths")
    _search(ax)
    for y in (105, 233):
        ax.plot([4, 496], [y, y], color=LIGHT, lw=0.6)

    heading(fig, 4, 122, "B", "OrthoHMM2-Seq: four proteins in one group")
    ax.text(495, 122, record["family"], color=NEUTRAL, ha="right", va="center", fontsize=9)
    _ciona(ax, 36, 180)
    _elegans(ax, 282, 179)
    for i, x in enumerate([71, 330]):
        ax.text(x, 153, tips[i]["taxon"], fontsize=10, style="italic", va="center")
        for j, tip in enumerate(tips[i::2]):
            y = 177 + 23 * j
            length = tip["length"]
            ax.text(x, y, tip["label"], va="center", fontsize=9, weight="bold")
            ax.add_patch(Rectangle((x + 18, y - 4), 0.224 * length, 8, fc=BLUE_LIGHT, lw=0))
            ax.text(x + 23 + 0.224 * length, y, f"{length} aa", va="center", fontsize=8.5)
    heading(fig, 4, 250, "C", "OrthoHMM2-Phy: an inferred duplication separates two ortholog pairs")
    width = record["alignment_columns"]
    for x, label in [
        (58, "Reconciled tree"),
        (266, f"Protein alignment ({width} columns)"),
        (461, "Root group"),
    ]:
        ax.text(x, 274, label, ha="center", va="center", fontsize=8.7, color=NEUTRAL)
    yy = (296, 316, 341, 361)
    for tip, y in zip(tips, yy, strict=True):
        ax.text(104, y, tip["label"], fontsize=9, weight="bold", va="center")
        ax.plot([132, 403], [y] * 2, color=LIGHT, lw=0.55, zorder=0)
        for a, b in tip["aligned_intervals"]:
            ax.add_patch(
                Rectangle((132 + a * 271 / width, y - 4), (b - a) * 271 / width, 8, fc=HMM, lw=0)
            )
    mid = (yy[0] + yy[-1]) / 2
    for i, (top, bottom) in enumerate([yy[:2], yy[2:]]):
        y = (top + bottom) / 2
        ax.plot([20, 20, 64], [mid, y, y], color=INK, lw=1)
        ax.plot([94, 64, 64, 94], [top, top, bottom, bottom], color=INK, lw=1)
        ax.plot([415, 421, 421, 415], [top - 5, top - 5, bottom + 5, bottom + 5], color=HMM, lw=1.3)
        ax.text(432, y, f"Pair {i + 1}", va="center", fontsize=9.3, weight="bold")
        ax.add_patch(Circle((64, y), 6, fc="white", ec=HMM, lw=1, zorder=3))
        ax.text(64, y, "S", color=HMM, fontsize=8.1, ha="center", va="center", weight="bold")
    ax.add_patch(Circle((20, mid), 6.3, fc=HMM, lw=0, zorder=3))
    ax.text(20, mid, "D", ha="center", va="center", color="white", fontsize=8.1, weight="bold")
    ax.text(4, 385, "D: duplication     S: speciation", fontsize=8.2, va="center", color=NEUTRAL)
    ax.text(
        267, 385, "Residues in blue, gaps in gray", ha="center", va="center", fontsize=8.2, color=NEUTRAL
    )
    return fig
