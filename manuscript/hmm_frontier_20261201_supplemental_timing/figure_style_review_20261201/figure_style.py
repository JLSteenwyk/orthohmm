"""Shared presentation settings for the frozen OrthoHMM2 figures."""

import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import font_manager
from pypubfigs import friendly_pal


HMM, _, GOLD = friendly_pal("contrast_three")
_, ORANGE_LIGHT, _, ORANGE_DARK, _, _, _ = friendly_pal("vibrant_seven")
_, GREEN, _, _, _, _, _, _, MAGENTA = friendly_pal("muted_nine")
BLUE_LIGHT = friendly_pal("wong_eight")[1]
BLACK = friendly_pal("wong_eight")[-1]
TEAL = friendly_pal("vibrant_seven")[4]
BROWN = friendly_pal("tableau_ten")[8]
INK = "#242424"
NEUTRAL = "#656565"
LIGHT = "#b6b6b6"
GRID = "#ebebeb"

SOFTWARE_NAMES = {
    "OH-S": "OrthoHMM2-Seq",
    "OH-P": "OrthoHMM2-Phy",
    "OF-F": "OrthoFinder-Phy",
    "OF-S": "OrthoFinder-Seq",
    "SP": "SonicParanoid",
    "PO": "ProteinOrtho",
    "FA": "FastOMA",
    "OM": "OrthoMCL",
    "BR": "Broccoli",
    "HI": "Hieranoid 2",
}

SOFTWARE_COLORS = {
    "OH-S": BLUE_LIGHT,
    "OH-P": HMM,
    "OF-F": ORANGE_DARK,
    "OF-S": ORANGE_LIGHT,
    "SP": GREEN,
    "PO": MAGENTA,
    "FA": BLACK,
    "OM": GOLD,
    "BR": TEAL,
    "HI": BROWN,
}


def configure():
    font_dir = os.environ.get("ORTHOHMM_ARIAL_DIR")
    if font_dir:
        for path in sorted(Path(font_dir).iterdir()):
            if path.suffix.lower() == ".ttf":
                font_manager.fontManager.addfont(path)
    for weight in ("normal", "bold"):
        font_manager.findfont(font_manager.FontProperties(family="Arial", weight=weight),
                              fallback_to_default=False)
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 12, "axes.titlesize": 14,
        "axes.titleweight": "bold", "axes.labelsize": 12,
        "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7,
        "axes.edgecolor": NEUTRAL, "text.color": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "xtick.major.size": 3,
        "ytick.major.size": 3, "pdf.fonttype": 42, "ps.fonttype": 42,
        "svg.fonttype": "none", "savefig.facecolor": "white", "figure.facecolor": "white",
        "axes.unicode_minus": False,
    })


def method_color(short):
    return SOFTWARE_COLORS[short]


def style(ax, grid_axis="y"):
    ax.grid(axis=grid_axis, color=GRID, linewidth=.65)
    ax.set_axisbelow(True)
