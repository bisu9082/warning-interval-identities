"""Shared figure style for the RESS manuscript.

Palette: Ku's warm muted earth-tone palette (standing instruction, 2026-04-13).
Four-category colours use the combination fixed by the 2026-12-05 measurement,
which substitutes dusty blue for sage green because sage is not separable from
amber or warm red under simulated colour vision deficiency. Redundant encoding
(line style, marker, hatch) is applied on top of colour in every categorical
panel, per the same note.

Widths are Elsevier standard: 90 mm single column, 140 mm 1.5 column,
190 mm double column.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator  # noqa: F401  (used by callers)

MM = 1.0 / 25.4
W1, W15, W2 = 90 * MM, 140 * MM, 190 * MM

# --- palette -------------------------------------------------------------
TEAL       = "#4AACB0"
WARM_RED   = "#C94F4A"
AMBER      = "#E8943A"
DUSTY_BLUE = "#5B8DB8"
DARK_TEAL  = "#2E7D7A"
SAGE       = "#7FAF6A"   # 2-colour contrast only, never in a 4-way set
GOLD       = "#F0C040"
ROSE       = "#B84040"
BROWN      = "#8B6347"   # 2-colour contrast only
CREAM      = "#F2DFC0"
GREY       = "#6E6E6E"

C_CAT4 = [TEAL, WARM_RED, AMBER, DUSTY_BLUE]
LS_CAT4 = ["-", (0, (5, 2)), (0, (1.5, 1.5)), (0, (6, 2, 1.5, 2))]
HATCH_CAT4 = ["", "///", "...", "xxx"]
MK_CAT4 = ["o", "^", "s", "D"]

# two representations, used throughout
C_TEMPORAL, C_STATIC = TEAL, WARM_RED
MK_TEMPORAL, MK_STATIC = "o", "^"


def setup():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": 9,
        "axes.labelsize": 10,
        "axes.titlesize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8.5,
        "legend.frameon": False,
        "axes.linewidth": 0.8,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "lines.linewidth": 1.7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def despine(ax):
    ax.spines[["top", "right"]].set_visible(False)


def panel_label(ax, s, x=-0.14, y=1.03):
    """Panel labels share one y coordinate across a figure (rule R-2)."""
    ax.text(x, y, f"({s})", transform=ax.transAxes,
            fontsize=12, fontweight="bold", va="bottom", ha="left")


def headroom(ax, lo, hi, top, ticks=None):
    """Reserve empty space above the data and keep ticks on the data range.

    Legends and annotations go into the reserved band rather than on top of the
    data (rule R-15).
    """
    ax.set_ylim(lo, top)
    if ticks is not None:
        ax.set_yticks(ticks)
    ax.spines["left"].set_bounds(lo, hi)


def save(fig, stem, outdir="figure_ress"):
    from pathlib import Path
    p = Path(outdir)
    p.mkdir(parents=True, exist_ok=True)
    fig.savefig(p / f"{stem}.pdf")
    fig.savefig(p / f"{stem}.png", dpi=400)
    plt.close(fig)
    return p / f"{stem}.png"
