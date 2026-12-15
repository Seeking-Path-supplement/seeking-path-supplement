"""
How much dearer it is to cross each drawn line than at its cheapest crossing,
from the traces saved by compare_lines.py.

Longitude runs across the page, west on the left, so the three lines are
aligned on the ground: the Tyrrhenian opening on the left, the Serre in the
middle, the Ionian route on the right. A stretch below a dashed line needs
works for that barrier effect; the ground closes the rest. The best traverse
loops in the Serre, which shows as vertical strokes there; it is closed there
whatever the effect up to 40.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import compare_lines as cl  # noqa: E402
import config as cfg  # noqa: E402

SURFACE = "#fcfcfb"
TEXT = "#0b0b0b"
TEXT_2 = "#52514e"
GRID = "#e4e3de"
SERIES = (("line2", "line 2, as drawn", "#2a78d6"),
          ("sketch_plus_line2_east", "yellow sketch + eastern third of line 2",
           "#eb6834"),
          ("S06", "S06, the traverse with least works", "#1baf7a"))
EFFECTS = (10, 20, 40)
Y_MAX = 70.0


def main():
    tr = cl.load_traces()
    fig, ax = plt.subplots(figsize=(10, 5.2), facecolor=SURFACE)
    ax.set_facecolor(SURFACE)
    for e in EFFECTS:
        ax.axhline(e, color=TEXT_2, lw=0.8, ls=(0, (4, 3)), zorder=1)
        ax.text(16.575, e, f"E = {e}", color=TEXT_2, fontsize=8, va="center")
    for key, label, colour in SERIES:
        t = tr[key]
        ex = np.where(np.isfinite(t["excess"]), t["excess"], np.nan)
        ax.plot(t["lon"], np.minimum(ex, Y_MAX), color=colour, lw=2,
                label=label, zorder=3)
    for x, txt in ((16.20, "Tyrrhenian opening"), (16.40, "Serre"),
                   (16.52, "Ionian route")):
        ax.text(x, Y_MAX - 3, txt, color=TEXT_2, fontsize=9, ha="center")
    ax.set_xlim(16.04, 16.60)
    ax.set_ylim(0, Y_MAX)
    ax.set_xlabel("longitude (degrees east)", color=TEXT_2)
    ax.set_ylabel("dearer than the line's cheapest crossing\n"
                  "(km-equivalent, capped at 70)", color=TEXT_2)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.tick_params(colors=TEXT_2, labelsize=9)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.legend(frameon=False, fontsize=9, labelcolor=TEXT_2, loc="upper left",
              bbox_to_anchor=(0.0, 0.93))
    fig.suptitle("Where each drawn line needs works, and where the ground "
                 "closes it", color=TEXT, fontsize=13, x=0.07, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out = os.path.join(cfg.RESULTS_DIR, "figures", "line_comparison_profiles.png")
    fig.savefig(out, dpi=150, facecolor=SURFACE)
    print(f"  wrote {out}")


if __name__ == "__main__":
    main()
