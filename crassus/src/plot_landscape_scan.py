"""
Works against latitude, from results/landscape_scan.json.

One panel per barrier effect. Latitude runs up the page, north at the top, so
the figure reads like the map. The base case is the one coloured line; the
sensitivity variants are grey and unlabelled, because the question they answer
is whether the base case's shape survives them, not which is which. The table
in landscape_scan.md names them.
"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg  # noqa: E402

SURFACE = "#fcfcfb"
TEXT = "#0b0b0b"
TEXT_2 = "#52514e"
GRID = "#e4e3de"
BASE_COLOUR = "#2a78d6"
VARIANT_COLOUR = "#b5b4ad"
SHADE = "#efeee9"
EDGE_10M = 38.62
EFFECTS = ("10.0", "20.0")


def main():
    with open(os.path.join(cfg.RESULTS_DIR, "landscape_scan.json"),
              encoding="utf-8") as fh:
        d = json.load(fh)
    variants = d["variants"]
    fig, axes = plt.subplots(1, len(EFFECTS), figsize=(9, 7), sharey=True,
                             facecolor=SURFACE)
    for ax, eff in zip(axes, EFFECTS):
        ax.set_facecolor(SURFACE)
        ax.axhspan(38.38, EDGE_10M, color=SHADE, zorder=0, lw=0)
        for name, rows in variants.items():
            if name == "base":
                continue
            ax.plot([r["works_km"][eff] for r in rows], [r["lat"] for r in rows],
                    color=VARIANT_COLOUR, lw=1, zorder=1)
        base = variants["base"]
        ax.plot([r["works_km"][eff] for r in base], [r["lat"] for r in base],
                color=BASE_COLOUR, lw=2, zorder=3)
        ax.set_title(f"barrier effect {float(eff):g} km-equivalent",
                     color=TEXT, fontsize=11, loc="left")
        ax.set_xlabel("artificial works needed on the line (km)", color=TEXT_2)
        ax.set_xlim(left=0)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.tick_params(colors=TEXT_2, labelsize=9)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(GRID)
    axes[0].set_ylabel("line of constant northing, latitude at 16.35 E",
                       color=TEXT_2)
    axes[0].set_ylim(38.38, 39.12)
    axes[0].text(0.02, (38.38 + EDGE_10M) / 2,
                 "south of the 10 m model:\n50 m elevation only",
                 transform=axes[0].get_yaxis_transform(), color=TEXT_2,
                 fontsize=8, va="center")
    axes[-1].plot([], [], color=BASE_COLOUR, lw=2, label="base case")
    axes[-1].plot([], [], color=VARIANT_COLOUR, lw=1,
                  label="sensitivity variants (8)")
    axes[-1].legend(frameon=False, fontsize=9, labelcolor=TEXT_2,
                    loc="upper right")
    fig.suptitle("Where a straight barrier needs least artificial work",
                 color=TEXT, fontsize=13, x=0.06, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out = os.path.join(cfg.RESULTS_DIR, "landscape_scan_works.png")
    fig.savefig(out, dpi=150, facecolor=SURFACE)
    print(f"  wrote {out}")


if __name__ == "__main__":
    main()
