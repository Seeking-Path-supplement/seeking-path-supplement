"""
Maps of the candidate cuts.
===========================

Two figures:

  fig1_regional.png   the whole Calabrian toe, every candidate cut, over
                      hillshade, showing how the solution moves as the asserted
                      containment area is raised
  fig2_profile.png    cost and sufficiency along a chosen cut, showing where
                      the terrain does the work and where it does not

Nothing here reads the hold-out register, so figures can be produced during
model development without breaking the seal.
"""

import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import config as cfg
from guard import assert_sealed


def hillshade(elev, res, azimuth=315.0, altitude=45.0, vert_exag=2.0):
    z = np.nan_to_num(elev, nan=0.0) * vert_exag
    dy, dx = np.gradient(z, res)
    slope = np.pi / 2.0 - np.arctan(np.hypot(dx, dy))
    aspect = np.arctan2(-dx, dy)
    az = np.radians(360.0 - azimuth + 90.0)
    alt = np.radians(altitude)
    sh = (np.sin(alt) * np.sin(slope)
          + np.cos(alt) * np.cos(slope) * np.cos(az - aspect))
    return np.clip(sh, 0, 1)


def load_runs(pattern="*"):
    runs = []
    for d in sorted(glob.glob(os.path.join(cfg.RESULTS_DIR, pattern))):
        s = os.path.join(d, "summary.json")
        c = os.path.join(d, "cut.npz")
        if os.path.exists(s) and os.path.exists(c):
            with open(s, encoding="utf-8") as fh:
                meta = json.load(fh)
            runs.append({"tag": os.path.basename(d), "meta": meta,
                         "cut": np.load(c)})
    return runs


def fig_regional(out_path, runs, terrain_npz):
    assert_sealed("figure production")
    t = np.load(terrain_npz, allow_pickle=False)
    elev = t["elev"]
    land = t["land"]
    res = float(t["res"])
    tr = t["transform"]
    e0, n0 = float(tr[2]), float(tr[5])
    h, w = elev.shape
    extent = [e0 / 1000, (e0 + w * res) / 1000,
              (n0 - h * res) / 1000, n0 / 1000]

    hs = hillshade(np.where(land, elev, np.nan), res)
    shaded = np.where(land, hs, np.nan)

    fig, ax = plt.subplots(figsize=(9.5, 10.5), dpi=150)
    ax.imshow(np.where(land, 1.0, 0.0), extent=extent, origin="upper",
              cmap="Blues_r", vmin=0, vmax=3, interpolation="nearest")
    ax.imshow(shaded, extent=extent, origin="upper", cmap="gray",
              vmin=0, vmax=1, alpha=0.9, interpolation="bilinear")

    colours = plt.cm.viridis(np.linspace(0.05, 0.9, max(len(runs), 1)))
    handles = []
    for (run, colour) in zip(runs, colours):
        cut = run["cut"]
        east = cut["east"] / 1000.0
        north = cut["north"] / 1000.0
        r = run["meta"]["result"]
        ax.plot(east, north, lw=2.0, color=colour, zorder=5)
        handles.append(Line2D([0], [0], color=colour, lw=2.4,
                              label=f"{run['tag']}  "
                                    f"L1 {r['L1_km']:.0f} km  "
                                    f"cost {r['cost']:,.0f}"))

    ax.set_xlabel("UTM 32N easting (km)")
    ax.set_ylabel("UTM 32N northing (km)")
    ax.set_title("Minimum-cost sea-to-sea cuts, Calabrian toe\n"
                 "surface B, terrain only, TINITALY 10 m aggregated to 50 m",
                 fontsize=11)
    ax.legend(handles=handles, loc="upper left", fontsize=7.5,
              framealpha=0.92)
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"  wrote {out_path}")


def fig_profile(out_path, run):
    assert_sealed("figure production")
    cut = run["cut"]
    east = cut["east"]
    north = cut["north"]
    suff = cut["sufficiency"]
    a = cut["A"]
    b = cut["B"]

    d = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(east),
                                                  np.diff(north)))]) / 1000.0

    fig, axes = plt.subplots(3, 1, figsize=(11, 7.5), dpi=150, sharex=True)

    axes[0].fill_between(d, 0, suff, color="#3b7dd8", alpha=0.35)
    axes[0].plot(d, suff, color="#1f4e9c", lw=1.2)
    axes[0].axhline(0.5, color="#999", lw=0.8, ls="--")
    axes[0].set_ylabel("sufficiency")
    axes[0].set_ylim(0, 1.02)
    axes[0].set_title(f"{run['tag']}: what the terrain already does, "
                      f"and what Rome still has to build", fontsize=11)

    axes[1].plot(d, np.where(np.isfinite(a), a, np.nan), color="#b3541e", lw=1.1)
    axes[1].axhline(cfg.A_IMPASSABLE, color="#b3541e", lw=0.8, ls=":")
    axes[1].axhline(cfg.A_FREE, color="#b3541e", lw=0.8, ls=":")
    axes[1].set_ylabel("A: attacker cost")

    gap = suff < 0.5
    axes[2].plot(d, b, color="#2d6a4f", lw=1.1)
    axes[2].fill_between(d, 0, b, where=gap, color="#d00000", alpha=0.5,
                         step="mid", label="artificial works required")
    axes[2].set_ylabel("B: defender cost / m")
    axes[2].set_xlabel("distance along the line, west to east (km)")
    axes[2].legend(loc="upper right", fontsize=8)

    for ax in axes:
        ax.grid(alpha=0.25, lw=0.5)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"  wrote {out_path}")


def fig_zoom(out_path, runs, terrain_npz, bbox_wgs84, title):
    """Zoomed map with the required-works segments marked.

    The red segments are the deliverable: they are where the natural chain
    fails and where an anthropogenic linear anomaly should be looked for.
    """
    from pyproj import Transformer
    from scipy import ndimage

    t = np.load(terrain_npz, allow_pickle=False)
    elev, land, res = t["elev"], t["land"], float(t["res"])
    tr = t["transform"]
    e0, n0 = float(tr[2]), float(tr[5])

    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    lo, la, hi, ha = bbox_wgs84
    xs, ys = tf.transform([lo, hi, lo, hi], [la, la, ha, ha])
    ex0, ex1 = min(xs), max(xs)
    ny0, ny1 = min(ys), max(ys)

    c0 = max(0, int((ex0 - e0) / res))
    c1 = min(elev.shape[1], int((ex1 - e0) / res))
    r0 = max(0, int((n0 - ny1) / res))
    r1 = min(elev.shape[0], int((n0 - ny0) / res))

    sub_e = np.where(land, elev, np.nan)[r0:r1, c0:c1]
    sub_l = land[r0:r1, c0:c1]
    extent = [(e0 + c0 * res) / 1000, (e0 + c1 * res) / 1000,
              (n0 - r1 * res) / 1000, (n0 - r0 * res) / 1000]

    fig, ax = plt.subplots(figsize=(12, 8), dpi=150)
    ax.imshow(np.where(sub_l, 1.0, 0.0), extent=extent, origin="upper",
              cmap="Blues_r", vmin=0, vmax=3, interpolation="nearest")
    ax.imshow(np.where(sub_l, hillshade(sub_e, res), np.nan), extent=extent,
              origin="upper", cmap="gray", vmin=0, vmax=1, alpha=0.9,
              interpolation="bilinear")

    palette = ["#1b6ca8", "#c1121f", "#3a5a40"]
    handles = []
    for run, colour in zip(runs, palette):
        cut = run["cut"]
        e = cut["east"] / 1000.0
        n = cut["north"] / 1000.0
        suff = cut["sufficiency"]
        ax.plot(e, n, lw=2.2, color=colour, zorder=5, alpha=0.95)

        gap = suff < 0.5
        lab, ng = ndimage.label(gap)
        for i in range(1, ng + 1):
            idx = np.flatnonzero(lab == i)
            if idx.size < 5:
                continue
            ax.plot(e[idx], n[idx], lw=6.0, color=colour, alpha=0.35,
                    zorder=4, solid_capstyle="round")
        r = run["meta"]["result"]
        handles.append(Line2D([0], [0], color=colour, lw=2.4,
                              label=f"{run['tag']}   L1 {r['L1_km']:.1f} km   "
                                    f"L2 {r['L2_km']:.1f} km"))

    handles.append(Line2D([0], [0], color="#666", lw=6, alpha=0.35,
                          label="required artificial works"))
    ax.set_xlabel("UTM 32N easting (km)")
    ax.set_ylabel("UTM 32N northing (km)")
    ax.set_title(title, fontsize=11)
    ax.legend(handles=handles, loc="lower left", fontsize=8, framealpha=0.93)
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"  wrote {out_path}")


def main():
    assert_sealed("figure production")
    figdir = os.path.join(cfg.RESULTS_DIR, "figures")
    os.makedirs(figdir, exist_ok=True)

    runs = load_runs("m1_*") + load_runs("m2_*")
    if not runs:
        print("  no runs found")
        return
    terr_npz = os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz")
    fig_regional(os.path.join(figdir, "fig1_regional.png"), runs, terr_npz)
    for run in runs:
        fig_profile(os.path.join(figdir, f"fig2_profile_{run['tag']}.png"), run)

    zoom = [r for r in runs
            if r["tag"] in ("m2_anchor38.83", "m2_unconstrained")]
    if zoom:
        fig_zoom(os.path.join(figdir, "fig3_isthmus.png"), zoom, terr_npz,
                 (16.05, 38.60, 16.75, 39.00),
                 "Catanzaro isthmus and the Angitola-Soverato neck\n"
                 "shaded segments are where the natural chain fails and works "
                 "are required")

    asp = [r for r in runs if r["tag"] == "m1_unconstrained"]
    if asp:
        fig_zoom(os.path.join(figdir, "fig4_aspromonte.png"), asp, terr_npz,
                 (15.65, 38.05, 16.30, 38.40),
                 "Aspromonte: cheapest line to build, dearest to hold")


if __name__ == "__main__":
    main()
