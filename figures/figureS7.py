# Figure S.7 (Supplement C.10): conditioning sets of the global Vecchia GP and TVGP near the splits of
# the highest-weight tree, for dataset 1 of the two-dimensional (n = 2,000) and smooth examples. Input:
# the experiments/boundary.R output folders ablation_n2000/ and smooth2d/ (points.csv, figure_rep001/).
#   python3 figures/figureS7.py [input_dir] [output_dir]
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
src = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "data" / "figureS7"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "figures"
REP = 1  # dataset shown

BLUE, GREY, LIGHT = "#0072B2", "#4D4D4D", "#C8C8C8"
VERMILION, GREEN = "#D55E00", "#009E73"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.labelsize": 8.3, "axes.titlesize": 8.5,
    "xtick.labelsize": 7.4, "ytick.labelsize": 7.4,
    "legend.fontsize": 7.5, "axes.linewidth": .6,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": None, "figure.facecolor": "white",
    "axes.unicode_minus": False,  # hyphen minus signs, as in the published figure
})


def load(folder, rep):
    fig = folder / f"figure_rep{rep:03d}"
    pts = pd.read_csv(folder / "points.csv")
    return (pd.read_csv(fig / "train.csv").set_index("i"), pd.read_csv(fig / "nodes.csv"),
            pd.read_csv(fig / "test_neighbors.csv"), pts[pts.rep == rep].set_index("k"))


def draw_splits(ax, nodes, T, lw=.9):
    for _, z in nodes[~nodes.leaf].iterrows():
        if z.split_dim == 1:
            ax.plot([T(z.split_val)] * 2, [T(z.lower2), T(z.upper2)], color="black", lw=lw, zorder=3)
        else:
            ax.plot([T(z.lower1), T(z.upper1)], [T(z.split_val)] * 2, color="black", lw=lw, zorder=3)


def draw_jumps(ax, T):
    ax.axvline(T(.30), color=VERMILION, ls=(0, (3, 2)), lw=.9, zorder=3.5)
    ax.axhline(T(.65), color=VERMILION, ls=(0, (3, 2)), lw=.9, zorder=3.5)


# Example, boundary.R output folder, test input k shown in the zoomed panels, input range, discontinuities.
rows = [("Two-dimensional example", src / "ablation_n2000", 1364, (0., 1.), True),
        ("Smooth example", src / "smooth2d", 85, (-2., 5.), False)]
fig, axes = plt.subplots(2, 3, figsize=(6.3, 4.55))
fig.subplots_adjust(left=.075, right=.985, bottom=.17, top=.955, wspace=.30, hspace=.42)
for r, (title, folder, k, (lo, hi), abrupt) in enumerate(rows):
    train, nodes, nb, pts = load(folder, REP)
    T = lambda u, lo=lo, hi=hi: lo + (hi - lo) * np.asarray(u)
    x0, y0 = pts.loc[k, "x1"], pts.loc[k, "x2"]
    sets = {s: train.loc[nb[(nb.k == k) & (nb.set == s)].sort_values("rank").j] for s in ("global", "tree")}
    every = pd.concat(sets.values())
    half = 1.25 * max(abs(every.x1 - x0).max(), abs(every.x2 - y0).max())
    window = (x0 - half, x0 + half, y0 - half, y0 + half)

    ax = axes[r, 0]
    for g, colour, size in [("interior", LIGHT, 1.0), ("split", GREEN, 2.0), ("discontinuity", VERMILION, 2.0)]:
        s = pts[pts.group == g]
        ax.scatter(T(s.x1), T(s.x2), s=size, color=colour, lw=0, rasterized=True)
    draw_splits(ax, nodes, T)
    if abrupt:
        draw_jumps(ax, T)
    ax.add_patch(Rectangle((T(window[0]), T(window[2])), T(window[1]) - T(window[0]),
                           T(window[3]) - T(window[2]), fill=False, ec="black", lw=.6, zorder=4))
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
    ax.set_title(title, loc="left", x=.0)

    for c, s, colour, name in [(1, "global", GREY, "Global Vecchia GP"), (2, "tree", BLUE, "TVGP")]:
        ax = axes[r, c]
        inside = train[(train.x1 > window[0]) & (train.x1 < window[1]) &
                       (train.x2 > window[2]) & (train.x2 < window[3])]
        ax.scatter(T(inside.x1), T(inside.x2), s=2.5, color=LIGHT, lw=0, rasterized=True)
        P = sets[s]
        for x, y in zip(P.x1, P.x2):
            ax.plot(T([x0, x]), T([y0, y]), color=colour, lw=.35, alpha=.8, zorder=2)
        ax.scatter(T(P.x1), T(P.x2), s=6, color=colour, lw=0, zorder=4)
        ax.scatter(T(x0), T(y0), marker="*", s=45, color="black", lw=0, zorder=5)
        draw_splits(ax, nodes, T, lw=1.1)
        if abrupt:
            draw_jumps(ax, T)
        ax.set_xlim(T(window[0]), T(window[1])); ax.set_ylim(T(window[2]), T(window[3]))
        ax.set_aspect("equal")
        ax.set_title(name)
    for c in range(3):
        axes[r, c].set_xlabel("$x_1$", labelpad=1)
        axes[r, c].tick_params(width=.6, length=2.5, pad=1.5)
    axes[r, 0].set_ylabel("$x_2$", labelpad=1)

for i, ax in enumerate(axes.flat):
    ax.text(-.2 if i % 3 == 0 else -.16, 1.04, f"({chr(97 + i)})", transform=ax.transAxes, fontsize=9)
handles = [
    Line2D([], [], color="black", lw=.9, label="Tree split"),
    Line2D([], [], color=VERMILION, ls=(0, (3, 2)), lw=.9, label="True discontinuity"),
    Line2D([], [], marker="o", ls="none", ms=3, color=VERMILION, label="Near a discontinuity"),
    Line2D([], [], marker="o", ls="none", ms=3, color=GREEN, label="Near a split only"),
    Line2D([], [], marker="o", ls="none", ms=3, color=LIGHT, label="Other test input"),
    Line2D([], [], marker="*", ls="none", ms=6, color="black", label="Test input shown"),
    Line2D([], [], marker="o", ls="-", lw=.5, ms=3, color=GREY, label="Global Vecchia conditioning set"),
    Line2D([], [], marker="o", ls="-", lw=.5, ms=3, color=BLUE, label="TVGP conditioning set"),
]
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(.5, .0),
           handlelength=1.6, columnspacing=1.3, fontsize=7.2)
out.mkdir(parents=True, exist_ok=True)
fig.savefig(out / "figureS7.pdf", dpi=300, metadata={"CreationDate": None})
print(out / "figureS7.pdf")
