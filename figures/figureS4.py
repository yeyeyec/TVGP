#!/usr/bin/env python3
"""Figure S.4: coverage of TVGP 95% latent intervals by pressure-deficit and landfall-longitude
quintile for the storm-surge fits of Table 3 (regions.csv from figures/extract_figureS4.R, which
summarizes predictions.rds of `Rscript experiments/run.R <storm_n10000|storm_full> tvgp <rep>`).
    python3 figures/figureS4.py [data_dir (figures/data/figureS4)] [out_dir (results/figures)]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "data" / "figureS4"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

BLUE, GREY = "#0072B2", "#4D4D4D"
COHORTS = ["storm_n10000", "storm_full"]
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.labelsize": 8.3, "axes.titlesize": 9,
    "xtick.labelsize": 7.4, "ytick.labelsize": 7.4,
    "legend.fontsize": 7.5, "axes.linewidth": .6,
    "lines.linewidth": .8, "lines.markersize": 3,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelweight": "normal", "font.weight": "normal",
    "savefig.bbox": None, "figure.facecolor": "white",
})
regions = pd.read_csv(DATA / "regions.csv")

# Rows: 10,000 and 50,649 training runs; columns: pressure deficit and landfall longitude.
# Gray lines are replications, blue lines their means.
fig, axes = plt.subplots(2, 2, figsize=(5.25, 4.1), squeeze=False)
fig.subplots_adjust(left=.135, right=.975, bottom=.10, top=.945, wspace=.42, hspace=.58)
for i, ax in enumerate(axes.flat):
    ax.text(-.18, 1.07, f"({chr(97 + i)})", transform=ax.transAxes, fontsize=9)
    ax.tick_params(width=.6, length=3, pad=2)
for row, experiment in zip(axes, COHORTS):
    for ax, variable, xlabel in zip(row, ["pressure", "longitude"],
                                    ["Pressure-deficit quintile", "Landfall-longitude quintile"]):
        q = regions[(regions.experiment == experiment) & (regions.variable == variable)]
        for _, z in q.groupby("rep"):
            ax.plot(z.bin, z.coverage, color=GREY, alpha=.3, lw=.55)
        means = q.groupby("bin").coverage.mean()
        ax.plot(means.index, means.values, color=BLUE, marker="o", markersize=2.5)
        ax.axhline(.95, color=".6", ls="--", lw=.6)
        ax.set(xlabel=xlabel, ylabel="Coverage", ylim=(.70, 1.02),
               xticks=[1, 2, 3, 4, 5], yticks=[.7, .8, .9, 1])
fig.savefig(OUT / "figureS4.pdf")
plt.close(fig)
print(OUT / "figureS4.pdf")
