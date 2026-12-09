# Figures 3 and 4 (Section 4.4): RMSE against total time and interval width against coverage in the
# two- and 10-dimensional examples, one open symbol per fit and filled symbols at the medians. Input:
# comparison_metrics.csv, the pointwise scores of experiments/run.R for sim1 and ns10_axis
# (extract_figures3_4.py).
#   python3 figures/figures3_4.py [input_dir] [output_dir]
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, NullLocator
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
src = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "data" / "figures3_4"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "figures"

BLUE, GREY = "#0072B2", "#4D4D4D"
METHODS = ["TVGP", "TGP", "DGP VEC", "SVecchia", "SPGP", "JGP", "SGV"]
MARKERS = dict(zip(METHODS, ["o", "s", "^", "D", "v", "P", "X"]))
H0, DELTA = 2.9, 0.1257  # height of the layout with a two-row legend, and of the legend row removed (in)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.labelsize": 8.3, "axes.titlesize": 9,
    "xtick.labelsize": 7.4, "ytick.labelsize": 7.4,
    "legend.fontsize": 7.5, "axes.linewidth": 0.6,
    "lines.linewidth": 0.8, "lines.markersize": 3,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelweight": "normal", "font.weight": "normal",
    "savefig.bbox": None, "figure.facecolor": "white",
})


def experiment_data(metrics, experiment):
    result = metrics[metrics.Experiment == experiment].copy()
    # The JGP fit to one two-dimensional dataset diverged (CRPS and width above 1); it is not shown.
    if experiment == "sim1":
        result = result[~((result.Method == "JGP") & ((result.CRPS > 1) | (result.MeanWidth > 1)))]
    return result


def draw(metrics, experiment, path):
    data = experiment_data(metrics, experiment)
    names = [m for m in METHODS if m in data.Method.unique()]
    H = H0 - DELTA
    frac = lambda inches: inches / H
    fig = plt.figure(figsize=(5.25, H))
    bottom, height = frac(0.27 * H0 - DELTA), frac(0.61 * H0)
    axes = [fig.add_axes([0.11, bottom, 0.365, height]), fig.add_axes([0.615, bottom, 0.365, height])]
    handles = {}
    for index, axis in enumerate(axes):
        fig.text(axis.get_position().x0, frac(0.91 * H0 - DELTA), f"({chr(97 + index)})", fontsize=9)
        axis.tick_params(width=0.6, length=3, pad=2)
        axis.yaxis.set_major_locator(MaxNLocator(4))
    for axis, (xm, ym) in zip(axes, [("Time_s", "RMSE"), ("Coverage", "MeanWidth")]):
        for method in names:
            subset = data[data.Method == method]
            color = BLUE if method == "TVGP" else GREY
            xv = subset[xm] / (60 if xm == "Time_s" else 1)
            axis.scatter(xv, subset[ym], s=10, marker=MARKERS[method], facecolors="none",
                         edgecolors=color, linewidths=0.65, alpha=1, zorder=3)
            mx = subset[xm].median() / (60 if xm == "Time_s" else 1)
            handles[method] = axis.scatter(mx, subset[ym].median(), s=27, marker=MARKERS[method],
                                           color=color, zorder=4)
        if xm == "Time_s":
            axis.set_xscale("log"); axis.xaxis.set_minor_locator(NullLocator())
            axis.set_xlabel("Total time (min)"); axis.set_ylabel("RMSE")
            obs = data[xm] / 60; axis.set_xlim(obs.min() / 1.35, obs.max() * 1.35)
        else:
            axis.axvline(0.95, ls="--", lw=0.6, color=".55")
            axis.set_xlabel("Coverage"); axis.set_ylabel("Interval width")
            axis.set_xlim(max(0, data[xm].min() - 0.045), min(1.02, data[xm].max() + 0.035))
        axis.margins(y=0.11)
    fig.legend([handles[m] for m in names], names, bbox_to_anchor=(0.5, frac(0.01 * H0)),
               loc="lower center", frameon=False, fontsize=7.4, handletextpad=0.3,
               columnspacing=1.25, labelspacing=0.25, ncol=len(names))
    fig.savefig(path, metadata={"CreationDate": None})
    plt.close(fig)
    print(path)


metrics = pd.read_csv(src / "comparison_metrics.csv")
out.mkdir(parents=True, exist_ok=True)
draw(metrics, "sim1", out / "figure3.pdf")
draw(metrics, "ns10_axis", out / "figure4.pdf")
