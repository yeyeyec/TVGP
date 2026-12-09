# Figure 2 (Section 4.3): RMSE, CRPS, fitting time and prediction time of GP, Vecchia GP, treed GP
# and TVGP, as means and standard deviations over ten datasets per training size. Input:
# ablation_paired_metrics.csv, the pointwise scores of experiments/run.R (extract_figure2.py).
#   python3 figures/figure2.py [input_dir] [output_dir]
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, NullFormatter
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
src = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "data" / "figure2"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "figures"

BLUE, GREY = "#0072B2", "#4D4D4D"
NAMES = ["GP", "Vecchia GP", "Treed GP", "TVGP"]
CODING = [(GREY, "s", "-"), (GREY, "s", "--"), (BLUE, "o", "-"), (BLUE, "o", "--")]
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

z = pd.read_csv(src / "ablation_paired_metrics.csv")
assert z.groupby(["n_train", "Method"]).size().eq(10).all()
z["Fit_min"] = z["Fit_s"] / 60
z["Pred_min"] = z["Pred_s"] / 60
keys = ["RMSE", "CRPS", "Fit_min", "Pred_min"]
fig, axes = plt.subplots(2, 2, figsize=(5.25, 4.45), squeeze=False)
fig.subplots_adjust(left=.13, right=.975, bottom=.15, top=.95, wspace=.40, hspace=.56)
for i, (ax, key) in enumerate(zip(axes.flat, keys)):
    ax.text(-.17, 1.065, f"({chr(97+i)})", transform=ax.transAxes, fontsize=9)
    ax.tick_params(width=.6, length=3, pad=2)
    ax.yaxis.set_major_locator(MaxNLocator(4))
    for name, (colour, marker, style) in zip(NAMES, CODING):
        q = z[z.Method.eq(name)].groupby("n_train")[key].agg(["mean", "std"])
        ax.plot(q.index, q["mean"], color=colour, marker=marker, ls=style,
                markerfacecolor=colour if style == "-" else "white", label=name)
        ax.errorbar(q.index, q["mean"], yerr=q["std"], color=colour, ls="none", capsize=2, lw=.5)
    ax.set_xscale("log")
    ax.set_xticks([500, 1000, 2000, 10000], ["500", "1,000", "2,000", "10,000"])
    ax.set_xlabel("Training observations")
    ax.set_ylabel({"Fit_min": "Fitting time (min)", "Pred_min": "Prediction time (min)"}.get(key, key))
    if key.endswith("_min"):
        ax.set_yscale("log")
        ticks = [.01, .1, 1, 10] if key == "Fit_min" else [.003, .01, .03, .1]
        ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
        ax.yaxis.set_minor_formatter(NullFormatter())
handles, labels = axes.flat[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(.53, .005))
out.mkdir(parents=True, exist_ok=True)
fig.savefig(out / "figure2.pdf", metadata={"CreationDate": None})
print(out / "figure2.pdf")
