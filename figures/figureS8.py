# Figure S.8 (Supplement D.2): coverage and interval score of 95% latent intervals in the ablation of
# Section 4.3, as means and standard deviations over ten datasets per training size. Input:
# ablation_paired_metrics.csv, the pointwise scores of experiments/run.R (extract_figureS8.py).
#   python3 figures/figureS8.py [input_dir] [output_dir]
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, NullLocator
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
src = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "data" / "figureS8"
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
fig, axes = plt.subplots(1, 2, figsize=(5.25, 1.325))
fig.subplots_adjust(left=.105, right=.80, bottom=.28, top=.88, wspace=.45)
for i, (ax, key) in enumerate(zip(axes, ["Cover95", "IntervalScore95"])):
    ax.text(0, 1.03, f"({chr(97 + i)})", transform=ax.transAxes, fontsize=9, ha="left", va="baseline")
    ax.tick_params(width=.6, length=3, pad=2)
    ax.yaxis.set_major_locator(MaxNLocator(4))
    for name, (colour, marker, style) in zip(NAMES, CODING):
        q = z[z.Method.eq(name)].groupby("n_train")[key].agg(["mean", "std"])
        ax.plot(q.index, q["mean"], color=colour, marker=marker, ls=style,
                markerfacecolor=colour if style == "-" else "white", label=name)
        ax.errorbar(q.index, q["mean"], yerr=q["std"], color=colour, ls="none", capsize=2, lw=.5)
    ax.set_xscale("log")
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticks([500, 1000, 2000, 10000], ["0.5", "1", "2", "10"])
    ax.set_xlabel("Training size (thousands)", labelpad=1)
    ax.set_ylabel({"Cover95": "Coverage", "IntervalScore95": "Interval score"}[key])
    if key == "Cover95":
        ax.axhline(.95, ls="--", color=".55", lw=.6)
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="center left", ncol=1, frameon=False, bbox_to_anchor=(.80, .55), handlelength=2.4)
out.mkdir(parents=True, exist_ok=True)
fig.savefig(out / "figureS8.pdf", metadata={"CreationDate": None})
print(out / "figureS8.pdf")
