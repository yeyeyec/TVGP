"""Figure S.3 (Supplement C.6): ten tgp chains for each dataset of Section 4.2. Input: the traces
<example>/chain<NN>/trace.csv written by `Rscript sampler_comparison/official_tgp.R fit <example>
<chain>` (input_dir may be results/official_tgp), or trace.csv.gz with the columns used here.
Usage: python3 figures/figureS3.py [input_dir] [output_dir]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
INPUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "data" / "figureS3"
OUTPUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "figures"
BLUE = "#0072B2"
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


def canvas(rows=1, cols=2, height=2.55):
    fig, axes = plt.subplots(rows, cols, figsize=(5.25, height), squeeze=False)
    fig.subplots_adjust(left=.13, right=.975, bottom=.21 if rows == 1 else .105,
                        top=.90 if rows == 1 else .95, wspace=.40, hspace=.56)
    for i, ax in enumerate(axes.flat):
        # Panel letter just above the top-left corner of the axes, clear of the y tick labels.
        ax.annotate(f"({chr(97+i)})", (0, 1), xycoords="axes fraction", xytext=(0, 2.5),
                    textcoords="offset points", ha="left", va="bottom", fontsize=9)
        ax.tick_params(width=.6, length=3, pad=2)
        ax.yaxis.set_major_locator(MaxNLocator(4))
    return fig, axes


def main():
    fig, axes = canvas(2, 2, 4.15)
    fig.subplots_adjust(bottom=.11, wspace=.45)
    for col, e in enumerate(["sim1", "ns10_axis"]):
        for i in list(range(2, 11)) + [1]:          # chain 1 drawn last, on top
            d = INPUT / e / f"chain{i:02d}"
            q = pd.read_csv(d / "trace.csv" if (d / "trace.csv").exists() else d / "trace.csv.gz")
            assert len(q) == 30000 and q.iteration.iloc[0] == 20001 and q.iteration.iloc[-1] == 50000
            c = BLUE if i == 1 else str(.20 + .055 * i)
            for row, k in enumerate(["lpost", "leaves"]):
                axes[row, col].plot(q.iteration / 1000, q[k], color=c, lw=.4, alpha=.8,
                                    zorder=3 if i == 1 else 2)
        for row, label in enumerate(["Log posterior", "Leaves"]):
            a = axes[row, col]
            a.set_xlabel("Iteration (thousands)"); a.set_xlim(20, 50); a.set_ylabel(label)
            if row == 1:
                a.yaxis.set_major_locator(MaxNLocator(4, integer=True))
    OUTPUT.mkdir(parents=True, exist_ok=True)
    path = OUTPUT / "figureS3.pdf"
    fig.savefig(path)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
