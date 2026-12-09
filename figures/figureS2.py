"""Figure S.2 (Supplement C.6): RJ-MCMC chains of the 10-dimensional example after burn-in.
Inputs: partition_events.csv and rjmcmc_trace_points.csv, from the sampler_result.rds files of
`Rscript sampler_comparison/run.R fit ns10_axis <run> rjmcmc` (extract_figureS2.R).
Usage: python3 figures/figureS2.py [input_dir] [output_dir]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
INPUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "data" / "figureS2"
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
        ax.text(-.14 if cols == 1 else -.17, 1.02 if rows > 1 else 1.08,
                f"({chr(97+i)})", transform=ax.transAxes, fontsize=9)
        ax.tick_params(width=.6, length=3, pad=2)
        ax.yaxis.set_major_locator(MaxNLocator(4))
    return fig, axes


def main():
    # The trace points are the first and last retained states, every change of the sum of leaf
    # log marginal likelihoods, and the state before it, so lines through them give the trace.
    events = pd.read_csv(INPUT / "partition_events.csv")
    points = pd.read_csv(INPUT / "rjmcmc_trace_points.csv")
    e = "ns10_axis"
    fig, axes = canvas(2, 1, 4.05)
    fig.subplots_adjust(left=.145, right=.88, bottom=.12, hspace=.5)
    for i in range(1, 11):
        q = points[(points.experiment == e) & (points.rep == i)].sort_values("iteration")
        assert q.iteration.iloc[0] == 20001 and q.iteration.iloc[-1] == 50000
        c = BLUE if i == 1 else str(.20+.055*i)
        axes[0, 0].plot(q.iteration/1000, q.logML, lw=.65, color=c)
        transitions = events[(events.experiment == e) & (events.rep == i)].iteration
        axes[1, 0].vlines(transitions/1000, i-.3, i+.3, color=c, lw=.6)
        axes[1, 0].text(1.015, i, str(len(transitions)), transform=axes[1, 0].get_yaxis_transform(), va="center", fontsize=7.4)
    axes[0, 0].set_ylabel("Sum of leaf log\nmarginal likelihoods")
    axes[1, 0].set_ylabel("Chain"); axes[1, 0].set_yticks(range(1, 11)); axes[1, 0].set_ylim(10.7, .3)
    axes[1, 0].text(1.015, 1.06, "Changes", transform=axes[1, 0].transAxes, fontsize=7.4)
    for a in axes.flat: a.set_xlabel("Iteration (thousands)"); a.set_xlim(20, 50)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    path = OUTPUT / "figureS2.pdf"
    fig.savefig(path)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
