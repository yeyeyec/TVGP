"""Figure 1 (Section 4.2): RMSE and CRPS versus fitting time of the SMC runs and RJ-MCMC chains.
Input: trajectory_checkpoints.csv, checkpoint scores from the metrics.csv files written by
`Rscript sampler_comparison/run.R evaluate <sim1|ns10_axis> <run> <smc|rjmcmc>` (extract_figure1.R).
Usage: python3 figures/figure1.py [input_dir] [output_dir]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, MaxNLocator, NullFormatter, ScalarFormatter
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
INPUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "data" / "figure1"
OUTPUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "figures"
BLUE, GREY = "#0072B2", "#4D4D4D"
TITLES = {"sim1": "Two-dimensional,\nfirst 3 minutes", "ns10_axis": "10-dimensional"}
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
    z = pd.read_csv(INPUT / "trajectory_checkpoints.csv")
    fig, axes = canvas(2, 2, 4.55)
    for row, e in enumerate(["sim1", "ns10_axis"]):
        for col, k in enumerate(["RMSE", "CRPS"]):
            a = axes[row, col]
            # SMC: population after each stage; RJ-MCMC: cumulative estimate from initialization.
            for (method, rep), q in z[(z.experiment == e) & z.estimator.isin(["running", "population"])].groupby(["method", "rep"]):
                q = q.sort_values(["fit_wall_s", "step"]); c = BLUE if method == "smc" else GREY
                a.plot(q.fit_wall_s/60, q[k], color=c, ls="-" if method == "smc" else "--", lw=.65, alpha=.65)
                if method == "smc": a.plot(q.fit_wall_s.iloc[-1]/60, q[k].iloc[-1], "o", ms=3, color=c)
            p = z[(z.experiment == e) & (z.method == "rjmcmc") & (z.estimator == "post_burn")]
            p = p[p.step == 50000]
            assert len(p) == 10, (e, len(p))
            a.scatter(p.fit_wall_s/60, p[k], marker="D", s=18, edgecolors=GREY, facecolors="white", linewidths=.7, zorder=4)
            a.set_xlabel("Elapsed fitting time (min)"); a.set_ylabel(k)
            if e == "sim1": a.set_xlim(0, 3)
            a.set_yscale("log")
            a.yaxis.set_major_formatter(ScalarFormatter())
            a.yaxis.set_minor_formatter(NullFormatter())
            a.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 3, 5, 7)))
            a.text(.98, .98, TITLES[e], transform=a.transAxes, ha="right", va="top", fontsize=7.5)
    handles = [Line2D([0], [0], color=BLUE, label="SMC population"),
               Line2D([0], [0], color=GREY, ls="--", label="RJ-MCMC cumulative"),
               Line2D([0], [0], color=GREY, marker="D", mfc="white", ls="", label="RJ-MCMC post-burn-in")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=7, bbox_to_anchor=(.53, .005))
    fig.subplots_adjust(bottom=.15)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    path = OUTPUT / "figure1.pdf"
    fig.savefig(path)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    main()
