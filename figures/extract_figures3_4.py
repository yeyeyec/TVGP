# Input of Figures 3 and 4: pointwise scores from the metrics.csv files written by experiments/run.R
# for sim1 (tvgp, tgp, deepgp, scaled_vecchia, spgp, jumpgp) and ns10_axis (the same methods except
# spgp), in the columns read by figures3_4.py.
#   python3 figures/extract_figures3_4.py [results_dir] [output_dir]
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
results = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "figures" / "data" / "figures3_4"
LABELS = {"tvgp": "TVGP", "tgp": "TGP", "deepgp": "DGP VEC", "scaled_vecchia": "SVecchia",
          "spgp": "SPGP", "jumpgp": "JGP"}

frames = []
for experiment in ("sim1", "ns10_axis"):
    for method, label in LABELS.items():
        for f in sorted((results / experiment / method).glob("rep*/metrics.csv")):
            m = pd.read_csv(f)
            m = m[m.prediction_mode.eq("pointwise") & m.group.eq("all")]
            frames.append(pd.DataFrame({
                "Experiment": experiment, "Repetition": m.rep, "Method": label, "RMSE": m.RMSE,
                "CRPS": m.CRPS, "Coverage": m.Cover95, "MeanWidth": m.MeanCI95, "Time_s": m.Time_s}))
z = pd.concat(frames, ignore_index=True)
out.mkdir(parents=True, exist_ok=True)
z.to_csv(out / "comparison_metrics.csv", index=False)
print(z.groupby(["Experiment", "Method"]).size().to_string())
