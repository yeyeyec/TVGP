# Input of Figure S.8: pointwise coverage and interval scores from the metrics.csv files of
# experiments/run.R for the four arms of ablation_n500, ablation_n1000 and ablation_n2000 and for
# sim1 tvgp and global_vecchia (n = 10,000), keeping at each size the replications of every arm.
#   python3 figures/extract_figureS8.py [results_dir] [output_dir]
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
results = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "figures" / "data" / "figureS8"
LABELS = {"global_dense": "GP", "global_vecchia": "Vecchia GP", "treed_dense": "Treed GP", "tvgp": "TVGP"}
RUNS = [(f"ablation_n{n}", method) for n in (500, 1000, 2000) for method in LABELS]
RUNS += [("sim1", "global_vecchia"), ("sim1", "tvgp")]

frames = []
for experiment, method in RUNS:
    for f in sorted((results / experiment / method).glob("rep*/metrics.csv")):
        m = pd.read_csv(f)
        frames.append(m[m.prediction_mode.eq("pointwise") & m.group.eq("all")])
z = pd.concat(frames, ignore_index=True)
z["Method"] = z.method.map(LABELS)
parts = []
for _, part in z.groupby("n_train"):
    common = set.intersection(*(set(q.rep) for _, q in part.groupby("method")))
    parts.append(part[part.rep.isin(common)])
z = pd.concat(parts, ignore_index=True)
out.mkdir(parents=True, exist_ok=True)
z[["n_train", "Method", "rep", "Cover95", "IntervalScore95"]].to_csv(
    out / "ablation_paired_metrics.csv", index=False)
print(z.groupby(["n_train", "Method"]).size().to_string())
