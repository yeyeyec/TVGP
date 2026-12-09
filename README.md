# TVGP: Bayesian treed Vecchia Gaussian process emulation via sequential Monte Carlo

Code for C. Ye and P. Ma, *Bayesian Treed Vecchia Gaussian Process Emulation via Sequential
Monte Carlo* (submitted to *Bayesian Analysis*).

TVGP partitions the input space with a Bayesian CART prior and fits a Gaussian process with a
Vecchia likelihood in each region. Leaf means and variances are integrated analytically under a
normal–inverse-gamma prior, covariance parameters by a Laplace approximation with analytic
derivatives, and trees are sampled by sequential Monte Carlo with a one-step lookahead proposal.

## Layout

```
tvgp/                  the method
  tvgp_smc.R           leaf model, Laplace approximation, SMC sampler, prediction
  tvgp_core.cpp        Vecchia likelihood with analytic gradient and Hessian, Vecchia prediction
  tvgp_dense.cpp       full-covariance leaf likelihood (ablation of Section 4.3)
  dense_backend.R      switches tvgp_smc.R to the full-covariance likelihood
R/
  datasets.R           data-generating models and training/test designs of all experiments
  fit_tvgp.R           TVGP fit and prediction for one dataset, with the settings of the paper
  competitors.R        TGP, DGP VEC, SVecchia, SPGP, JGP, laGP
  metrics.R            RMSE, CRPS, coverage and width of 95% intervals
experiments/
  run.R                one method on one replication of one experiment
  boundary.R           conditioning sets and prediction errors near splits (Supplement C.10)
  reoptimize_leaves.R  re-optimizes the leaves of stored fits from other starts (Supplement B.1)
  rescore_predict.R    predictions of stored fits with the re-optimized leaves (Supplement B.1)
  nova/                Slurm scripts for the analyses of Supplement B.1, B.6, and C.9–C.13
sampler_comparison/    SMC and RJ-MCMC on a common tree space (Section 4.2), official tgp chains
                       (Supplement C.6), exact tree posterior (Supplement C.9)
storm_surge/           SVecchia, laGP, JGP, and DGP VEC for the storm-surge application (Section 5)
figures/               one script per figure of the paper; figures/data/ holds their inputs, and
                       the extract_* scripts rebuild these inputs from new runs
vendor/                third-party code: JumpGaussianProcess (JGP), SPGP, scaled Vecchia
```

## Requirements

- R (4.2 or later) with `Rcpp`, `RcppArmadillo`, `RcppParallel`, `digest`, and `lhs`; the C++
  core is compiled by `Rcpp::sourceCpp` the first time `tvgp/tvgp_smc.R` is sourced.
- Competitors: `tgp` 2.4-23, `deepgp` 1.2.3, `GpGp`, `GPvecchia`, `FNN`, `laGP`, `posterior`;
  SPGP also needs `igraph`, `fields`, `genlasso`, `Rfast`, `deldir`, `RANN`, `Matrix`, and
  `ramcmc`, and its BRISC sources in `vendor/SPGP/BRISC` compiled to `BRISC.so`.
- JGP: Python 3.9–3.12 with the packages in `vendor/jumpgp_requirements.txt`; set
  `TVGP_BASELINE_PYTHON` (simulations) or `PYTHON_BIN` (storm surge) to that interpreter.
- Figures: Python 3 with `matplotlib`, `pandas`, and `numpy`; R with `ggplot2` (3.4.0 or later),
  `gridExtra`, `cowplot`, `scales`, and, for Figures 5 and S.6, `mgcv`, `princurve`, and `maps`.

## Quick start

```r
source("tvgp/tvgp_smc.R")
source("R/datasets.R")
d <- make_dataset("sim1", rep = 1, size = c(1000, 500))   # 2-dimensional example, reduced size
fit <- TVGP_SMC(d$y, d$X, n_particles = 200, nu = 2.5, m_vecchia = 30, min_leaf_size = 30,
                cov_prior = "jointly_robust",
                cov_prior_control = list(jr_a = 0.2, jr_b = 1, g_min = 1e-6),
                leaf_prior_control = list(m0 = 0, V0 = 100, a0 = 2, b0 = 1))
pred <- TVGP_predict(fit, d$X, d$y, d$Xt, nu = 2.5, m_vecchia = 30)
sqrt(mean((pred$mean - d$truth)^2))
```

`TVGP_predict` returns pointwise predictive means and variances of the latent function; set
`prediction_mode = "joint"` for joint predictive draws.

## Reproducing the paper

Each `experiments/run.R` command fits one method to one replication (`<rep>` = 1, …, 10) and
writes `metrics.csv` and `predictions.rds`, and for TVGP also `fitted_population.rds`, to
`results/<experiment>/<method>/rep<rep>/` (or `--out`). Supplementary Section B.6 gives the
CPU cores used in the paper (`--cores`, default 16). Add `--size 400,100` to any
`experiments/run.R` command for a quick check.

| Paper | Command |
|---|---|
| Section 4.2, Figure 1 | `Rscript sampler_comparison/run.R fit <sim1\|ns10_axis> <run> <smc\|rjmcmc>`, then the same with `evaluate` |
| Section 4.2 and Supplement B.6, CPU time | the `fit` commands above with `--cores 16` for SMC and `--cores 4` for RJ-MCMC; each fit's `fit_summary.csv` records its wall-clock and CPU time |
| Section 4.3, Figure 2 | `Rscript experiments/run.R ablation_n<500\|1000\|2000> <tvgp\|treed_dense\|global_vecchia\|global_dense> <rep>`; at n = 10,000, `sim1 tvgp` and `sim1 global_vecchia` |
| Section 4.4, Figure 3 | `Rscript experiments/run.R sim1 <tvgp\|tgp\|deepgp\|scaled_vecchia\|spgp\|jumpgp> <rep>` |
| Section 4.4, Figure 4 | `Rscript experiments/run.R ns10_axis <tvgp\|tgp\|deepgp\|scaled_vecchia\|jumpgp> <rep>` |
| Section 5.2, Table 3 | TVGP: `Rscript experiments/run.R <storm_n10000\|storm_full> tvgp <rep>`; competitors: `Rscript storm_surge/run_svecchia.R`, `Rscript storm_surge/run_lagp.R`, `bash storm_surge/run_jgp_all.sh`, `Rscript storm_surge/run_deepgp.R 1` |
| Supplement B.1, starting values | `Rscript experiments/reoptimize_leaves.R <storm_n10000\|storm_full> <rep> --fixed-tree <fit> --data-file <data> --out <dir>`, then `Rscript experiments/rescore_predict.R <storm_n10000\|storm_full> <rep> --fixed-tree <fit> --data-file <data> --leaves <dir>/leaves.csv --out <dir2>`, with `<fit>` the TVGP fit of Table 3 |
| Supplement C.2 | `Rscript experiments/run.R sim1 tvgp <seed> --data-rep 1 --particles <N>` |
| Supplement C.3 | `Rscript experiments/run.R smooth2d <method> <rep>` |
| Supplement C.4 | `Rscript experiments/run.R ns10_rotated <method> <rep>` |
| Supplement C.5 | `Rscript experiments/run.R sim1 tvgp <rep> --jr <a>,<b>,<g_min>` |
| Supplement C.6, TGP chains | `Rscript sampler_comparison/official_tgp.R fit <sim1\|ns10_axis> <chain>`, then `summarize <example>` |
| Supplement C.7, exact zeros | `Rscript experiments/run.R <zero30\|zero70\|noise70> <tvgp\|tgp> <rep>` |
| Supplement C.7, grouped holdout | TVGP: `storm_grouped_n10000` and `storm_grouped_full`; competitors: as above with `STORM_HOLDOUT=grouped` |
| Supplement C.9 | `Rscript sampler_comparison/exact.R sim1 --runs <dir> --cores 16`, after the two-dimensional `fit` commands of Figure 1 with `--out <dir>/sim1/rep<NNN>/<smc\|rjmcmc>` (`<NNN>` = 001, …, 010) |
| Supplement C.10 | `Rscript experiments/boundary.R <ablation_n2000\|smooth2d> --tvgp <fit> --arms global_vecchia=<fit>,shared_leaves=<fit>,separate_leaves=<fit> --out <dir>`, with the TVGP fits named in the C.11 row and the fixed-partition fits of C.11 |
| Supplement C.11 | `Rscript experiments/run.R <ablation_n2000\|smooth2d> <shared_leaves\|shared_cov_leaves\|separate_leaves> <rep> --m 30 --min-leaf 30 --fixed-tree <fit>` and `Rscript experiments/run.R <ablation_n2000\|smooth2d> global_vecchia <rep> --m 30 --min-leaf 30`, with `<fit>` the m = 30 TVGP fit of C.12 (`ablation_n2000`) or the TVGP fit of C.3 (`smooth2d`) |
| Supplement C.12 | `Rscript experiments/run.R ablation_n2000 tvgp <rep> --m 30 --min-leaf 30 --out <base>`; trees kept: `Rscript experiments/run.R ablation_n2000 tvgp <rep> --m <15\|30\|60> --min-leaf 30 --fixed-tree <base>`; trees learned again: `Rscript experiments/run.R ablation_n2000 tvgp <rep> --m <15\|60> --min-leaf 30` |
| Supplement C.13 | `Rscript experiments/run.R <ns10_axis\|storm_full> integrated <rep> --fixed-tree <fit> --draws <K>`, with the TVGP fits of Figure 4 (`ns10_axis`, K = 100) and Table 3 (`storm_full`, K = 50) |

In these commands, `<fit>` is the output folder of an `experiments/run.R` command
(`experiments/boundary.R` takes folder names with `%03d` for the replication), and `<data>` is a
stored dataset, a list with `X`, `y`, `Xt`, and `truth` such as
`saveRDS(make_dataset("storm_full", rep = 1), "storm_full_rep001.rds")` after
`source("R/datasets.R")`. The scripts in `experiments/nova/` submitted the analyses of
Supplementary Sections B.1, B.6, and C.9–C.13 as Slurm jobs; their default output paths and
modules are those of the cluster used for the paper. Each script records the commit, the inputs,
and the job IDs of its run, and its header lists the inputs.

The storm-surge settings of TVGP (inverse-gamma covariance priors, at most twelve split rules
per node, parent warm starts, and the optimizer tolerances of Supplementary Section B.1) are set
in `tvgp_settings()` in `R/fit_tvgp.R`; storm-surge fits use C++ threads instead of forked
processes (`options(tvgp.parallel_backend = "threads")`).

## Figures

Each script in `figures/` draws one figure of the paper into `results/figures/`; it can be run
from any directory, and its optional arguments are the input folder and the output folder.
`figures/data/` holds the inputs of the figures in the paper, namely the scores, sampler
diagnostics, and chain traces of the runs above. The `extract_*` scripts rebuild these inputs from
new runs of the commands above (default folder `results/`). Figures 5 and S.6 summarize the
storm-surge simulations and need `STORMSURGE_DATA_PATH`.

| Figure | Script | Input in `figures/data/` | Rebuild the input |
|---|---|---|---|
| 1 | `figure1.py` | `figure1/` | `Rscript figures/extract_figure1.R`, after the `fit` and `evaluate` commands of Figure 1 |
| 2 | `figure2.py` | `figure2/` | `python3 figures/extract_figure2.py` |
| 3, 4 | `figures3_4.py` | `figures3_4/` | `python3 figures/extract_figures3_4.py` |
| 5 | `figure5.R` | none (storm-surge data) | |
| 6 | `figure6.R` | `figure6/` | `Rscript figures/extract_figure6.R` |
| S.1 | `figureS1.R` | `figureS1/` | `Rscript figures/extract_figureS1.R` |
| S.2 | `figureS2.py` | `figureS2/` | `Rscript figures/extract_figureS2.R` |
| S.3 | `figureS3.py` | `figureS3/` | none: `python3 figures/figureS3.py results/official_tgp` reads the chains directly |
| S.4 | `figureS4.py` | `figureS4/` | `Rscript figures/extract_figureS4.R` (needs `STORMSURGE_DATA_PATH`) |
| S.5 | `figureS5.R` | `figureS5/` | `Rscript figures/extract_figureS5.R` |
| S.6 | `figureS6.R` | none (storm-surge data) | |
| S.7 | `figureS7.py` | `figureS7/` | none: `python3 figures/figureS7.py <dir>` reads the `--out` folder of the Supplement C.10 commands |
| S.8 | `figureS8.py` | `figureS8/` | `python3 figures/extract_figureS8.py` |

The figures in the paper were drawn with Matplotlib 3.6.1 and ggplot2 3.4.0; later versions give
the same figures up to small shifts of the text.

## Storm-surge data

The 56,277 ADCIRC simulations of Ma et al. (2022) are not distributed with this code due to the large file size and data-sharing restrictions. 
With access to the archive, set `STORMSURGE_DATA_PATH` to an `.RData` file containing

- `dat`: runs × locations matrix of peak surge elevation (m),
- `inputs`: runs × 7 matrix (ΔP, R_p, V_f, θ, B, landfall longitude, landfall latitude),
- `lonlat.sub`: locations × 2 matrix of longitude and latitude.

The paper uses location 500. `make_dataset()` builds both holdout designs from these objects.

## Notes

- The data-generating functions reproduce the paper's designs exactly; responses agree up to
  floating-point rounding across platforms.
- `tvgp/tvgp_smc.R` merges the versions used for the different experiments. The fits of
  Sections 4.3–4.4 and Supplementary Sections C.2–C.4 used an earlier version that normalized
  the jointly robust prior on g > 0 and optimized log g; this version normalizes the prior on
  g ≥ g_min and optimizes log(g − g_min), as described in the paper. With g_min = 1e-6, leaf
  log marginal likelihoods from the two versions differed by less than 1e-4 in our checks.
- Third-party code in `vendor/` keeps its own license and provenance files.
