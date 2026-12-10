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
data/                  storm-surge inputs and responses at the location used in Section 5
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

The runs of the paper used R 4.5.1 on Linux, with `Rcpp` 1.1.0, `RcppArmadillo` 15.0.2-2,
`GpGp` 0.5.1, and `GPvecchia` 0.1.7.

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

## Storm-surge data

`data/` holds the data of Section 5: the seven inputs and the peak surge elevation (m) at
location 500 (longitude −82.052052, latitude 26.928134) for the 56,277 ADCIRC runs of
Ma et al. (2022), one row per run in the order of the archive.

- `stormsurge_location500.rds` is `list(X, y, location)`. `load_storm_location()` in
  `R/datasets.R` reads it, and `make_dataset()` builds from it the training and test sets of
  Section 5 and Supplement C.7, so the storm-surge commands below need no other data.
- `stormsurge_location500.csv.gz` holds the same runs as text, with columns `run`, `dp` (ΔP),
  `rp` (R_p), `Vf` (V_f), `theta` (θ), `B`, `XLand(lon)` and `YLand(lat)` (landfall longitude
  and latitude), and `surge`, written with 17 significant digits.

The other output locations of the archive are not included. With the archive, set
`STORMSURGE_DATA_PATH` to an `.RData` file containing `dat` (runs × locations matrix of peak
surge elevation), `inputs` (runs × 7 matrix of the inputs above), and `lonlat.sub` (locations × 2
matrix of longitude and latitude); `load_storm_location(location = k)` then reads location `k`.

Ma, P., Karagiannis, G., Konomi, B. A., Asher, T. G., Toro, G. R., and Cox, A. T. (2022).
Multifidelity computer model emulation with high-dimensional output: An application to storm
surge. *Journal of the Royal Statistical Society: Series C*, 71(4), 861–883.

## Reproducing the paper

### How the experiments run

Each `experiments/run.R` command fits one method to one replication of one experiment:

```bash
Rscript experiments/run.R <experiment> <method> <rep> [--cores C] [--out DIR]
```

The replication `<rep>` (1, …, 10) fixes the dataset and the random seeds, so the same command
repeats the same fit. The command writes `metrics.csv` (RMSE, CRPS, coverage and mean width of
95% latent intervals, and fitting and prediction times) and `predictions.rds`, and for TVGP also
`fitted_population.rds` and the SMC diagnostics, to `results/<experiment>/<method>/rep<NNN>/`
(`<NNN>` = 001, …, 010; or `--out`). The paper reports means over the ten replications. Run all commands from the
top folder of this repository. The option `--jr 0.2,1,0` in the commands of Sections 4.3 and 4.4 selects the
jointly robust prior used for those fits (see Notes).

To check the setup, add `--size 400,100` to any `experiments/run.R` command, which fits 400
training and predicts 100 test inputs. On 4 cores, `sim1 tvgp 1 --size 400,100` took
44 seconds, including the one-time compilation of the C++ core (25 seconds afterwards), and
`storm_n10000 tvgp 1 --size 400,100` took 81 seconds.

**Computing time.** The times below are wall-clock times on the Linux cluster used for the paper,
as means over the paper's fits, with the number of CPU cores (`--cores`) in parentheses where
the paper's records give it (Supplementary Section B.6). The fits are independent. As separate
jobs, an experiment takes about as long as its slowest fit; one after another on one machine, it
takes the sum of its fits ("one machine" below).

### Section 4.2 and Figure 1: SMC and RJ-MCMC on a common tree space

```bash
for example in sim1 ns10_axis; do
  for run in $(seq 1 10); do
    Rscript sampler_comparison/run.R fit "$example" "$run" smc --cores 16
    Rscript sampler_comparison/run.R fit "$example" "$run" rjmcmc --cores 4
    Rscript sampler_comparison/run.R evaluate "$example" "$run" smc
    Rscript sampler_comparison/run.R evaluate "$example" "$run" rjmcmc
  done
done
Rscript figures/extract_figure1.R && python3 figures/figure1.py
```

Outputs go to `results/sampler_comparison/<example>/run<NNN>/<smc|rjmcmc>/`. The four commands
of one run took 12 minutes in the two-dimensional example and 2.9 hours (at most 3.5 hours) in
the 10-dimensional one, in one 16-core job. Each example therefore takes about 2 hours and 29
hours on one machine, or the time of its slowest run with one job per run. In the CPU-time runs
of Supplementary Section B.6, the SMC fit took 0.74 and 60 minutes (16 cores) and the RJ-MCMC fit
9.1 and 77 minutes (4 cores); each fit's `fit_summary.csv` records its wall-clock and CPU time.

### Section 4.3 and Figure 2: ablation

```bash
for n in 500 1000 2000; do
  for method in tvgp treed_dense global_vecchia global_dense; do
    for rep in $(seq 1 10); do
      Rscript experiments/run.R ablation_n$n $method $rep --cores 4 --jr 0.2,1,0
    done
  done
done
for rep in $(seq 1 10); do          # n = 10,000; the TVGP fits are those of Figure 3
  Rscript experiments/run.R sim1 tvgp $rep --cores 4 --jr 0.2,1,0
  Rscript experiments/run.R sim1 global_vecchia $rep --cores 4 --jr 0.2,1,0
done
python3 figures/extract_figure2.py && python3 figures/figure2.py
```

At n ≤ 2,000, the 120 fits take 0.4 to 4.3 minutes each (4 cores), 2.6 hours in all on one
machine. At n = 10,000, the ten TVGP fits take 14.7 minutes each and the ten Vecchia GP fits 0.8
minutes each (4 cores), again about 2.6 hours in all. Supplementary Figure S.8 (Section D.2) uses
the same runs.

### Section 4.4, Figures 3 and 4, and Supplementary Table D.1: predictive comparisons

```bash
for rep in $(seq 1 10); do
  # Figure 3, two-dimensional example
  Rscript experiments/run.R sim1 tvgp $rep --cores 4 --jr 0.2,1,0
  Rscript experiments/run.R sim1 tgp $rep --cores 16
  Rscript experiments/run.R sim1 spgp $rep --cores 16
  Rscript experiments/run.R sim1 deepgp $rep --cores 16
  Rscript experiments/run.R sim1 scaled_vecchia $rep --cores 4
  Rscript experiments/run.R sim1 jumpgp $rep --cores 4
  # Figure 4, 10-dimensional example
  Rscript experiments/run.R ns10_axis tvgp $rep --cores 16 --jr 0.2,1,0
  Rscript experiments/run.R ns10_axis tgp $rep --cores 16
  Rscript experiments/run.R ns10_axis deepgp $rep --cores 4
  Rscript experiments/run.R ns10_axis scaled_vecchia $rep --cores 4
  Rscript experiments/run.R ns10_axis jumpgp $rep --cores 4
done
python3 figures/extract_figures3_4.py && python3 figures/figures3_4.py
```

Time per fit, with the cores of the commands above:

| Method | Two-dimensional (`sim1`) | 10-dimensional (`ns10_axis`) |
|---|---|---|
| TVGP | 14.1 min | 71.4 min |
| TGP | 10.6 h | 2.7 h |
| SPGP | 12.0 h | not used (two inputs only) |
| DGP VEC | 7.4 h | 19.0 h |
| SVecchia | 9.0 min | 32.0 min |
| JGP | 1.7 min | 1.2 min |

With one job per fit, the slowest fits set the time, 12.0 hours (SPGP) for Figure 3 and 19.0
hours (DGP VEC) for Figure 4. On one machine, the ten replications of all methods take about 300
hours (Figure 3) and 230 hours (Figure 4), and those of TVGP, SVecchia, and JGP alone take 4.1
and 17.4 hours.

### Section 5: storm surge, Table 3, and Figures 5 and 6

```bash
for rep in $(seq 1 10); do
  Rscript experiments/run.R storm_n10000 tvgp $rep --cores 16    # 10,000 training runs
  Rscript experiments/run.R storm_full tvgp $rep --cores 16      # 50,649 training runs
done
Rscript storm_surge/run_svecchia.R                # all 20 fits, 4 at a time (SVEC_REP_WORKERS)
CORES=16 Rscript storm_surge/run_lagp.R           # all 20 fits
CORES=16 PYTHON_BIN=<python> bash storm_surge/run_jgp_all.sh   # all 20 fits
CORES=16 Rscript storm_surge/run_deepgp.R 1       # replication 1, the DGP VEC fit of Table 3
Rscript figures/figure5.R
Rscript figures/extract_figure6.R && Rscript figures/figure6.R
```

The data come from `data/` (see Storm-surge data above). A TVGP fit takes 31.8 minutes with
10,000 training runs and 4.1 hours (at most 4.6 hours) with 50,649, on 16 cores and 10 GB of
memory, so the 20 TVGP fits take 46 hours on one machine. Each competitor script fits all 20
replications in one job; on 16 cores this took 3.0 hours for SVecchia, 2.7 hours for laGP, and
3.6 hours for JGP, and Table 3 gives their times per fit. The DGP VEC fit takes 13 hours.
Competitor outputs go to `results/storm_surge/random/<svecchia|lagp|jgp|dgp_vec>/<n10000|full>/rep<NNN>/`.
Table 3 gives the means over replications of the scores in `metrics.csv` (for JGP,
`jgp_<n10000|full>_rep<NNN>_metrics.csv`; for TVGP, the row with
`prediction_mode` equal to `pointwise` and `group` equal to `all`); with 50,649 training runs,
the JGP CRPS, coverage, and width exclude the replication whose predictive variances diverge.
Figure 5 is drawn from `data/` in a few seconds, and Figure 6 from the TVGP fits.

### Supplementary material

In these commands, `<rep>` is 1, …, 10 and `<NNN>` the same number with three digits. Outputs
go to the default folders unless `--out` is given.

| Section | Commands | Runs | Time (cores) |
|---|---|---|---|
| B.6, CPU time | the `fit` commands of Section 4.2 | 40 fits | see Section 4.2 |
| C.1, SMC diagnostics | none: `Rscript figures/extract_figureS1.R` reads the TVGP fits of Figure 3 | | |
| C.2, number of particles | `Rscript experiments/run.R sim1 tvgp <seed> --data-rep 1 --particles <N> --cores 4 --jr 0.2,1,0 --out results/particles/N<N>/rep<NNN>` for N = 30, 50, 100, 250, 500, 1000, 2000, 5000 and seeds 1–10 | 80 fits | 8.8–11.3 min per fit (4) |
| C.3, smooth example | `Rscript experiments/run.R smooth2d <method> <rep>` for the six methods of Figure 3, with `--jr 0.2,1,0` for TVGP | 60 fits | per fit: TVGP 25.9 min (4), TGP 11.7 h, SPGP 16.7 h, DGP VEC 7.5 h, SVecchia 7.7 min (4), JGP 0.8 min (4) |
| C.4, oblique transitions | `Rscript experiments/run.R ns10_rotated <method> <rep>` for the five methods of Figure 4, with `--jr 0.2,1,0` for TVGP | 50 fits | per fit: TVGP 2.8 h (4), TGP 4.4 h, DGP VEC 18.7 h, SVecchia 33.8 min (4), JGP 1.3 min (4) |
| C.5, jointly robust prior | `Rscript experiments/run.R sim1 tvgp <rep> --jr <a>,<b>,<g_min> --cores 16 --out results/jr/<a>_<b>_<g_min>/rep<NNN>` for the default (0.2, 1, 1e-6) and for (0.05, 1, 1e-6), (0.5, 1, 1e-6), (0.2, 0.5, 1e-6), (0.2, 2, 1e-6), (0.2, 1, 1e-8), (0.2, 1, 1e-4) | 70 fits | 4.1 min per fit (16) |
| C.6, TGP chains | `Rscript sampler_comparison/official_tgp.R fit <sim1\|ns10_axis> <chain>` for chains 1–10, then `Rscript sampler_comparison/official_tgp.R summarize <sim1\|ns10_axis>` | 20 chains | 11.8 h (two-dimensional) and 15.3 h (10-dimensional) per chain, at most 21 h; a chain uses one core |
| C.7, storm-surge diagnostics | none: `Rscript figures/extract_figureS4.R` reads the TVGP fits of Table 3 | | |
| C.7, grouped holdout | TVGP: `Rscript experiments/run.R <storm_grouped_n10000\|storm_grouped_full> tvgp <rep> --cores 16`; competitors: the four scripts of Section 5 with `STORM_HOLDOUT=grouped` | 20 TVGP fits, one job per competitor | TVGP 35 min and 3.2 h per fit (16); competitor jobs 3.1 h (SVecchia), 2.5 h (laGP), 1.6 h (JGP) on 16 cores |
| C.7.1, exact zeros | `Rscript experiments/run.R <zero30\|zero70\|noise70> <tvgp\|tgp> <rep>` | 60 fits | per fit: TVGP 0.2–0.3 min (16), TGP 2.0 min (2) |
| C.8, semivariograms | none: `Rscript figures/figureS6.R` draws Figure S.6 from `data/` | | 2.4 min |
| C.9, exact posterior | `Rscript sampler_comparison/exact.R sim1 --runs results/sampler_comparison --cores 16`, after the two-dimensional runs of Section 4.2 | 1 run | 5.1 min (16) |
| C.13, integrated leaf parameters | `Rscript experiments/run.R ns10_axis integrated <rep> --fixed-tree results/ns10_axis/tvgp/rep<NNN> --draws 100 --cores 8` and `Rscript experiments/run.R storm_full integrated <rep> --fixed-tree results/storm_full/tvgp/rep<NNN> --draws 50 --cores 8`, after the TVGP fits of Figure 4 and Table 3 | 20 runs | 16.5 min (`ns10_axis`) and 64 min (`storm_full`) per run (8) |

**Supplement B.1, starting values of the storm-surge leaf fits**, after the TVGP fits of
Section 5:

```bash
for exp in storm_n10000 storm_full; do
  for rep in $(seq 1 10); do
    r=$(printf 'rep%03d' $rep); fit=results/$exp/tvgp/$r; data=results/$exp/data/$r.rds
    mkdir -p results/$exp/data
    Rscript -e "source('R/datasets.R'); saveRDS(make_dataset('$exp', $rep), '$data')"
    Rscript experiments/reoptimize_leaves.R $exp $rep --fixed-tree $fit --data-file $data \
      --out results/$exp/reoptimize/$r --cores 8
    Rscript experiments/rescore_predict.R $exp $rep --fixed-tree $fit --data-file $data \
      --leaves results/$exp/reoptimize/$r/leaves.csv --out results/$exp/rescore/$r --cores 8
  done
done
```

Re-optimizing the leaves of one fit takes 1.8 minutes with 10,000 training runs and 8.2 minutes
with 50,649, and rescoring takes 0.5 and 3.4 minutes (8 cores).

**Supplement C.10–C.12, fixed trees, conditioning sets near splits, and the conditioning-set
size**, after the TVGP fits of Supplement C.3 (`smooth2d tvgp`):

```bash
for rep in $(seq 1 10); do
  r=$(printf 'rep%03d' $rep)
  # C.12: the m = 30 fit, refits on its trees (m = 15, 30, 60), fits that learn the trees again
  Rscript experiments/run.R ablation_n2000 tvgp $rep --m 30 --min-leaf 30 --cores 4
  for m in 15 30 60; do
    Rscript experiments/run.R ablation_n2000 tvgp $rep --m $m --min-leaf 30 --cores 4 \
      --fixed-tree results/ablation_n2000/tvgp/$r
  done
  for m in 15 60; do
    Rscript experiments/run.R ablation_n2000 tvgp $rep --m $m --min-leaf 30 --cores 4
  done
  # C.11: fixed partitions on the highest-weight tree of the m = 30 fit and of the C.3 fit
  for ex in ablation_n2000 smooth2d; do
    for arm in shared_leaves shared_cov_leaves separate_leaves; do
      Rscript experiments/run.R $ex $arm $rep --m 30 --min-leaf 30 --cores 4 \
        --fixed-tree results/$ex/tvgp/$r
    done
    Rscript experiments/run.R $ex global_vecchia $rep --m 30 --min-leaf 30 --cores 4
  done
done
# C.10: conditioning sets and prediction errors near the splits (Figure S.7)
for ex in ablation_n2000 smooth2d; do
  Rscript experiments/boundary.R $ex --tvgp results/$ex/tvgp/rep%03d --out results/boundary/$ex \
    --arms global_vecchia=results/$ex/global_vecchia/rep%03d,shared_leaves=results/$ex/shared_leaves/rep%03d,separate_leaves=results/$ex/separate_leaves/rep%03d
done
python3 figures/figureS7.py results/boundary
```

Per fit (4 cores), the m = 30 fit takes 2.4 minutes, a refit on its trees 0.6 minutes, the fits
that learn the trees again 1.5 (m = 15) and 5.6 minutes (m = 60), and a fixed-partition fit 0.5
to 1.0 minutes; `boundary.R` takes 2.6 and 0.9 minutes for the two examples (2 cores). C.10–C.12
take about 3 hours on one machine.

### Slurm scripts

The scripts in `experiments/nova/` submitted the analyses of Supplementary Sections B.1, B.6, and
C.9–C.13 as Slurm job arrays, one task per fit. Their default output paths and modules are those
of the cluster used for the paper. Each script records the commit, the inputs, and the job IDs of
its run, and its header lists the inputs.

The storm-surge settings of TVGP (inverse-gamma covariance priors, at most twelve split rules
per node, parent warm starts, and the optimizer tolerances of Supplementary Section B.1) are set
in `tvgp_settings()` in `R/fit_tvgp.R`; storm-surge fits use C++ threads instead of forked
processes (`options(tvgp.parallel_backend = "threads")`).

## Figures

Each script in `figures/` draws one figure of the paper into `results/figures/`; it can be run
from any directory, and its optional arguments are the input folder and the output folder.
`figures/data/` holds the inputs of the figures in the paper, namely the scores, sampler
diagnostics, and chain traces of the runs above, so each figure can be redrawn without new runs.
The `extract_*` scripts rebuild these inputs from new runs of the commands above (default folder
`results/`).

| Figure | Script | Input in `figures/data/` | Rebuild the input |
|---|---|---|---|
| 1 | `figure1.py` | `figure1/` | `Rscript figures/extract_figure1.R`, after the `fit` and `evaluate` commands of Figure 1 |
| 2 | `figure2.py` | `figure2/` | `python3 figures/extract_figure2.py` |
| 3, 4 | `figures3_4.py` | `figures3_4/` | `python3 figures/extract_figures3_4.py` |
| 5 | `figure5.R` | none (reads `data/`) | |
| 6 | `figure6.R` | `figure6/` | `Rscript figures/extract_figure6.R` |
| S.1 | `figureS1.R` | `figureS1/` | `Rscript figures/extract_figureS1.R` |
| S.2 | `figureS2.py` | `figureS2/` | `Rscript figures/extract_figureS2.R` |
| S.3 | `figureS3.py` | `figureS3/` | none: `python3 figures/figureS3.py results/official_tgp` reads the chains directly |
| S.4 | `figureS4.py` | `figureS4/` | `Rscript figures/extract_figureS4.R` |
| S.5 | `figureS5.R` | `figureS5/` | `Rscript figures/extract_figureS5.R` |
| S.6 | `figureS6.R` | none (reads `data/`) | |
| S.7 | `figureS7.py` | `figureS7/` | none: `python3 figures/figureS7.py <dir>` reads the `--out` folder of the Supplement C.10 commands |
| S.8 | `figureS8.py` | `figureS8/` | `python3 figures/extract_figureS8.py` |

The figures in the paper were drawn with Matplotlib 3.6.1 and ggplot2 3.4.0; later versions give
the same figures up to small shifts of the text.

## Notes

- The data-generating functions reproduce the paper's designs exactly; responses agree up to
  floating-point rounding across platforms. The storm-surge training and test sets built from
  `data/` are identical to those of the paper's runs.
- The fits of Sections 4.3–4.4 and Supplementary Sections C.2–C.4 used the jointly robust prior
  on g > 0, which `--jr 0.2,1,0` selects. Without this option, g is bounded below by 10^-6, as in
  Section 4.2 and the other supplementary experiments. Reruns of the commands of Sections 4.3
  and 4.4 reproduced the paper's TVGP scores to within 2e-7; without the option, the
  10-dimensional coverage changes in the third digit.
- Reruns of the Section 5 commands from `data/` reproduced the TVGP, SVecchia, and laGP scores
  of Table 3 exactly and the JGP scores to the third decimal place.
- Third-party code in `vendor/` keeps its own license and provenance files.
