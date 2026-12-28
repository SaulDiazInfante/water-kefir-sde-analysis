# Water kefir SDE analysis

This project provides analysis code and figures supporting the water kefir stochastic growth-model manuscript. The recommended project directory or repository name is `water-kefir-sde-analysis`.

`three_real_ferme.f90` fits Gompertz, logistic and von Bertalanffy diffusions to three trajectories, then simulates pointwise 95% predictive bands. It is a standalone legacy analysis inspired by the model comparison and reproducibility practices in [kefir-models](https://github.com/SaulDiazInfante/kefir-models); it does not implement the neural models in that repository.

## Build and run

With gfortran installed, run from the project root:

```sh
make
./three_real_ferme       # use spacing from the CSV (12 hours)
./three_real_ferme 1.0   # override the spacing in hours
make test                # Fortran and visualization tests
make plot                # run analysis and create SVG, vector PDF and 300 dpi PNG
make r2                  # generate and print the pooled R² comparison table
make refine              # logistic step-refinement study (about one minute)
./compare_models 1.0     # common-observation likelihood with assumed 1 g/L measurement SD
```

The bundled [raw CSV](data/raw/waterKefirTrialsReferece.csv) comes from [kefir-models](https://github.com/SaulDiazInfante/kefir-models/blob/main/data/raw/waterKefirTrialsReferece.csv), Git blob `4ece3afbc41c0d88d4f9507c7b91343083014a84`. It contains time and three trials. The program checks equal time spacing and uses the global observation maximum to normalize biomass. A command-line interval override rescales the analysis time grid; it does not change the source data.

Each analysis creates a unique `outputs/run_YYYYMMDD_HHMMSS_mmm_NNNN/` directory using local time, milliseconds and an atomic collision counter. The printed `Output directory:` line identifies the run. Each directory contains:

- `simulation_paths.csv`: one row per model, simulation and observation step; columns are `model`, `simulation_id` (1–10000 per model), `step` (0–14), elapsed `time_hours`, and `biomass_g_per_l`. Logistic internal substeps are not exported. Simulation IDs label paths within each model, not paired Brownian paths across models.
- `analysis_results.csv`: 45 model/time rows with the observed trials, empirical mean, simulated mean, 2.5th and 97.5th nearest-rank quantiles, and averaged parameters. Biomass is in g/L, rates per hour and diffusion per square root hour.
- `trial_estimates.csv`: per-model, per-trial parameter estimates, observation counts used, and legacy Girsanov scores. These scores are not comparable AICs.
- `run_metadata.csv`: input provenance, interval, scale, initial biomass, simulation count, seed, algorithms, quantile convention and compiler details. The recorded Git blob is the original source identifier, not a computed checksum of the current file. Fortran's random generator is compiler/runtime dependent; the seed alone does not guarantee cross-platform bitwise reproduction.
- `innovations.csv` and the SVG, PDF and PNG figures are created by `make plot`.

For example, load the simulation data with `pandas.read_csv("outputs/run_.../simulation_paths.csv")` and use `df.set_index(["model", "simulation_id", "step"])`. At the default settings this file has 450,000 rows, so it is substantially larger than the summary. The parent run directory identifies the run; CSV rows do not contain a separate run identifier. Existing outputs directly under `outputs/` are retained.

The main program orchestrates the analysis. `src/data_io.f90` reads and writes structured datasets, `src/numerics.f90` supplies numerical utilities, `src/estimation.f90` contains the legacy estimators and scores, and `src/simulation.f90` contains the path generators. `tests/` contains Fortran and Python tests. Run `python3 visualization/render_run.py outputs/run_...` to regenerate figures for an existing run without rerunning the simulation; this overwrites that run’s figures and innovations CSV. Run `python3 visualization/render_run.py --delta 6` for a new run at a different interval. `make plot` runs the full analysis and uses `rsvg-convert` to create vector PDFs and 300 dpi PNGs.

## Numerical interpretation and limitations

The modeled Itô equations use normalized state X and K=1:

- Gompertz: dX = -b X log(X) dt + sigma X dW.
- Logistic: dX = r X(1-X) dt + sigma X dW.
- von Bertalanffy: dX = kappa (1-X) dt + sigma (1-X) dW.

The Gompertz simulation uses the exact Gaussian transition of log(X), including its Itô correction. The von Bertalanffy simulation uses the exact geometric Brownian transition of 1-X, preserving X<1. The logistic simulation applies Euler–Maruyama to log(X), with 16 substeps per observation interval; positivity is preserved in exact arithmetic, but the method still has discretization error and can overflow or underflow for extreme parameters. The step-refinement study below quantifies the error for this dataset; rerun it if the data or parameters change. Pointwise bands reflect simulation conditional on averaged estimates and a fixed initial value, not uncertainty in parameter estimates or simultaneous coverage.

`make refine` runs `refine_logistic.f90`, which drives 4 to 128 substeps with the same Brownian paths and compares them with the pathwise solution $X_t=X_0G_t/(1+rX_0\int_0^tG_s\,ds)$, $G_t=\exp((r-\sigma^2/2)t+\sigma W_t)$, using a trapezoid rule on 1024 steps per interval. It uses the figures' fitted parameters and 20 batches of 10,000 paths. Largest absolute errors over the observation times, in g/L (GNU Fortran 16.2.0):

| Substeps | Mean | 2.5% | 97.5% |
| --- | --- | --- | --- |
| 16 (figures) | 0.162 | 0.086 | 0.256 |
| 32 | 0.081 | 0.043 | 0.127 |
| 64 | 0.040 | 0.022 | 0.063 |
| 128 | 0.020 | 0.011 | 0.032 |

The errors halve with the step, consistent with first-order weak convergence. For scale, the largest Monte Carlo standard deviations of a single 10,000-path run are 0.070, 0.132, and 0.177 g/L. At 16 substeps the discretization error therefore exceeds the Monte Carlo error, although it is small compared with the roughly 7–19 g/L band width; at 128 substeps it is well below it.

The estimators are inherited from the original program. In particular, the Gompertz fit estimates an unrestricted intercept in an autoregression for log(X), but the simulated SDE ties that intercept to b and sigma through the Itô correction. Consequently the fit is not the constrained maximum likelihood fit of the SDE simulated here. Logistic estimates use discrete approximations to continuous-time estimators. Normalizing by the observed maximum places at least one observation exactly on the von Bertalanffy boundary; the program omits trailing boundary observations for that model, and stops if one occurs earlier. Thus the models can use different observations.

The printed legacy Girsanov scores are **not comparable discrete-observation AIC values**: their reference measures differ with the diffusion, and the von Bertalanffy fit can use fewer observations. The estimates in the simulated figures average separate per-trial fits. The pooled fit below uses a different likelihood and a fitted capacity.

## Common-observation model comparison

Build with `make compare_models` and run from the project root. The program writes a three-row CSV to standard output. The first argument is the assumed measurement-error standard deviation in g/L. The optional arguments set cells per unit of transformed state (default 100), backward-Euler time steps per observation interval (default 128), and padding added at each end of the transformed-state grid (default zero). For example:

```sh
./compare_models 1.0 > comparison.csv
./compare_models 1.0 120 256 1 > comparison_refined.csv
```

For each candidate, the three trials are independent and share the capacity $K$ (g/L), growth rate (per hour), and process diffusion (per square root hour). The modeled normalized state is $X=M/K$, where $M$ is latent biomass and $X$ follows the corresponding Itô SDE above. Each trial starts at its first recorded biomass, treated as exact for this conditional fit. The likelihood scores the remaining 42 measurements on the original g/L scale with independent Gaussian measurement errors centered at latent biomass. The von Bertalanffy latent state stays below its fitted $K$, including when a noisy measurement exceeds $K$. Every candidate uses the final measurement of each trial. The Gaussian error is an assumption and the input CSV does not identify a calibrated measurement SD. Compare models within a given SD scenario and repeat over plausible values.

The filter propagates cell masses in $u=\log(M/K)$ for Gompertz and logistic and $u=\log(1-M/K)$ for von Bertalanffy. In units of one observation interval the transformed drifts are $-bu-\sigma^2/2$, $r(1-e^u)-\sigma^2/2$, and $-\kappa-\sigma^2/2$, respectively, with diffusion magnitude $\sigma$. A Chang–Cooper discretization with backward Euler propagates the masses, with zero flux at the truncated grid ends (default $[-8,1.5]$ and $[-14,1.5]$, respectively). The recursion integrates each Gaussian measurement density against the predicted masses and uses its normalizer as the likelihood contribution. This gives a deterministic numerical approximation for all three candidates. The independent analytic checks use the exact Gaussian transitions for Gompertz, von Bertalanffy, and the zero-growth logistic limit. Refine spacing and time steps and expand the domain when evaluating small score differences. [Kitagawa's filtering recursion](https://doi.org/10.1080/01621459.1987.10478534) and [the Chang–Cooper scheme](https://doi.org/10.1016/0021-9991(70)90001-X) describe the numerical foundations.

The optimizer uses three starting points and fits rate, process diffusion, and capacity. Numerical search ranges are $[10^{-4},3]$ per interval for the rate, $[0.003,0.5]$ per square root interval for process diffusion, and the largest initial biomass plus 0.001 through 250 g/L for capacity. The CSV reports `approximate_aic = 6 - 2 * conditional_log_likelihood` for an interior, converged search. The measurement SD is fixed within each comparison. A blank AIC and a status of `search_bound` or `iteration_limit` flag a fit requiring further optimization or review of the search range. `interior` describes the optimizer result and does not certify the numerical resolution or a global maximum. At low process diffusion the grid and time discretizations can introduce numerical spreading, so check the fitted diffusion as well as the score under refinement.

### Default-grid error and an independent check

The default grid is **not converged** for this dataset. When the fitted process diffusion is small, the scheme adds numerical diffusion and shifts both the likelihood and the fitted parameters. `studies/kernel_likelihood.py` (needs numpy) evaluates the same likelihood by quadrature on transition kernels: exact Gaussian transitions for Gompertz and von Bertalanffy, and second-order Strang splitting for logistic. At the default-grid Gompertz fit for SD 0.5 g/L, the log likelihood is −76.74 on the default grid, −84.47 with 800 cells and 4096 steps, and −85.09 by quadrature. Refits by quadrature:

| Measurement SD (g/L) | Gompertz AIC | Logistic AIC | von Bertalanffy AIC |
| --- | --- | --- | --- |
| 0.2 | 170.01 | 160.80 | 180.48 |
| 0.35 | 168.98 | 159.43 | 179.77 |
| 0.5 | 167.51 | 157.73 | 178.59 |
| 1 | 162.34 | 154.66 | 168.74 |
| 2 | 165.76* | 164.45* | 173.50* |

\* The diffusion estimate is at its lower search bound, so these are not interior fits and `compare_models` would leave the AIC blank. At SD 1 g/L the one-step-ahead R² values are 0.97023, 0.97332, and 0.96089. The 0.5, 1, and Gompertz and von Bertalanffy SD 2 fits use the three standard starts; the others use one start near a neighboring fit (`--start`). Logistic at SD 2 uses two substeps (`--log2-substeps 1`). Logistic has the lowest AIC at every SD tested, but at SD 2 its margin over Gompertz is only 1.3.

The repository has no calibrated measurement SD. The between-trial SD combines measurement error with process variation; pooled, it is 0.22 g/L over 12–72 h, 1.11 g/L over 84–168 h, and 0.85 g/L over all follow-ups. If measurement error were constant, independent across trials, and Gaussian, the early replicates would imply an SD below about 0.36 g/L (upper end of a 95% interval). A larger value requires error that grows with time or biomass, or replicates that are not independent. Settle this from the measurement protocol.

### R² comparison table

Run `make r2` to generate and print the three-row R² table using an assumed measurement standard deviation of 1 g/L. Each invocation creates a new `outputs/comparison_XXXXXX/` directory with `r_squared.csv` and the companion `likelihood.csv` from the same pooled fits. Set `MEASUREMENT_SD` to change the assumption.

```sh
make r2 MEASUREMENT_SD=0.5
```

To choose the output path directly, use `--r2-output` with a new filename in an existing directory. The likelihood table goes to standard output.

```sh
./compare_models --r2-output r_squared.csv 1.0 > comparison.csv
```

The table reports `r_squared` as $1-\sum_{j,i}(z_{ji}-\widehat z_{ji})^2/\sum_{j,i}(z_{ji}-\bar z)^2$ on the 42 follow-up measurements in g/L. Here $\widehat z_{ji}$ is the one-step-ahead predictive mean before the filter sees $z_{ji}$, and $\bar z$ is the grand mean of those 42 measurements. This is an in-sample fit summary because parameters are fitted to the full dataset. A negative value means that the squared error exceeds that of the grand-mean baseline. The field is blank for constant observations. The CSV also records the measurement SD, grid settings, and fit status used for the comparison.

## Figure for the manuscript

The observations and empirical means follow the description in the [manuscript methods](https://github.com/SaulDiazInfante/latex_src_for_sto_log_kefir/blob/main/03_materials_and_methods.tex): open circles are individual trials and crosses joined by a dotted line are empirical means. Model curves and shaded bands use the actual simulations in this project. Place the run’s `fermentation_models.pdf` beside the manuscript and include it with `\includegraphics[width=0.95\textwidth]{fermentation_models.pdf}`. Suggested caption:

> Observed wet biomass in three water kefir fermentation trials (open circles), empirical means (crosses and dotted line), and simulated mean trajectories (solid lines) with pointwise 95% simulation intervals (shading) for the Gompertz, logistic, and von Bertalanffy models; colored lines and distinct markers identify each model. Each interval is based on 10,000 simulated paths using averaged per-trial parameter estimates and the mean initial observation. Predictions are transformed back to the original scale using the observed maximum, 52.1632 g/L. Bands are conditional on the fitted parameters and do not include parameter uncertainty.

The current implementation uses exact transformed transitions for the Gompertz and von Bertalanffy models and log-state Euler–Maruyama with 16 substeps per observation interval for the logistic model. The linked manuscript currently describes Milstein integration; its methods and results should be reconciled with the implementation before using this figure. Its AIC comparison and boundary treatment also require review as described above.

A proposed replacement for the manuscript numerical-methods and figure text is in [visualization/manuscript_figure.tex](visualization/manuscript_figure.tex). It is a draft for incorporation into the separate paper repository, which this project does not modify. The draft deliberately does not claim the legacy scores are comparable AICs.

## Working with Codex and Gemini

Both assistants use the shared project guidance in [AGENTS.md](AGENTS.md) and the current [handoff](docs/ASSISTANT_HANDOFF.md). Gemini CLI also reads [GEMINI.md](GEMINI.md). Give each assistant a specific task, let one assistant finish editing a file before the other starts, and ask the other for an independent review of the changes and evidence. Update the handoff at the end of a work session. Assistant conversations do not automatically share context.

To use Gemini from this directory, install and authenticate [Gemini CLI](https://geminicli.com/docs/get-started/installation/) using its [authentication instructions](https://geminicli.com/docs/get-started/authentication/), then run `gemini`. For example, ask it: “Read the shared guidance and handoff, independently review the logistic simulation and its tests, and report findings without changing files.” Give Codex the resulting review or point it to a saved handoff, then ask it to implement and verify the agreed changes. Use the same pattern in reverse when Codex implements and Gemini reviews. Do not run simultaneous editors against the same files.

This workspace may not be a usable Git checkout; check `git status` before relying on Git history or worktrees. If a proper checkout is available, use separate branches or worktrees for parallel changes and review the diff before integration.

## Normal Q–Q diagnostics

`make plot` also creates `qq_innovations.svg`, `qq_innovations.pdf`, `qq_innovations.png`, and `innovations.csv` in the new run directory. To regenerate these from an existing analysis CSV, run `python3 visualization/render_run.py outputs/run_...` (which regenerates both figures). The CSV identifies model, trial, start and end time, and standardized innovation. The diagnostic pools transitions from all three trials and uses the averaged per-trial parameters saved in the analysis CSV. Quantiles use plotting positions `(i - 0.5)/n`; the dashed reference is the fixed standard normal line `y = x`, not a fitted line.

Gompertz uses its exact log-transition mean and variance, logistic uses a left-point approximation in log state, and von Bertalanffy uses the exact transformed increment. The latter excludes transitions with either endpoint at the normalized boundary, matching this dataset's fit: 42, 42, and 41 transitions for Gompertz, logistic, and von Bertalanffy, respectively. This differs from the linked manuscript's clipping-based residual calculation. The innovations are diagnostic plug-in residuals: estimated parameters, serial dependence, and the small sample affect their interpretation; the plot alone does not establish normality or select a model.

Simulation output follows the principles of saving structured trajectories and recording methods, inputs, and random seeds described in [Best Practices for Making Reproducible Biochemical Models](https://pmc.ncbi.nlm.nih.gov/articles/PMC7480321/). The output organization also avoids a separate file for every simulated trajectory, consistent with [simulation scenario guidance](https://pythonhealthdatascience.github.io/des_rap_book/pages/guide/experiments/scenarios.html).
