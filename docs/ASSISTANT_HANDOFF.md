# Assistant handoff

Last updated: 2026-12-09. Update this record when work is handed between assistants; verify the files and rerun relevant checks rather than assuming this record is current.

## Current state

The standalone Fortran program fits three stochastic growth models to the bundled three-trial water-kefir dataset and generates simulated mean paths and pointwise intervals. Modules are separated into data input, numerical utilities, estimation, and simulation. The analysis writes `outputs/run_.../analysis_results.csv` with one row per model and time, `outputs/run_.../simulation_paths.csv` with 450,000 per-path records, `outputs/run_.../trial_estimates.csv`, and `outputs/run_.../run_metadata.csv`; the Python visualization reads it and overlays all model predictions on shared axes as SVG; `make plot` additionally exports vector PDF and 300 dpi PNG via `rsvg-convert`. Q–Q diagnostics and `innovations.csv` use averaged estimates; the von Bertalanffy boundary transition is omitted rather than clipped.

`compare_models.f90` and `src/comparison_likelihood.f90` implement a pooled conditional comparison on the original g/L scale. Each trial is initialized at its first observation. All three models score the same 42 follow-up measurements with independent additive Gaussian measurement errors. The assumed measurement SD is supplied explicitly. Rate, diffusion, and capacity are jointly fitted within each candidate, with approximate AIC reported for interior, converged fits. Von Bertalanffy latent biomass stays below its capacity and measurements may exceed that capacity. The comparison runs independently of the plots. See the README and proposed manuscript text for the model and discretization.

`make r2` generates a new comparison directory containing `r_squared.csv` and `likelihood.csv`, and prints the R² CSV. The default measurement SD is 1 g/L, configurable with `MEASUREMENT_SD`. `compare_models --r2-output FILE` also supports a direct output path. The scores use the one-step-ahead means and a grand-mean baseline on the same 42 follow-up measurements. Parameters are fitted to the full dataset. The R² function and optional predictive means live in `src/comparison_likelihood.f90`. The proposed manuscript fragment discusses the default-grid model differences and their in-sample interpretation.

## Last verified

GNU Fortran 12.3.0: `make test` and `make plot` passed on 2026-12-09. Compilation emitted warnings for unused legacy routines. The plot overlays three color- and marker-coded model curves with conditional intervals. CSV exports were checked by recomputing mean and 2.5%/97.5% nearest-rank quantiles from saved paths, including a nondefault time spacing. The von Bertalanffy band was corrected from 10%/90% to 2.5%/97.5%. Each analysis creates a unique timestamped directory; explicitly rerendering an existing run overwrites its figures and innovations CSV.

For the common-observation fit, `make -B -j4 test` and `make plot` passed with the same compiler. The new test checks two-interval densities against independent Gaussian quadrature, sensitivity to an above-capacity measurement, and the small-diffusion limit of positive-growth logistic. The latter check needed a finer grid due to numerical spreading at low diffusion. The latest figures are under `outputs/run_20261209_175132_285_0001`. The raw CSV still hashes to Git blob `4ece3afbc41c0d88d4f9507c7b91343083014a84`.

Example fits are saved under `outputs/comparison_iKxqPQ`. The default grid was run for assumed SDs of 0.5, 1, and 2 g/L. At SD 1 g/L the refit with 120 cells per unit, 256 steps, and one unit of padding gave approximate AICs 159.98, 156.47, and 168.70 in Gompertz, logistic, and von Bertalanffy order. Reevaluating the default fit parameters (rounded to 6–8 significant digits) with 480 cells per unit, 2048 steps, and one unit of padding changed log likelihood by about −1.54, +1.08, and −0.05, respectively. The 480-cell run evaluated fixed fits without reoptimizing them. These are sensitivity results with an uncalibrated measurement SD. The likelihood calculation uses no random numbers; cross-compiler agreement has not been tested.

For the R² addition, `make test` and `make plot` passed. Tests compare the forecast means against analytic Gaussian quadrature, verify that the last observation cannot change its own prediction, and check perfect, baseline, negative, and undefined R². Python independently recomputed the aggregate from the 126 observation–prediction pairs under the archived default-grid fits for measurement SD 1 g/L. The latest plot run is `outputs/run_20261209_180231_935_0001`.

The `make r2` target passed and wrote `outputs/comparison_S5yquD`. Its printed table matches its R² CSV, and both generated CSV tables match the archived default-grid results. `make test`, `make plot`, and a LaTeX compile of the updated manuscript fragment passed. The latest plot run is `outputs/run_20261209_180633_255_0001`.

## Scientific issues still open

- Gompertz's unrestricted AR plug-in fit is not the constrained MLE of the simulated fixed-K SDE.
- The logistic log-state Euler–Maruyama simulation needs a step-refinement study.
- The von Bertalanffy estimator omits trailing boundary observations, so data used for fitting differ among models.
- Legacy Girsanov scores are not comparable discrete-observation AICs; avoid using them to rank models.
- The manuscript describes Milstein integration, while the current code uses exact transformed transitions for Gompertz and von Bertalanffy and log-state Euler–Maruyama for logistic. `visualization/manuscript_figure.tex` is proposed text, not a modification to the separate paper.

## Suggested next task

For manuscript model comparison, substantiate a measurement-error range and repeat the pooled fits at finer resolution, particularly when process diffusion is small or score differences are modest. The logistic simulation used for the existing figures still needs its own step-refinement study.
