# Assistant handoff

Last updated: 2026-12-28. Update this record when work is handed between assistants; verify the files and rerun relevant checks rather than assuming this record is current.

## Resuming on another machine (2026-12-28)

Assistant conversations don't move between laptops. This file is the record. On the new machine:

```bash
git clone https://github.com/SaulDiazInfante/water-kefir-sde-analysis.git
cd water-kefir-sde-analysis
git switch refinement-studies   # skip once PR #1 is merged into main
make test && make plot   # needs gfortran, Python 3, rsvg-convert
```

Then tell the assistant: "Read AGENTS.md, README.md and docs/ASSISTANT_HANDOFF.md, then continue from the open items."

`outputs/` is gitignored and was not transferred. The archived directories named below (`run_*`, `comparison_iKxqPQ`, `comparison_S5yquD`) exist only on the original laptop. Regenerate them with `make plot` and `make r2` (use `MEASUREMENT_SD=0.5`/`2` for the other SDs). Copy them by hand only if exact archived files are needed.

Status of the ranked open items after the 2026-12-28 session (branch `refinement-studies`):
1. Logistic step refinement: **done**. `make refine` (`refine_logistic.f90`); table in the README. Production still uses 16 substeps. Open decision for Saul: raise `logistic_substeps` in `src/simulation.f90` (128 recommended). That changes the random stream and the logistic and von Bertalanffy figures. `write_run_metadata` in `src/data_io.f90` hardcodes 16 and must change with it.
2. Pooled fits at finer resolution: **done** for SD 0.2, 0.35, 0.5, 1, 2 g/L with an independent method (`studies/kernel_likelihood.py`); table in the README. The default `compare_models` grid is not converged, and `make r2` still uses it. The measurement-SD range is **still open**: it needs the measurement protocol, see the README.
3. Fernando onboarding: source URL filled in. His GitHub username is still a placeholder.
4. Milstein wording: the draft in `visualization/manuscript_figure.tex` already describes the methods used, and now reports the refinement results and quadrature-based R². The separate manuscript repository still needs the replacement.

## Current state

The standalone Fortran program fits three stochastic growth models to the bundled three-trial water-kefir dataset and generates simulated mean paths and pointwise intervals. Modules are separated into data input, numerical utilities, estimation, and simulation. The analysis writes `outputs/run_.../analysis_results.csv` with one row per model and time, `outputs/run_.../simulation_paths.csv` with 450,000 per-path records, `outputs/run_.../trial_estimates.csv`, and `outputs/run_.../run_metadata.csv`; the Python visualization reads it and overlays all model predictions on shared axes as SVG; `make plot` additionally exports vector PDF and 300 dpi PNG via `rsvg-convert`. Q–Q diagnostics and `innovations.csv` use averaged estimates; the von Bertalanffy boundary transition is omitted rather than clipped.

`compare_models.f90` and `src/comparison_likelihood.f90` implement a pooled conditional comparison on the original g/L scale. Each trial is initialized at its first observation. All three models score the same 42 follow-up measurements with independent additive Gaussian measurement errors. The assumed measurement SD is supplied explicitly. Rate, diffusion, and capacity are jointly fitted within each candidate, with approximate AIC reported for interior, converged fits. Von Bertalanffy latent biomass stays below its capacity and measurements may exceed that capacity. The comparison runs independently of the plots. See the README and proposed manuscript text for the model and discretization.

`make r2` generates a new comparison directory containing `r_squared.csv` and `likelihood.csv`, and prints the R² CSV. The default measurement SD is 1 g/L, configurable with `MEASUREMENT_SD`. `compare_models --r2-output FILE` also supports a direct output path. The scores use the one-step-ahead means and a grand-mean baseline on the same 42 follow-up measurements. Parameters are fitted to the full dataset. The R² function and optional predictive means live in `src/comparison_likelihood.f90`. The proposed manuscript fragment discusses the default-grid model differences and their in-sample interpretation.

## Last verified

2026-12-28, GNU Fortran 16.2.0 (Homebrew), macOS arm64: all parts of `make test` passed with no compiler warnings. Moving the logistic step into `advance_log_em` left `simulation_paths.csv`, `analysis_results.csv`, and `trial_estimates.csv` byte-identical to the preceding run. `make plot` passed after installing `librsvg` with Homebrew; the figures are in `outputs/run_20261228_142557_146_0001`. The refinement run is `outputs/refinement_HNXV5x`. Kernel-likelihood tests need numpy and are skipped without it.

Earlier record, GNU Fortran 12.3.0:

GNU Fortran 12.3.0: `make test` and `make plot` passed on 2026-12-09. Compilation emitted warnings for unused legacy routines. The plot overlays three color- and marker-coded model curves with conditional intervals. CSV exports were checked by recomputing mean and 2.5%/97.5% nearest-rank quantiles from saved paths, including a nondefault time spacing. The von Bertalanffy band was corrected from 10%/90% to 2.5%/97.5%. Each analysis creates a unique timestamped directory; explicitly rerendering an existing run overwrites its figures and innovations CSV.

For the common-observation fit, `make -B -j4 test` and `make plot` passed with the same compiler. The new test checks two-interval densities against independent Gaussian quadrature, sensitivity to an above-capacity measurement, and the small-diffusion limit of positive-growth logistic. The latter check needed a finer grid due to numerical spreading at low diffusion. The latest figures are under `outputs/run_20261209_175132_285_0001`. The raw CSV still hashes to Git blob `4ece3afbc41c0d88d4f9507c7b91343083014a84`.

Example fits are saved under `outputs/comparison_iKxqPQ`. The default grid was run for assumed SDs of 0.5, 1, and 2 g/L. At SD 1 g/L the refit with 120 cells per unit, 256 steps, and one unit of padding gave approximate AICs 159.98, 156.47, and 168.70 in Gompertz, logistic, and von Bertalanffy order. Reevaluating the default fit parameters (rounded to 6–8 significant digits) with 480 cells per unit, 2048 steps, and one unit of padding changed log likelihood by about −1.54, +1.08, and −0.05, respectively. The 480-cell run evaluated fixed fits without reoptimizing them. These are sensitivity results with an uncalibrated measurement SD. The likelihood calculation uses no random numbers; cross-compiler agreement has not been tested.

For the R² addition, `make test` and `make plot` passed. Tests compare the forecast means against analytic Gaussian quadrature, verify that the last observation cannot change its own prediction, and check perfect, baseline, negative, and undefined R². Python independently recomputed the aggregate from the 126 observation–prediction pairs under the archived default-grid fits for measurement SD 1 g/L. The latest plot run is `outputs/run_20261209_180231_935_0001`.

The `make r2` target passed and wrote `outputs/comparison_S5yquD`. Its printed table matches its R² CSV, and both generated CSV tables match the archived default-grid results. `make test`, `make plot`, and a LaTeX compile of the updated manuscript fragment passed. The latest plot run is `outputs/run_20261209_180633_255_0001`.

## Scientific issues still open

- Gompertz's unrestricted AR plug-in fit is not the constrained MLE of the simulated fixed-K SDE.
- The logistic simulation at 16 substeps has discretization error (up to 0.16 g/L in the mean, 0.26 g/L in the upper band) above its Monte Carlo error; see `make refine`.
- The default `compare_models` grid adds numerical diffusion; do not report its likelihoods, AICs, or R² as converged.
- The measurement SD is uncalibrated. Trials 1 and 2 have the identical value 44.0392 at 84 h, and between-trial SD is only about 0.05 g/L at 12 and 24 h; confirm how the replicates were obtained.
- The von Bertalanffy estimator omits trailing boundary observations, so data used for fitting differ among models.
- Legacy Girsanov scores are not comparable discrete-observation AICs; avoid using them to rank models.
- The manuscript describes Milstein integration, while the current code uses exact transformed transitions for Gompertz and von Bertalanffy and log-state Euler–Maruyama for logistic. `visualization/manuscript_figure.tex` is proposed text, not a modification to the separate paper.

- The simulated von Bertalanffy lower band falls slightly below 0 g/L at 24 h. The model's noise, sigma (1-X), does not keep X positive.
- The figures use averaged per-trial estimates, while the AIC and R² comparison uses pooled fits with measurement error. The two describe different fits (logistic diffusion 0.0266 against 0.0079 per sqrt hour at SD 1 g/L).

## Start here next session

Work is on `refinement-studies`, open as [PR #1](https://github.com/SaulDiazInfante/water-kefir-sde-analysis/pull/1) into `main`. Check whether it has been merged first.

Needed from Saul:
1. How the three trials were obtained and the measurement error of the method. This sets the measurement SD.
2. Whether to raise the logistic simulation from 16 to 128 substeps (recommended).
3. Whether to redraw the figures from the pooled fits (recommended, after 1).
4. Fernando's GitHub username for `docs/FERNANDO_ONBOARDING.md`.

Can proceed without those answers: make `make r2` report converged values, since it still uses the default grid.

After the answers: refit at the chosen SD, apply 2 and 3 together, run `make test` and `make plot`, and update the README and `visualization/manuscript_figure.tex`. The Milstein text in the separate manuscript repository also needs replacing; edit that repository only if Saul asks.
