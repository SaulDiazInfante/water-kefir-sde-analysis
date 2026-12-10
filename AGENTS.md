# Shared project guidance for Codex and Gemini

Read `README.md` and `docs/ASSISTANT_HANDOFF.md` before substantial work. Preserve user changes and the raw CSV. The latter is an immutable copy of the upstream data; record provenance if it is ever replaced at the user's request.

## Project and checks

- `three_real_ferme.f90` orchestrates the analysis. Fortran modules in `src/` handle input, numerical utilities, estimation, and simulation. `visualization/` generates manuscript figures; tests are in `tests/`.
- Run `make test` after code changes and `make plot` when changes affect analysis or figures. Report failures and compiler warnings. `make plot` needs gfortran, Python 3, and `rsvg-convert`; it creates a new timestamped run directory under `outputs/`.
- Update the README and proposed manuscript text if a change affects numerical methods, assumptions, units, or figure interpretation. Do not edit or publish the separate manuscript repository unless requested.
- Preserve reproducibility and identify whether results depend on compiler/runtime. Do not treat a fixed random seed as proof of numerical accuracy.

## Scientific safeguards

- The Gompertz and von Bertalanffy simulations use exact transformed transitions; logistic uses Euler–Maruyama on the log state with 16 substeps per observation interval. Keep the Itô correction and state assumptions explicit. Study convergence before claiming discretization accuracy.
- The Gompertz fit is an unrestricted AR plug-in, not the constrained MLE for the simulated fixed-K SDE. Logistic estimation uses discrete approximations. The von Bertalanffy fit omits trailing boundary observations when normalization reaches one. Avoid presenting these as a pooled or common-data fit.
- Legacy Girsanov scores are not comparable discrete-observation AICs across the models. Do not rank models with those scores; develop a common-data likelihood and boundary/observation model before claiming an AIC comparison.
- Prediction bands are pointwise Monte Carlo intervals conditional on averaged estimates and a fixed initial value; they do not include parameter uncertainty or imply simultaneous coverage.
- Test scientific changes against independent analytic results, synthetic data, or refinement studies as appropriate. Distinguish evidence from assumptions and avoid silent changes to the modeled SDE.

## Handoff

For multi-session or multi-assistant work, update `docs/ASSISTANT_HANDOFF.md` with the current task, changed files, checks actually run, limitations, and the next action. Keep it concise and factual. One assistant edits a given file at a time; review the current files and any other assistant's changes before editing. Do not assume that assistant conversations share context.
