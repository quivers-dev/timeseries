# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-30

### Added

- [`population`](src/population.qvr.md) re-exports the three modules below under one import.
- [`population.summary`](src/population/summary.qvr.md) combines participant estimates with known sampling variances. `summary` returns the precision-weighted mean and its variance under a given between-participant variance as a `Summary`, and `subject_mean` returns the partially pooled effect of one participant. `marginal_covariance` builds the covariance of estimates that share Gaussian random effects, and `fit_fixed` returns the generalized least-squares coefficients with their covariance, the residual quadratic form and the restricted log density as a `FixedFit`. The programs `random_effects` and `pooled_law` state the random-effects model with the participant effects given and with them integrated out, `fixed_law` states the Gaussian law of estimates that share random effects at given coefficients, and `pooled_log_density` returns the weight of `pooled_law`.
- [`population.frequencies`](src/population/frequencies.qvr.md) scores population model frequencies from a participant-by-model array of log evidences, treating each participant's model as an independent draw. `marginal` returns the term of one participant, `score` returns the total or the `observation.Problem` that scoring the participants in order would meet first, and the program `cohort` states the model whose weight `score` returns. `LogFrequencies` is the type of the vector of log frequencies that `cohort` returns.
- [`population.thresholds`](src/population/thresholds.qvr.md) applies the Benjamini–Hochberg step-up rule. `benjamini_hochberg` takes an array of $p$-values and a level and returns the decisions in the input order.
