# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- `population.summary`: `summary` combines participant estimates with known sampling variances under a given between-participant variance, and `subject_mean` gives the partially pooled effect of one participant.
- `population.summary`: `marginal_covariance` builds the covariance of estimates that share Gaussian random effects, and `fit_fixed` returns the generalized least-squares coefficients with the restricted log density.
- `population.frequencies`: `marginal` and `score` give the log likelihood of population model frequencies from a participant-by-model array of log evidences, treating each participant's model as an independent draw.
- `population.thresholds`: `benjamini_hochberg` applies the Benjamini–Hochberg step-up rule to an array of $p$-values and returns the decisions in the input order.
