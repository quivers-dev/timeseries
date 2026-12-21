# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- `chronometry` and `chronometry.events`: the `Duration` record and `score` give the log likelihood of an exact, censored, or missing latency under any `LatencyLaw`.
- `chronometry.laws`: log-normal, ex-Gaussian, Wald, gamma, and Weibull laws.
- `chronometry.choice`: `bernoulli_logit` scores binary choices from logit predictors, and `choice` scores a choice among several alternatives from a vector of logits with a log-sum-exp normalizer.
- `chronometry.composition`: `Shifted`, `Selected`, and `Contaminated` compose a latency law with a delay, an observation window, and a contaminant mixture.
- `chronometry.races`: `score` gives the joint log likelihood of an independent race of latency laws, from the winner and its finishing time or from a deadline that no clock reached.
