# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2027-01-01

### Added

- [`chronometry`](src/chronometry.qvr.md) defines the `Duration` family of exact, censored and missing latencies with `status` and `positive`, the signatures `LatencyLaw` and `RecordedLatency`, and the functor `Recorded`, which gives a latency law the program that observes a time under it with a censoring code. `censoring` returns the time, the upper bound and the code with which a duration is observed, as a `Censoring` record, and `admissible` decides whether a scorer accepts that record. `record_laws` checks that a recording weighs a time by the density or the mass of its law.
- [`chronometry.events`](src/chronometry/events.qvr.md) scores a duration under any recorded law. `score` returns the log density of an exact time, the log probability of a censored one, zero for a missing one, or an `observation.Problem`, and `lognormal` is `score` for the log-normal law. `observed_lognormal` scores an array of exact times, and `observed_lognormal_joint` returns the weight of the plate `lognormal_times`.
- [`chronometry.laws`](src/chronometry/laws.qvr.md) provides the log-normal, ex-Gaussian, Wald, gamma and Weibull laws as `LogNormalLaw`, `ExGaussianLaw`, `Wald`, `GammaLaw` and `WeibullLaw`, each the recording of an exported family module.
- [`chronometry.choice`](src/chronometry/choice.qvr.md) scores choices with the built-in `Categorical` and `Bernoulli` families. `choice` scores a choice among several alternatives from a vector of logits as the weight of the program `chosen`, and `bernoulli_logit` scores binary outcomes from logit predictors, with `bernoulli_logit_joint` the weight of the plate `binary_outcomes`.
- [`chronometry.races`](src/chronometry/races.qvr.md) scores an independent race of latency laws. `score` returns the joint log likelihood of a `Record`, either the winner and its finishing time or a deadline that no clock reached, as the weight of the program `clocks`, which runs the program `clock` at the law of each clock. The functor `Race` states a race of clocks that share one law as a plate. For clocks with separate parameters, `Races` takes any `LatencyLaw` and `PlatedRaces` takes a `PlatedLatency` that constructs the laws together. `GammaPlate` and `WeibullPlate` implement this signature.
- [`chronometry.composition`](src/chronometry/composition.qvr.md) provides the functors `Shifted`, `Selected` and `Contaminated`, which compose a latency law with a delay, a selection window and a contaminant mixture.

## Lineage

- Pending, unreleased. Package derivation that splits `@aaronstevenwhite.io/parser_linking/response_models` 0.1.0 among five packages of this workspace, each at 0.1.0: `@quivers.dev/timeseries/chronometry` and `convolution`, `observation`, `electrophysiology`, `fmri`. The claim is declared with the first release of the workspace and no record exists yet, so this entry does not map the modules of `response_models` to their destinations. The [workspace changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/CHANGELOG.md#lineage) lists the related claims.
