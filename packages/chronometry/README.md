# Chronometry

Response times and choices are the most common data of behavioral experiments, and models differ in how they relate the two. `chronometry` scores both in [QVR](https://quivers.dev/reference/qvr/) programs. It provides distributions of latencies, likelihoods for latencies that were censored or not recorded, a softmax likelihood for choices, and independent races that score a choice and its latency jointly.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

The package requires Quivers 0.91 or later with its `layers` extra, and it depends on its sibling [`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) for the `Problem` type. In a checkout of this workspace, set the `chronometry` dependency of your project to the path of this package and run `qvr lock`. `qvr add chronometry` resolves the package from the index only once a workspace release that contains it has been published.

A module then imports the records with `import chronometry as C` and a scorer with, for instance, `import chronometry.events as E`. The [first worked example](src/chronometry/examples/duration_support.qvr.md) is a runnable test of the check that a duration is positive.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory that contains your project's `qvr.toml`. The block below gives the two commands.

```sh
python -m pip install 'quivers[layers]>=0.91'
qvr add chronometry
```

## Interface

The package has two principal abstractions. A `Duration` records what is known about a latency: its exact value, a bound on one or both sides, or nothing. A `LatencyLaw` is a module with a parameter type, a validity check and a function from parameters to a distribution on the real line. `chronometry.events.score` takes any law and any duration and returns a log density for an exact time or a log probability for a censored one. The functors of `chronometry.composition` take a law and return a law, so that delays, selection windows and lapses compose with every family.

Every function is pure, with the empty effect row `!{}`. The scorers `events.score`, `events.lognormal`, `choice` and `races.score` return a `Result` whose error is a `Problem` of `observation`: `InvalidParameters`, `InvalidObservation` or `NoAlternatives`, in the order that each module states. The vector functions `observed_lognormal` and `bernoulli_logit` check nothing and return one score per element. `races.score` takes distributions directly and does not validate their parameters.

The client chooses the family, the composition and the unit of time. An exact time contributes a density, whose value depends on that unit, so likelihoods are comparable across models only when the times are in the same unit.

The table lists the public modules, in manifest order, with their exports and the quantity that each computes.

| Module | Provides | Mathematical content |
|---|---|---|
| [`chronometry`](src/chronometry.qvr.md) | `Duration`, `LatencyLaw`, `positive`, `status` | exact, censored, and missing durations |
| [`chronometry.events`](src/chronometry/events.qvr.md) | `score`, `lognormal`, `observed_lognormal` | densities for exact times and tail probabilities for censored ones |
| [`chronometry.laws`](src/chronometry/laws.qvr.md) | `LogNormalLaw`, `ExGaussianLaw`, `Wald`, `GammaLaw`, `WeibullLaw` | five families of latency distributions |
| [`chronometry.choice`](src/chronometry/choice.qvr.md) | `choice`, `bernoulli_logit` | softmax choice over the alternatives offered on a trial |
| [`chronometry.races`](src/chronometry/races.qvr.md) | `score`, `Record`, `Finish`, `Deadline` | the joint law $f_i(t) \prod_{j \neq i} S_j(t)$ of an independent race |
| [`chronometry.composition`](src/chronometry/composition.qvr.md) | `Shifted`, `Selected`, `Contaminated` | nondecision delay, conditioning on a window, and lapse mixtures |

[`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) combines these likelihoods in mixtures. [`accumulators`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/accumulators) scores choices and latencies under diffusion and linear ballistic accumulator models, and [`reading`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/reading) applies the likelihoods of this package to fixations and self-paced reading.

## Examples

- [Support for elapsed time](src/chronometry/examples/duration_support.qvr.md) checks which elapsed times a continuous duration likelihood can score. `positive` accepts one second and refuses zero.

## Checks

Run `qvr ci source --member chronometry` at the workspace root to stage the sibling dependency and run this package's tests. With a lockfile in this package directory, `qvr test --no-cache src` runs the same tests.

The tests evaluate each scorer on fixed inputs in `float64` and compare the result with a closed form to an absolute tolerance of $10^{-12}$: log-normal and Weibull tail probabilities and a log-normal density in `events`, the agreement of `choice` with `bernoulli_logit` in `choice`, a shifted, a selected and a contaminated log-normal law in `composition`, and a race of two exponential clocks in `races`. They also check which `Problem` each invalid input produces. The ex-Gaussian, Wald and gamma laws are compared with their closed forms in `laws`, where each law's `valid` check is also run on zero, negative, infinite and undefined parameters. A host check, `checks/test_law_constants.py`, recomputes the expected constants with Python's `math` module.

## Versions

The package is at version 0.1.0, its initial development version, and supports Quivers 0.91 or later. No workspace release that contains it has been published. The [changelog](CHANGELOG.md) records the changes in each version.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder, and the package contains no separately licensed material.
