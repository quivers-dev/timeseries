# Chronometry

Response times and choices are the most common data of behavioral experiments, and models differ in how they relate the two. `chronometry` scores both in [QVR](https://quivers.dev/reference/qvr/) programs. It provides distributions of latencies, likelihoods for latencies that were censored or not recorded, a softmax likelihood for choices, and independent races that score a choice and its latency jointly.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

The package requires Quivers 0.99 or later with its `layers` extra, and it depends on its sibling [`observation`](../observation/README.md) for the `Problem` type. In a checkout of this workspace, set the `chronometry` dependency of your project to the path of this package and run `qvr lock`. `qvr add chronometry` resolves the package from the index only once a workspace release that contains it has been published.

A module then imports the records with `import chronometry as C` and a scorer with, for instance, `import chronometry.events as E`. The [first worked example](src/chronometry/examples/duration_support.qvr.md) is a runnable test of the check that a duration is positive.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory that contains your project's `qvr.toml`. The block below gives the two commands.

```sh
python -m pip install 'quivers[layers]>=0.99'
qvr add chronometry
```

## Interface

The package has two principal abstractions. A `Duration` records what is known about a latency: its exact value, a bound on one or both sides, or nothing. A `LatencyLaw` is a module with a parameter type, a validity check and a function from parameters to a distribution on the real line.

A `RecordedLatency` adds the operation `record`, which observes a time under the law with a censoring code, and the functor `Recorded` gives every latency law that operation. `chronometry.events.score` takes any recorded law and any duration and returns a log density for an exact time or a log probability for a censored one. The functors of `chronometry.composition` take a law and return a law, so that delays, selection windows and lapses compose with every family.

Every exported function is pure, with the empty effect row `!{}`, except `record`, which has the score effect. The scorers `events.score`, `events.lognormal`, `choice` and `races.score` return a `Result` whose error is a `Problem` of `observation`: `InvalidParameters`, `InvalidObservation` or `NoAlternatives`, in the order that each module states. `races.score` takes distributions directly and does not validate their parameters.

The vector functions `observed_lognormal` and `bernoulli_logit` check nothing and return one score per element, and `observed_lognormal_joint` and `bernoulli_logit_joint` return the joint score of the same arrays. The `run` of each of the functors `Race`, `Races` and `PlatedRaces` returns the weight of a race whose clocks share a law or a family, and it checks nothing either.

The package also exports the programs whose weights these functions return: `lognormal_times`, `chosen`, `binary_outcomes`, `clock`, `clocks`, and the plate `race` of each of the three race functors. A client reads the weight of one of these programs by handling its score effect, as the modules do with `weigh` of `std.weights`.

The client chooses the family, the composition and the unit of time. An exact time contributes a density, whose value depends on that unit, so likelihoods are comparable across models only when the times are in the same unit.

The table lists the public modules, in manifest order, with their exports and the quantity that each computes.

| Module | Provides | Mathematical content |
|---|---|---|
| [`chronometry`](src/chronometry.qvr.md) | `Duration`, `LatencyLaw`, `RecordedLatency`, `Recorded`, `positive`, `Censoring`, `censoring`, `admissible`, `status`, `record_laws` | exact, censored, and missing durations; the agreement of a recording with its law |
| [`chronometry.events`](src/chronometry/events.qvr.md) | `score`, `lognormal`, `observed_lognormal`, `observed_lognormal_joint`, `lognormal_times` | densities for exact times and tail probabilities for censored ones |
| [`chronometry.laws`](src/chronometry/laws.qvr.md) | `LogNormalLaw`, `ExGaussianLaw`, `Wald`, `GammaLaw`, `WeibullLaw`, and the families `LogNormalFamily`, `ExGaussianFamily`, `WaldFamily`, `GammaFamily`, `WeibullFamily` that they record | five families of latency distributions |
| [`chronometry.choice`](src/chronometry/choice.qvr.md) | `choice`, `bernoulli_logit`, `bernoulli_logit_joint`, `chosen`, `binary_outcomes` | softmax choice over the alternatives offered on a trial |
| [`chronometry.races`](src/chronometry/races.qvr.md) | `score`, `Record`, `Finish`, `Deadline`, `clock`, `clocks`, `Race`, `Races`, `PlatedLatency`, `GammaPlate`, `WeibullPlate`, `PlatedRaces` | the joint law $f_i(t) \prod_{j \neq i} S_j(t)$ of an independent race |
| [`chronometry.composition`](src/chronometry/composition.qvr.md) | `Shifted`, `Selected`, `Contaminated` | nondecision delay, conditioning on a window, and lapse mixtures |

[`observation`](../observation/README.md) combines these likelihoods in mixtures. In the Process models workspace, [`accumulators`](https://github.com/aaronstevenwhite/process-models/tree/v0.1.0/packages/accumulators) scores choices and latencies under diffusion and linear ballistic accumulator models, and [`reading`](https://github.com/aaronstevenwhite/process-models/tree/v0.1.0/packages/reading) applies the likelihoods of this package to fixations and self-paced reading.

## Examples

- [Support for elapsed time](src/chronometry/examples/duration_support.qvr.md) checks which elapsed times a continuous duration likelihood can score. `positive` accepts one second and refuses zero.

## Checks

Run `qvr ci source --member chronometry` at the workspace root to stage the sibling dependency and run this package's tests. With a lockfile in this package directory, `qvr test --no-cache src` runs the same tests.

The tests evaluate each scorer on fixed inputs in `float64` and compare the result with a closed form to an absolute tolerance of $10^{-12}$: log-normal and Weibull tail probabilities and a log-normal density in `events`, the agreement of `choice` with `bernoulli_logit` in `choice`, a shifted, a selected and a contaminated log-normal law in `composition`, and a race of two exponential clocks in `races`. They also check which `Problem` each invalid input produces. The ex-Gaussian, Wald and gamma laws are compared with their closed forms in `laws`, where each law's `valid` check is also run on zero, negative, infinite and undefined parameters. A second test in `races` scores an exponential clock against a Weibull clock. For clocks with separate parameters, the checks compare `Races` and `PlatedRaces` with the fold over a list of gamma or Weibull laws, with `Race` when one parameter record is repeated, and with the closed form for 400 exponential clocks.

Properties over listed values check the rest. `record_laws` is run on the five recorded laws and on the three recorded compositions, and a test checks that it fails for a recording that scores one censoring code as another. Two further properties check that `status` returns the code of `censoring` and that `events.score` refuses exactly the records that are not `admissible`.

Left, right and interval records under the log-normal law are compared with the normal distribution function of the log time, the `Bernoulli` and `Categorical` scores with their closed forms, the log-normal law with the exponential image of the normal law, and a race of identical clocks with its plate. These comparisons allow between $10^{-9}$ and $10^{-12}$ relative to one plus the magnitude of the reference, as each module states. Two seeded tests in `events` draw log-normal latencies, and the second requires three statistics of 2000 draws to lie within four standard errors of their expected values.

A host check, `checks/test_law_constants.py`, recomputes the expected constants of the tests in `laws` and of the race between two families in `races` with Python's `math` module. It restates those constants and does not read them from the pages.

## Versions

The package is at version 0.1.0, its initial development version, and supports Quivers 0.99 or later. No workspace release that contains it has been published. The [changelog](CHANGELOG.md) records the changes in each version.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder, and the package contains no separately licensed material.
