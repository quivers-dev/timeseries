# Chronometry

Response times and choices are the most common data of behavioral experiments, and models differ in how they relate the two. `chronometry` scores both in [QVR](https://quivers.dev/reference/qvr/) programs. It provides distributions of latencies, likelihoods for latencies that were censored or not recorded, and independent races that score a choice and its latency together.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `chronometry` dependency to the path of this package before running `qvr lock`. Import `chronometry` in a QVR module. The [first worked example](src/chronometry/examples/duration_support.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`chronometry`](src/chronometry.qvr.md) | `Duration`, `LatencyLaw`, `status` | exact, censored, and missing durations |
| [`chronometry.laws`](src/chronometry/laws.qvr.md) | `LogNormalLaw`, `ExGaussianLaw`, `Wald`, `GammaLaw`, `WeibullLaw` | five families of latency distributions |
| [`chronometry.events`](src/chronometry/events.qvr.md) | `score`, `lognormal`, `observed_lognormal` | densities for exact times and tail probabilities for censored ones |
| [`chronometry.composition`](src/chronometry/composition.qvr.md) | `Shifted`, `Selected`, `Contaminated` | nondecision delay, conditioning on a window, and lapse mixtures |
| [`chronometry.choice`](src/chronometry/choice.qvr.md) | `choice`, `bernoulli_logit` | softmax choice over the alternatives offered on a trial |
| [`chronometry.races`](src/chronometry/races.qvr.md) | `score`, `Finish`, `Deadline` | the joint law $f_i(t) \prod_{j \neq i} S_j(t)$ of an independent race |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add chronometry
```

### Related packages

[`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) combines these likelihoods in mixtures. [`accumulators`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/accumulators) scores choices and latencies under diffusion and linear ballistic accumulator models, and [`reading`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/reading) applies the likelihoods of this package to fixations and self-paced reading.

[MIT license](LICENSE) · [Changelog](CHANGELOG.md)

## Examples

- [Support for elapsed time](src/chronometry/examples/duration_support.qvr.md) A continuous duration likelihood requires a positive duration. The check accepts one second and refuses zero.

## Checks

Run `qvr ci source --member chronometry` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
