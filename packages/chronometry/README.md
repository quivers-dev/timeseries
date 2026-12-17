# Chronometry

Response times and choices are the most common data of behavioral experiments, and models differ in how they relate the two. `chronometry` scores both in [QVR](https://quivers.dev/reference/qvr/) programs. It provides distributions of latencies, likelihoods for latencies that were censored or not recorded, and independent races that score a choice and its latency together.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add chronometry
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`chronometry`](chronometry.qvr.md) | `Duration`, `LatencyLaw`, `status` | exact, censored, and missing durations |
| [`chronometry.laws`](chronometry/laws.qvr.md) | `LogNormalLaw`, `ExGaussianLaw`, `Wald`, `GammaLaw`, `WeibullLaw` | five families of latency distributions |
| [`chronometry.events`](chronometry/events.qvr.md) | `score`, `lognormal`, `observed_lognormal` | densities for exact times and tail probabilities for censored ones |
| [`chronometry.composition`](chronometry/composition.qvr.md) | `Shifted`, `Selected`, `Contaminated` | nondecision delay, conditioning on a window, and lapse mixtures |
| [`chronometry.choice`](chronometry/choice.qvr.md) | `choice`, `bernoulli_logit` | softmax choice over the alternatives offered on a trial |
| [`chronometry.races`](chronometry/races.qvr.md) | `score`, `Finish`, `Deadline` | the joint law $f_i(t) \prod_{j \neq i} S_j(t)$ of an independent race |

## Related packages

[`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) combines these likelihoods in mixtures. [`accumulators`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/accumulators) scores choices and latencies under diffusion and linear ballistic accumulator models, and [`reading`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/reading) applies the likelihoods of this package to fixations and self-paced reading.

[MIT license](LICENSE) · [Changelog](CHANGELOG.md)
