# Observation

A model of a recording says how the data vary around its predictions as well as what the predictions are. `observation` provides likelihoods for this part of a model in [QVR](https://quivers.dev/reference/qvr/) programs. It scores series of correlated residuals, with missing samples and breaks in the recording, and it combines the likelihoods of alternative explanations of a whole response.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `observation` dependency to the path of this package before running `qvr lock`. Import `observation` in a QVR module. The [first worked example](src/observation/examples/residual_scale.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`observation`](src/observation.qvr.md) | `mixture`, `Problem` | normalized mixtures of whole responses, $\log p(y) = \log \sum_a e^{\omega_a + \ell_a} - \log \sum_a e^{\omega_a}$ |
| [`observation.series`](src/observation/series.qvr.md) | `gaussian_ar1`, `gaussian_iid`, `gaussian_ar1_log_scores`, `Iid`, `Ar1`, `Student`, `SeriesNoise`, `ConditionalSeriesNoise`, `Innovations` | Gaussian marginal and conditional densities with missing samples and segment restarts, and masked densities with Student innovations |
| [`observation.series.arma`](src/observation/series/arma.qvr.md) | `Ar`, `Arma11` | stationary AR(p) and ARMA(1,1) noise scored by a Kalman filter over a companion state |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add observation
```

### Related packages

[`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes predicted responses, [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) and [`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provide noise models for particular recordings, and [`chronometry`](https://github.com/quivers-dev/timeseries/tree/main/packages/chronometry) scores choices and durations.

[MIT license](LICENSE) · [References](README.md) · [Changelog](CHANGELOG.md)

## Examples

- [Checking a Gaussian residual scale](src/observation/examples/residual_scale.qvr.md) Gaussian residuals have positive standard deviation. A zero scale cannot define that density.

## Checks

Run `qvr ci source --member observation` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks. Run `python -m pytest -q checks` in this package for the host checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
