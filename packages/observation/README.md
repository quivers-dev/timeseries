# Observation

A model of a recording says how the data vary around its predictions as well as what the predictions are. `observation` provides likelihoods for this part of a model in [QVR](https://quivers.dev/reference/qvr/) programs. It scores series of correlated residuals, with missing samples and breaks in the recording, and it combines the likelihoods of alternative explanations of a whole response.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add observation
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`observation`](observation.qvr.md) | `mixture`, `Problem` | normalized mixtures of whole responses, $\log p(y) = \log \sum_a e^{\omega_a + \ell_a} - \log \sum_a e^{\omega_a}$ |
| [`observation.series`](observation/series.qvr.md) | `gaussian_ar1`, `gaussian_iid`, `gaussian_ar1_log_scores`, `Iid`, `Ar1`, `Student`, `SeriesNoise`, `ConditionalSeriesNoise`, `Innovations` | Gaussian marginal and conditional densities with missing samples and segment restarts, and masked densities with Student innovations |
| [`observation.series.arma`](observation/series/arma.qvr.md) | `Ar`, `Arma11` | stationary AR(p) and ARMA(1,1) noise scored by a Kalman filter over a companion state |

## Related packages

[`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes predicted responses, [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) and [`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provide noise models for particular recordings, and [`chronometry`](https://github.com/quivers-dev/timeseries/tree/main/packages/chronometry) scores choices and durations.

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
