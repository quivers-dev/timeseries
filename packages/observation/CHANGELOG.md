# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- `observation`: `mixture` scores a whole response from vectors of log weights and log likelihoods, and its derivatives divide equally between tied alternatives. `Problem` is the error type of the checked likelihoods.
- `observation.series`: `gaussian_ar1` and `gaussian_iid` score Gaussian AR(1) and independent residuals from response, mean and mask vectors.
- `observation.series`: the `SeriesNoise` signature takes an observed-sample mask and a mask of stationary segment starts. `ConditionalSeriesNoise` adds exact conditional prediction, which the independent Gaussian, AR, and ARMA models implement.
- `observation.series.arma`: `Ar` and `Arma11` score Gaussian AR(p) and ARMA(1,1) noise exactly through a companion state. `Student` scores Student innovations under the observation mask of its base model.
- `observation.series.interface` states the series signatures and the independent Gaussian model, and `observation.series.student` defines `Student`. `observation.series` exports both again.
