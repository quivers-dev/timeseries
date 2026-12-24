# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- [`observation`](src/observation.qvr.md) scores a whole response under a mixture over discrete alternatives. `mixture` takes vectors of log weights and log likelihoods and returns the weight of the program `mixture_law`, and `Problem` is the error type of the checked likelihoods.
- [`observation.series`](src/observation/series.qvr.md) scores Gaussian AR(1) residuals with missing samples and segment restarts. `Ar1` states the model as the marginalized chain `ar1_law` over the entries of `ar1_entries`, `gaussian_ar1` and `gaussian_iid` score responses, means and masks with checked arguments, and `gaussian_ar1_log_scores` and `normal` give closed forms. The module exports the names of `observation.series.interface` and `observation.series.student` again.
- [`observation.series.interface`](src/observation/series/interface.qvr.md) states the `SeriesNoise` signature, whose law takes a mask of observed samples and a mask of segment starts, and `GaussianSeriesNoise`, which adds one-step predictions. `log_density` and `conditional_log_density` score any implementing module, `factorizes` and `marginal_consistent` are the two conditions on a Gaussian law, `kalman_filter_varying` and `kalman_predictions` filter a state space model with varying matrices, and `Iid`, `iid_law`, `refused_law` and `positive_sd` complete the module.
- [`observation.series.student`](src/observation/series/student.qvr.md) defines `Student`, which scores each observed residual with the program `student_law` under a Student law around the one-step prediction of a Gaussian base model.
- [`observation.series.arma`](src/observation/series/arma.qvr.md) defines `Ar`, which scores stationary Gaussian AR(p) noise with `ar_law` through a Kalman filter over a companion state, with parameters of any order held in an `ArModel`, and `Arma11`, which scores ARMA(1,1) noise with the marginalized chain `arma_law` over the entries of `arma_entries`.

## Lineage

- Pending, unreleased. Package derivation that splits `@aaronstevenwhite.io/response_models` 0.1.0 among seven packages of this workspace, each at 0.1.0: `@quivers.dev/observation` and `convolution`, `chronometry`, `electrophysiology`, `eeg`, `meg`, `fmri`. The claim is declared with the first release of the workspace and no record exists yet, so this entry does not map the modules of `response_models` to their destinations. The [workspace changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/CHANGELOG.md#lineage) lists the related claims.
