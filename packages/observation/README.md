# Observation

A model of a recording specifies how the data vary around its predictions as well as what the predictions are. `observation` provides likelihoods for this part of a model in [QVR](https://quivers.dev/reference/qvr/) programs. It scores series of serially correlated residuals in which samples may be missing and the recording may have breaks, and it combines the likelihoods that alternative explanations assign to a whole response.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

The package requires Quivers 0.91 or later with its `layers` extra and has no sibling dependencies. In a checkout of this workspace, set the `observation` dependency of your project to the path of this package and run `qvr lock`. `qvr add observation` resolves the package from the index only once a workspace release that contains it has been published.

A module then imports the mixture with `import observation as O` and the series likelihoods with `import observation.series as S`. The [first worked example](src/observation/examples/residual_scale.qvr.md) is a runnable test of the check that a Gaussian scale is positive and finite.

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory that contains your project's `qvr.toml`. The block below gives the two commands.

```sh
python -m pip install 'quivers[layers]>=0.91'
qvr add observation
```

## Interface

The package has two kinds of likelihood. `mixture` takes vectors of log weights and log likelihoods over discrete alternatives and returns the log likelihood of the response with the alternative summed out. The series likelihoods take a vector of residuals, a mask `observed` that marks the recorded samples and a mask `first` that marks the start of each segment, and they return the log density of the observed residuals with the missing ones integrated out.

Every function is pure, with the empty effect row `!{}`. `mixture`, `gaussian_ar1` and `gaussian_iid` check their arguments and return a `Result` whose error is a `Problem`: `InvalidParameters`, `InvalidObservation` or `NoAlternatives`. The module-level models (`Iid`, `Ar1`, `Ar`, `Arma11`, `Student`) implement the `SeriesNoise` signature, whose `log_density` returns a bare real, and so a client calls `valid` on the parameters first. `gaussian_ar1_log_scores`, `normal` and `gaussian_innovation` check nothing.

The Gaussian models also implement `ConditionalSeriesNoise`, because their masked densities are marginals of one joint law. `Student` does not, for the reason given in its section. The client chooses the noise model, supplies the masks and decides how a reported problem is handled.

The table lists the public modules with their exports and the quantity that each computes.

| Module | Provides | Mathematical content |
|---|---|---|
| [`observation`](src/observation.qvr.md) | `mixture`, `Problem` | normalized mixtures of whole responses, $\log p(y) = \log \sum_a e^{\omega_a + \ell_a} - \log \sum_a e^{\omega_a}$ |
| [`observation.series`](src/observation/series.qvr.md) | `gaussian_ar1`, `gaussian_iid`, `gaussian_ar1_log_scores`, `normal`, `positive_sd`, `gaussian_innovation`, `conditional_from_marginals`, `Iid`, `Ar1`, `Student`, `SeriesNoise`, `ConditionalSeriesNoise`, `Innovations` | Gaussian AR(1) marginal and conditional densities with missing samples and segment restarts; the names of the two modules below are exported again from this one |
| [`observation.series.interface`](src/observation/series/interface.qvr.md) | `SeriesNoise`, `ConditionalSeriesNoise`, `Innovations`, `conditional_from_marginals`, `Iid`, `positive_sd` | signatures for masked, conditional and innovation scoring, and the independent Gaussian model |
| [`observation.series.student`](src/observation/series/student.qvr.md) | `Student` | a Student law on the standardized prediction errors of a model that exposes them |
| [`observation.series.arma`](src/observation/series/arma.qvr.md) | `Ar`, `Arma11` | stationary AR(p) and ARMA(1,1) noise scored by a Kalman filter over a companion state |

### Related packages

[`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes predicted responses, [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) and [`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provide noise models for particular recordings, and [`chronometry`](https://github.com/quivers-dev/timeseries/tree/main/packages/chronometry) scores choices and durations.

[MIT license](LICENSE) · [References](src/observation.qvr.md#package-references) · [Changelog](CHANGELOG.md)

## Examples

- [Checking a Gaussian residual scale](src/observation/examples/residual_scale.qvr.md) checks which scales can define a Gaussian residual density. `positive_sd` accepts a standard deviation of one and refuses zero.

## Checks

Run `qvr ci source --member observation` at the workspace root to check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the same literate tests. These compare each likelihood with a value worked by hand in `float64` to an absolute tolerance of $10^{-12}$, apart from two Student tests: one compares a score at $10^8$ degrees of freedom with the Gaussian score to within $10^{-6}$, and one compares the two branches of the normalizing constant to within $10^{-10}$. The Student density is also compared with its closed forms at one and three degrees of freedom. They also check which `Problem` each invalid input produces and in which order.

Run `python -m pytest -q checks` in this package directory for the host checks, which need PyTorch and pytest beside Quivers. `checks/test_derivatives.py` compares values and derivatives with computations written directly in PyTorch, to absolute and relative tolerances of $10^{-12}$. The mixture is compared at five inputs with the same expression in `torch.logsumexp`, and two tied alternatives are required to receive derivative $1/2$ each. `gaussian_ar1` is compared at five patterns of masks and segment starts with the Gaussian density of the observed samples under the dense stationary covariance, a computation that shares no code with the recursion. All of those cases use a zero mean. Two further checks compare the mixture and both of its gradients with exact sums computed by `math.fsum`, and `gaussian_ar1` with nonzero means, including its gradient in the mean, with the dense covariance.

## Versions

The package is at version 0.1.0, its initial development version, and supports Quivers 0.91 or later. No workspace release that contains it has been published. The [changelog](CHANGELOG.md) records the changes in each version.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder, and the package contains no separately licensed material.
