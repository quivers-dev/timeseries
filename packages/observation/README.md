# Observation

A model of a recording specifies how the data vary around its predictions as well as what the predictions are. `observation` provides likelihoods for this part of a model in [QVR](https://quivers.dev/reference/qvr/) programs. It scores series of serially correlated residuals in which samples may be missing and the recording may have breaks, and it combines the likelihoods that alternative explanations assign to a whole response.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose tests `qvr test` runs.

## Getting started

The package requires Quivers 0.97 or later with its `layers` extra and has no sibling dependencies. In a checkout of this workspace, set the `observation` dependency of your project to the path of this package and run `qvr lock`. `qvr add observation` resolves the package from the index only once a workspace release that contains it has been published.

A module then imports the mixture with `import observation as O` and the series likelihoods with `import observation.series as S`. The [first worked example](src/observation/examples/residual_scale.qvr.md) is a runnable test of the check that a Gaussian scale is positive and finite.

Once such a release exists, install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory that contains your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.97'
qvr add observation
```

## Interface

The package has two kinds of likelihood. `mixture` takes vectors of log weights and log likelihoods over discrete alternatives and returns the log likelihood of the response with the alternative summed out. The series likelihoods take a vector of residuals, a mask `observed` that marks the recorded samples and a mask `first` that marks the start of each segment, and they return the log density of the observed residuals with the missing ones integrated out.

Each likelihood is stated as a program and scored by its weight. The exported programs are `mixture_law`, `iid_law`, `ar1_law`, `ar_law`, `arma_law`, `student_law` and `refused_law`, and the functions that return a score are pure, with the empty effect row `!{}`. `mixture`, `gaussian_ar1` and `gaussian_iid` check their arguments and return a `Result` whose error is a `Problem`, which is `InvalidParameters`, `InvalidObservation` or `NoAlternatives`.

The models `Iid`, `Ar1`, `Ar`, `Arma11` and `Student(E)` implement the `SeriesNoise` signature, which asks for a type of parameters, a check `valid` and a program `law`. `log_density` returns the weight of that law as a bare real, which is $-\infty$ at parameters that `valid` refuses, and so a client that must tell the two cases apart calls `valid` first. `gaussian_ar1_log_scores` and `normal` check nothing.

The Gaussian models also implement `GaussianSeriesNoise`, which adds the mean and the standard deviation of each one-step prediction. Their masked densities are marginals of one joint law, so `conditional_log_density` scores held-out residuals given others under any of them. `Student` does not implement it, for the reason given in its module. The client chooses the noise model, supplies the masks and decides how a reported problem is handled.

The table lists the public modules with their exports and the quantity that each computes.

| Module | Provides | Mathematical content |
|---|---|---|
| [`observation`](src/observation.qvr.md) | `mixture`, `mixture_law`, `Problem` | normalized mixtures of whole responses, $\log p(y) = \log \sum_a e^{\omega_a + \ell_a} - \log \sum_a e^{\omega_a}$ |
| [`observation.series`](src/observation/series.qvr.md) | `gaussian_ar1`, `gaussian_iid`, `gaussian_ar1_log_scores`, `normal`, `Ar1`, `ar1_law`, `ar1_entries` | Gaussian AR(1) densities with missing samples and segment restarts, scored as a marginalized chain; the names of the two modules below are exported again from this one |
| [`observation.series.interface`](src/observation/series/interface.qvr.md) | `SeriesNoise`, `GaussianSeriesNoise`, `log_density`, `conditional_log_density`, `factorizes`, `marginal_consistent`, `kalman_filter_varying`, `kalman_predictions`, `Iid`, `iid_law`, `refused_law`, `positive_sd` | signatures for the law of a series and for its one-step predictions, masked and conditional log densities, the two conditions on a Gaussian law, a Kalman filter with varying matrices, and the independent Gaussian model |
| [`observation.series.student`](src/observation/series/student.qvr.md) | `Student`, `student_law` | a Student law on the standardized prediction errors of a Gaussian model, around its one-step predictions |
| [`observation.series.arma`](src/observation/series/arma.qvr.md) | `Ar`, `Arma11`, `ArModel`, `ar_law`, `arma_law`, `arma_entries` | stationary AR(p) noise scored by a Kalman filter over a companion state, and ARMA(1,1) noise scored as a marginalized chain over the residual and its innovation |

Related packages cover the rest of a model of a recording. [`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes predicted responses, [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) and [`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provide noise models for particular recordings, and [`chronometry`](https://github.com/quivers-dev/timeseries/tree/main/packages/chronometry) scores choices and durations.

## Examples

- [Checking a Gaussian residual scale](src/observation/examples/residual_scale.qvr.md) checks which scales can define a Gaussian residual density. `positive_sd` accepts a standard deviation of one and refuses zero.

## Checks

Run `qvr ci source --member observation` at the workspace root to check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the same literate tests. The tests compare each likelihood with a value worked by hand in `float64` to an absolute tolerance of $10^{-12}$, apart from one Student test, which compares a score at $10^8$ degrees of freedom with the Gaussian score to within $10^{-6}$. The Student density is also compared with its closed forms at one and three degrees of freedom. The tests also check which `Problem` each invalid input produces and in which order, and that `Iid`, `Ar1`, `Ar` and `Arma11` score $-\infty$ at parameters that their `valid` refuses.

The properties compare each law with an independent computation at seeded draws of residuals and masks. The AR(1) and ARMA(1,1) chains must have the log likelihood of the standard library's Kalman filter over the same matrices, and the Student law must equal the sum of Student log densities around the predictions of the autoregression. `factorizes` and `marginal_consistent` are run at `Iid`, `Ar1`, `Ar` and `Arma11`, and a test of the interface shows that both reject a model whose predictions disagree with its law.

Run `python -m pytest -q checks` in this package directory for the host checks, which need PyTorch and pytest beside Quivers. `checks/test_derivatives.py` compares values and derivatives with computations written directly in PyTorch, to absolute and relative tolerances of $10^{-12}$. `test_mixture_matches_logsumexp` compares the mixture at five inputs with the same expression in `torch.logsumexp`, and `test_tied_alternatives_share_the_derivative` requires two tied alternatives to receive derivative $1/2$ each. `test_mixture_matches_exact_sums` compares the mixture and both of its gradients at the same five inputs with exact sums computed by `math.fsum`.

`test_gaussian_ar1_matches_the_dense_covariance` compares `gaussian_ar1` at five patterns of masks and segment starts with the Gaussian density of the observed samples under the dense stationary covariance, a computation that shares no code with the chain. All of those cases use a zero mean. `test_gaussian_ar1_with_a_mean_matches_the_dense_covariance` makes the same comparison at two patterns with nonzero means and includes the gradient in the mean.

## Versions

The package is at version 0.1.0, its initial development version, and supports Quivers 0.97 or later. No workspace release that contains it has been published. The [changelog](CHANGELOG.md) records the changes in each version.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder, and the package contains no separately licensed material.
