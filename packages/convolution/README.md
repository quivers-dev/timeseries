# Convolution

Responses to words, fixations, and stimuli overlap in time, and linear models separate them by describing the signal as a sum of kernels, one for each event. `convolution` computes the predictors of such models in [QVR](https://quivers.dev/reference/qvr/) programs. It takes timed events or held values from [`timecourse`](https://github.com/quivers-dev/timeseries/tree/main/packages/timecourse) and a basis of kernels, and it evaluates the response at the times of a recording. For a response that a linear system produces, it also gives the response at each frequency and the spectrum of the output.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `convolution` dependency to the path of this package before running `qvr lock`. Import `convolution` in a QVR module. The [first worked example](src/convolution/examples/triangular_basis.qvr.md) contains a runnable QVR test.

## Interface

The principal abstraction is the lag basis `Basis[K]`: $K$ response kernels $h_c$ of a lag in seconds, their integrals $H_c$, and bounds outside which the kernels are zero. The encoders take a basis, a stream or table of timed inputs on a metric clock, and a list of prediction times on the same clock, and they return an array of predictors with one row for each time and one column for each kernel. An event contributes the value of a kernel at its lag, and a held value contributes a difference of integrals.

No function in the package has an effect. A function that can fail returns a `Result` whose error is a `Problem`: `InvalidParameters` for a refused argument, `NonFinite` for an amplitude or result that is not finite, `Unreproducible` for a recorded resampling step that cannot be repeated on a prediction, and `TimeProblem` for a refusal from `timecourse` or `clocks`, such as prediction times on a clock of another run. The type checker establishes the number of components, prediction times, and inputs. The relation between a kernel and its integral is tested numerically at chosen lags by `basis`, and it is not proved.

The client chooses the basis and its bounds, the prediction times, and, for [`convolution.history`](src/convolution/history.qvr.md), the response function. The table below lists the public modules with their principal exports. The root module also exports the functions `triangle_value`, `box_value`, `tents_value`, `fir_value`, and `erlang_value`, which evaluate a kernel at a lag without building a basis.

| Module | Provides | Mathematical content |
|---|---|---|
| [`convolution`](src/convolution.qvr.md) | `Basis`, `Kernel`, `Problem`, `basis`, `triangle`, `box`, `tents`, `fir`, `erlang`, `stack`, `scaled`, `delayed` | response kernels $h_c$ and their integrals $H_c$ in closed form |
| [`convolution.fourier`](src/convolution/fourier.qvr.md) | `fourier`, `hann_fourier` | harmonics on a window, with and without a Hann taper |
| [`convolution.splines`](src/convolution/splines.qvr.md) | `tabulated`, `bspline` | piecewise linear tables and B-splines with integrals from splines of one higher degree |
| [`convolution.linear`](src/convolution/linear.qvr.md) | `linear_system`, `LinearResponse` | the impulse response $c^{\mathsf T} e^{A\ell} b$ and its integral over numbered or named components |
| [`convolution.encode`](src/convolution/encode.qvr.md) | `Predictor`, `encode`, `encode_points`, `encode_intervals`, `design`, `sample_points` | superposition of responses to streams of events and held values |
| [`convolution.tables`](src/convolution/tables.qvr.md) | `EventTable`, `encode_table` | the same predictors from events stored as columns |
| [`convolution.history`](src/convolution/history.qvr.md) | `History`, `history_points` | responses to events that depend on the events strictly before them |
| [`convolution.adaptation`](src/convolution/adaptation.qvr.md) | `recovery`, `causal_history` | divisive reduction of amplitude by earlier drive |
| [`convolution.filters`](src/convolution/filters.qvr.md) | `filtered`, `conditioned` | causal and zero-phase filters that restart at each segment |
| [`convolution.transfer`](src/convolution/transfer.qvr.md) | `continuous`, `discrete`, `output_spectrum` | transfer functions; $S_y = H S_u H^{*} + S_e$ |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add convolution
```

### Related packages

[`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) scores the residuals of a fitted response, and [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) provides hemodynamic bases.

[MIT license](LICENSE) · [References](README.md) · [Changelog](CHANGELOG.md)

## Examples

- [Evaluating a triangular basis function](src/convolution/examples/triangular_basis.qvr.md). What does a triangular kernel that peaks at a lag of two and ends at four return at those two lags? It returns exactly one at the peak and exactly zero at the end.

## Checks

Run `qvr ci source --member convolution` at the workspace root to stage the dependencies and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the tests of every literate module and of the example.

The tests compare each function with values worked out by hand or with a closed form on small inputs. Where the expected values are exact in double precision, the comparison is exact. The other comparisons use an absolute tolerance of $10^{-12}$, except for the checks that an integral differentiates to its kernel, which compare a centered difference with the kernel at chosen lags to within $10^{-6}$. Each module states beside its tests which cases they cover.

## Versions

The manifest identifies version 0.1.0 and requires Quivers >=0.91. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [package license](LICENSE) gives the copyright notice.
