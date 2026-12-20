# Convolution

Responses to words, fixations, and stimuli overlap in time, and linear models separate them by describing the signal as a sum of kernels, one for each event. `convolution` computes the predictors of such models in [QVR](https://quivers.dev/reference/qvr/) programs. It takes timed events or held values from [`timecourse`](https://github.com/quivers-dev/timeseries/tree/main/packages/timecourse) and a basis of kernels, and it evaluates the response at the times of a recording. For a response that a linear system produces, it also gives the response at each frequency and the spectrum of the output.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `convolution` dependency to the path of this package before running `qvr lock`. Import `convolution` in a QVR module. The [first worked example](src/convolution/examples/triangular_basis.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`convolution`](src/convolution.qvr.md) | `Basis`, `basis`, `triangle`, `box`, `tents`, `fir`, `erlang`, `stack`, `scaled`, `delayed` | response kernels $h_c$ and their integrals $H_c$ in closed form |
| [`convolution.fourier`](src/convolution/fourier.qvr.md) | `fourier`, `hann_fourier` | harmonics on a window, with and without a Hann taper |
| [`convolution.splines`](src/convolution/splines.qvr.md) | `tabulated`, `bspline` | piecewise linear tables and B-splines with integrals from splines of one higher degree |
| [`convolution.linear`](src/convolution/linear.qvr.md) | `linear_system`, `LinearResponse` | the impulse response $c^{\mathsf T} e^{A\ell} b$ and its integral over numbered or named components |
| [`convolution.encode`](src/convolution/encode.qvr.md) | `encode`, `design`, `sample_points` | superposition of responses to streams of events and held values |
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

- [Evaluating a triangular basis function](src/convolution/examples/triangular_basis.qvr.md) The triangle peaks at lag two and vanishes at lag four.

## Checks

Run `qvr ci source --member convolution` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
