# Convolution

Responses to words, fixations, and stimuli overlap in time, and linear models separate them by describing the signal as a sum of kernels, one for each event. `convolution` computes the predictors of such models in [QVR](https://quivers.dev/reference/qvr/) programs. It takes timed events or held values from [`timecourse`](https://github.com/quivers-dev/timeseries/tree/main/packages/timecourse) and a basis of kernels, and it evaluates the response at the times of a recording. For a response that a linear system produces, it also gives the response at each frequency and the spectrum of the output.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add convolution
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`convolution`](convolution.qvr.md) | `Basis`, `triangle`, `box`, `tents`, `fir`, `erlang`, `fourier`, `hann_fourier`, `tabulated`, `bspline`, `linear_system` | response kernels $h_c$ and their integrals $H_c$ in closed form |
| [`convolution.encode`](convolution/encode.qvr.md) | `encode`, `encode_table`, `design`, `history_points` | superposition of responses to events, held values, and events with a history |
| [`convolution.adaptation`](convolution/adaptation.qvr.md) | `recovery`, `causal_history` | divisive reduction of amplitude by earlier drive |
| [`convolution.filters`](convolution/filters.qvr.md) | `filtered`, `conditioned` | causal and zero-phase filters that restart at each segment |
| [`convolution.linear`](convolution/linear.qvr.md) | `LinearResponse` | the impulse response $c^{\mathsf T} e^{A\ell} b$ and its integral over named components |
| [`convolution.transfer`](convolution/transfer.qvr.md) | `continuous`, `discrete`, `output_spectrum` | transfer functions; $S_y = H S_u H^{*} + S_e$ |

## Related packages

[`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) scores the residuals of a fitted response, and [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) provides hemodynamic bases.

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
